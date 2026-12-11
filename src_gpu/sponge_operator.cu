#include <algorithm>
#include <cmath>
#include <new>
#include "device_state_internal.cuh"
#include "sponge_operator.h"
#include "chemistry_compensation_math.cuh"
using Real=astr::numerical_real;

namespace astr {
struct SpongeRegion {
    int first[3]{},extent[3]{};
    size_t cells=0;
    Real *coefficient=nullptr;
};
struct SpongeCarryFaces {
    Real *face[3][2]{};
    int upper[3]{};
};
struct SpongePlan { SpongeRegion region[2];Real *work=nullptr;SpongeCarryFaces carry; };
int exchange_sponge_carry(State &s,int axis,Real *lower,Real *upper);

int release_sponge(SpongePlan *plan)
{
    if(!plan) return 0;
    int status=0;
    void *pointers[]={plan->region[0].coefficient,plan->region[1].coefficient,plan->work,
        plan->carry.face[0][0],plan->carry.face[0][1],plan->carry.face[1][0],
        plan->carry.face[1][1],plan->carry.face[2][0],plan->carry.face[2][1]};
    for(void *p:pointers) if(p) {
        const int result=static_cast<int>(cudaFree(p));
        if(status==0) status=result;
    }
    delete plan;
    return status;
}
}

namespace {
using astr::at;
__device__ Real sponge_carry_neighbor(AstrDeviceView carry,const astr::SpongeCarryFaces &faces,
    int i,int j,int k,int c,int axis,int shift)
{
    int p[3]={i,j,k};p[axis]+=shift;
    const int side=p[axis]>faces.upper[axis];
    if(p[axis]>=0 && !side)return at(carry,p[0],p[1],p[2],c);
    const int a=(axis+1)%3,b=(axis+2)%3;
    return faces.face[axis][side][p[a]+static_cast<size_t>(faces.upper[a]+1)*
        (p[b]+static_cast<size_t>(faces.upper[b]+1)*(c-1))];
}
__device__ void sponge_add(double value,double residual,double weight,double &high,double &low)
{
    const double product=weight*value;
    astr::air5::compensated_add(high,low,product);
    astr::air5::compensated_add(high,low,fma(weight,value,-product)-weight*residual);
}
template<bool commit>
__global__ void sponge_kernel(AstrDeviceView q,AstrDeviceView carry,astr::SpongeCarryFaces faces,
    astr::SpongeRegion region,size_t count,Real *work)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count) return;
    const size_t node=id%region.cells;
    const int i=region.first[0]+node%region.extent[0],
        j=region.first[1]+(node/region.extent[0])%region.extent[1],
        k=region.first[2]+node/(static_cast<size_t>(region.extent[0])*region.extent[1]),c=id/region.cells+1;
    if(commit) {
        at(q,i,j,k,c)=work[id];
        if(carry.data)at(carry,i,j,k,c)=work[count+id];
    }
    else {
        const Real sigma=region.coefficient[node];
        if(carry.data) {
            double high=at(q,i,j,k,c),low=at(carry,i,j,k,c);
            if(sigma!=0.) {
                high=low=0.;
                sponge_add(at(q,i,j,k,c),at(carry,i,j,k,c),1.-sigma,high,low);
                const double weight=(1./6)*sigma;
                for(int axis=0;axis<3;++axis)for(int shift=1;shift>=-1;shift-=2)
                    sponge_add(at(q,i+(axis==0?shift:0),j+(axis==1?shift:0),k+(axis==2?shift:0),c),
                        sponge_carry_neighbor(carry,faces,i,j,k,c,axis,shift),weight,high,low);
            }
            work[id]=high;work[count+id]=low;
        } else {
            work[id]=(1-sigma)*at(q,i,j,k,c)+(Real(1.0)/6)*sigma*(at(q,i+1,j,k,c)+at(q,i-1,j,k,c)+
                at(q,i,j+1,k,c)+at(q,i,j-1,k,c)+at(q,i,j,k+1,c)+at(q,i,j,k-1,c));
        }
    }
}
}

extern "C" int astr_device_sponge_prepare(void *parent,const int first[3],const int last[3],
    const int begin[2],const int end[2],const Real *x_coefficient,const Real *y_coefficient)
{
    if(!parent || !first || !last || !begin || !end) return ASTR_DEVICE_INVALID_ARGUMENT;
    astr::State &s=*static_cast<astr::State *>(parent);
    if(s.sponge) return ASTR_DEVICE_INVALID_ARGUMENT;
    for(int d=0;d<3;++d) if(first[d]<0 || last[d]>s.upper[d] || first[d]>last[d]) return ASTR_DEVICE_INVALID_ARGUMENT;
    astr::SpongePlan *plan=new(std::nothrow) astr::SpongePlan;
    if(!plan) return static_cast<int>(cudaErrorMemoryAllocation);
    const Real *host[2]={x_coefficient,y_coefficient};
    size_t maximum=0;int status=0;
    for(int axis=0;axis<2 && status==0;++axis) {
        astr::SpongeRegion &r=plan->region[axis];
        if(begin[axis]<0 || end[axis]<begin[axis]) continue;
        r.cells=1;
        for(int d=0;d<3;++d) {
            r.first[d]=d==axis ? std::max(first[d],begin[axis]) : first[d];
            const int last_node=d==axis ? std::min(last[d],end[axis]) : last[d];
            r.extent[d]=std::max(0,last_node-r.first[d]+1);r.cells*=r.extent[d];
        }
        maximum=std::max(maximum,r.cells);
        if(!r.cells) continue;
        if(!host[axis]) {status=ASTR_DEVICE_INVALID_ARGUMENT;break;}
        status=static_cast<int>(cudaMalloc(&r.coefficient,r.cells*sizeof(Real)));
        if(status==0) status=static_cast<int>(cudaMemcpyAsync(r.coefficient,host[axis],r.cells*sizeof(Real),cudaMemcpyHostToDevice,s.stream));
    }
    const auto q=s.fields[ASTR_DEVICE_Q].view;
    const bool compensated=s.fields[ASTR_DEVICE_AIR5_CARRY].view.data!=nullptr;
    if(status==0 && maximum)
        status=static_cast<int>(cudaMalloc(&plan->work,(compensated?2:1)*q.extent[3]*maximum*sizeof(Real)));
    if(status==0 && compensated) {
        // Use allocation base addresses for the six device MPI receive slots.
        for(int d=0;d<3 && status==0;++d) {
            plan->carry.upper[d]=s.upper[d];
            const size_t bytes=static_cast<size_t>(s.upper[(d+1)%3]+1)*(s.upper[(d+2)%3]+1)*q.extent[3]*sizeof(Real);
            for(int side=0;side<2 && status==0;++side) {
                Real *&face=plan->carry.face[d][side];
                status=static_cast<int>(cudaMalloc(&face,bytes));
                if(status==0) status=static_cast<int>(cudaMemsetAsync(face,0,bytes,s.stream));
            }
        }
    }
    const int synchronized=static_cast<int>(cudaStreamSynchronize(s.stream));
    if(status==0) status=synchronized;
    if(status!=0) {astr::release_sponge(plan);return status;}
    s.sponge=plan;
    return 0;
}

extern "C" int astr_device_sponge_apply(void *parent,int axis)
{
    if(!parent || axis<0 || axis>1) return ASTR_DEVICE_INVALID_ARGUMENT;
    astr::State &s=*static_cast<astr::State *>(parent);
    if(!s.sponge) return ASTR_DEVICE_NOT_ALLOCATED;
    const astr::SpongeRegion &r=s.sponge->region[axis];
    const auto carry=s.fields[ASTR_DEVICE_AIR5_CARRY].view,q=s.fields[ASTR_DEVICE_Q].view;
    const auto &faces=s.sponge->carry;
    // Even ranks without cells in this layer supply neighbors' one-point halo.
    if(carry.data)for(int d=0;d<3;++d) {
        const int status=astr::exchange_sponge_carry(s,d,faces.face[d][0],faces.face[d][1]);
        if(status!=0)return status;
    }
    if(!r.cells) return 0;
    const size_t count=q.extent[3]*r.cells,blocks=(count+255)/256;
    sponge_kernel<false><<<blocks,256,0,s.stream>>>(q,carry,faces,r,count,s.sponge->work);
    int status=astr::finish_launch(s);
    if(status!=0) return status;
    sponge_kernel<true><<<blocks,256,0,s.stream>>>(q,carry,faces,r,count,s.sponge->work);
    return astr::finish_launch(s);
}
