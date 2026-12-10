#include "device_state_internal.cuh"
#include "single_temperature_state.h"
#include "single_temperature_open_boundary.cuh"
#include "single_temperature_ros2.cuh"
#include <algorithm>
#ifdef ASTR_ST4_COUNTS
#include <cstdio>
#include <cstring>
#endif

namespace {
using astr::State;
using astr::at;
using namespace astr::single_temperature;
using astr::single_temperature::data::num_conserved;

struct Box {
    int first[3], size[3], upper[3];
    size_t count;
};
struct Fields { AstrDeviceView q,rho,velocity,pressure,temperature,species,sound; };
struct ChemistryStep {
    double duration,initial_step,rtol,atol[num_species];
    int max_attempts;
    double activity_threshold;
};
#ifdef ASTR_SINGLE_TEMPERATURE_DCU_WORKSPACE
constexpr int chemistry_threads=32;
#else
constexpr int chemistry_threads=128;
#endif
#ifdef ASTR_ST4_COUNTS
__device__ unsigned long long st4_chemistry[7];
#endif

Fields views(const State &s)
{
    return {s.fields[ASTR_DEVICE_Q].view,s.fields[ASTR_DEVICE_RHO].view,s.fields[ASTR_DEVICE_VELOCITY].view,
        s.fields[ASTR_DEVICE_PRESSURE].view,s.fields[ASTR_DEVICE_TEMPERATURE].view,s.fields[ASTR_DEVICE_SPECIES].view,
        s.fields[ASTR_DEVICE_SOUND_SPEED].view};
}

int region(const State &s,const int first[3],const int last[3],int halo,Box &box)
{
    box.count=1;
    for(int d=0;d<3;++d) {
        if(first[d]<-halo||last[d]>s.upper[d]+halo||last[d]<first[d])return ASTR_DEVICE_INVALID_ARGUMENT;
        box.first[d]=first[d];box.size[d]=last[d]-first[d]+1;box.upper[d]=s.upper[d];
        box.count*=box.size[d];
    }
    return 0;
}

__device__ void point(size_t id,Box box,int &i,int &j,int &k)
{
    i=box.first[0]+id%box.size[0];
    j=box.first[1]+(id/box.size[0])%box.size[1];
    k=box.first[2]+id/(static_cast<size_t>(box.size[0])*box.size[1]);
}

__device__ void composition(Fields fields,int i,int j,int k,double &rho,double momentum[3],
    double &energy,double z[num_species])
{
    rho=at(fields.q,i,j,k,1);energy=at(fields.q,i,j,k,5);
    for(int d=0;d<3;++d)momentum[d]=at(fields.q,i,j,k,2+d);
    for(int s=0;s<num_species;++s)z[s]=at(fields.q,i,j,k,6+s);
}

__device__ int store_primitives(Fields fields,int i,int j,int k,double rho,const double momentum[3],
    double t,const double z[num_species])
{
    double rho_r=0.,rho_cv=0.;
    for(int s=0;s<num_species;++s) {
        const double r=z[s]*(data::gas_constant/data::molecular_weights[s]);
        rho_r+=r;
        rho_cv+=r*(species_cp_over_r(s,t)-1.);
    }
    const double p=rho_r*t;
    if(!(rho_cv>0.&&p>0.)||!isfinite(p))return nonfinite;
    const double a=sqrt((1.+rho_r/rho_cv)*(p/rho));
    if(!(a>0.)||!isfinite(a))return nonfinite;
    for(int s=0;s<num_species;++s)at(fields.species,i,j,k,s+1)=z[s]/rho;
    at(fields.rho,i,j,k)=rho;at(fields.temperature,i,j,k)=t;at(fields.pressure,i,j,k)=p;
    at(fields.sound,i,j,k)=a;
    for(int d=0;d<3;++d)at(fields.velocity,i,j,k,d+1)=momentum[d]/rho;
    return ok;
}

__global__ void refresh(Fields fields,Box box,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=box.count)return;
    int i,j,k;point(id,box,i,j,k);
    if((i<0||i>box.upper[0])+(j<0||j>box.upper[1])+(k<0||k>box.upper[2])>1)return;
    double rho,momentum[3],energy,z[num_species],t=0.;
    composition(fields,i,j,k,rho,momentum,energy,z);
    int status=temperature_from_state(rho,momentum,energy,z,0.,t);
    if(status==ok)status=store_primitives(fields,i,j,k,rho,momentum,t,z);
    if(status!=ok)atomicMax(failure,status);
}

__global__ void open_ghosts(Fields fields,OpenBoundaryTargets targets,int side,int last,int nj,int nk,int halo,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=static_cast<size_t>(nj)*nk)return;
    const int j=id%nj,k=id/nj,i=side?last:0;
    double trace[data::num_conserved],local[data::num_conserved];
    const double t=side?at(fields.temperature,i,j,k):targets.inlet_temperature;
    if(side)for(int c=0;c<data::num_conserved;++c)local[c]=at(fields.q,i,j,k,c+1);
    const int status=side?pressure_outlet_trace(targets,t,local,trace):
        premixed_inlet_trace(targets,at(fields.pressure,i,j,k),trace);
    if(status!=ok) {atomicMax(failure,status);return;}
    for(int d=1;d<=halo;++d) {
        const int x=i+(side?d:-d);
        for(int c=0;c<data::num_conserved;++c)at(fields.q,x,j,k,c+1)=trace[c];
        const int qstatus=store_primitives(fields,x,j,k,trace[0],trace+1,t,trace+5);
        if(qstatus!=ok)atomicMax(failure,qstatus);
    }
}

// Keep the prescribed AIR5 ownership order: outlet, wall, top, inlet.
// This kernel owns normal face halos, not the unused edge/corner halos.
__global__ void swbli_boundary(Fields fields,AstrDeviceView targets,int face,int im,int jm,int km,int halo,
    double wall_temperature,int *failure)
{
    const int id=blockIdx.x*blockDim.x+threadIdx.x;
    const int width=(face<2?jm:im)+1;
    if(id>=width*(km+1))return;
    const int cross=id%width,k=id/width;
    double state[num_conserved]{};
    if(face==0||face==3) {
        for(int c=0;c<num_conserved;++c)state[c]=at(targets,cross,0,face==0?0:1,c+1);
    } else if(face==1) {
        for(int c=0;c<num_conserved;++c)
            state[c]=(4.*at(fields.q,im-1,cross,k,c+1)-at(fields.q,im-2,cross,k,c+1))/3.;
    } else {
        if(!(wall_temperature>=data::temperature_bounds[0]&&wall_temperature<=data::temperature_bounds[1])) {
            atomicMax(failure,static_cast<int>(invalid_boundary));return;
        }
        double p[2],y[num_species];
        for(int j=1;j<=2;++j) {
            double rho,momentum[3],total,z[num_species],t;
            composition(fields,cross,j,k,rho,momentum,total,z);
            const int status=temperature_from_state(rho,momentum,total,z,wall_temperature,t);
            if(status!=ok) {atomicMax(failure,status);return;}
            p[j-1]=t*mixture_thermo(t,z).gas_density;
            if(j==1)for(int s=0;s<num_species;++s)y[s]=z[s]/rho;
        }
        const auto wall=mixture_thermo(wall_temperature,y);
        const double pressure=(4.*p[0]-p[1])/3.;
        if(!(pressure>0.)||!isfinite(pressure)) {atomicMax(failure,static_cast<int>(invalid_boundary));return;}
        state[0]=pressure/(wall.gas_density*wall_temperature);
        state[4]=state[0]*wall.energy;
        for(int s=0;s<num_species;++s)state[s+5]=state[0]*y[s];
    }
    double t;
    const int status=temperature_from_state(state[0],state+1,state[4],state+5,wall_temperature,t);
    if(status!=ok) {atomicMax(failure,status);return;}
    for(int h=0;h<=halo;++h) {
        const int i=face==0?-h:face==1?im+h:cross;
        const int j=face==2?-h:face==3?jm+h:cross;
        for(int c=0;c<num_conserved;++c)at(fields.q,i,j,k,c+1)=state[c];
    }
}

__global__ void advance_chemistry(Fields fields,Box box,ChemistryStep options,int *failure)
{
#ifdef ASTR_SINGLE_TEMPERATURE_DCU_WORKSPACE
    __shared__ Ros2Workspace chemistry_workspace[chemistry_threads];
    Ros2Workspace &workspace=chemistry_workspace[threadIdx.x];
#else
    Ros2Workspace workspace;
#endif
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=box.count)return;
    int i,j,k;point(id,box,i,j,k);
    double rho,momentum[3],energy,z[num_species];
    composition(fields,i,j,k,rho,momentum,energy,z);
    double t=at(fields.temperature,i,j,k),next;
    for(int s=0;s<num_species;++s)workspace.atol[s]=rho*options.atol[s];
    Ros2Counts counts;
    int status=ros2_advance(rho,momentum,energy,z,options.duration,options.initial_step,
        options.rtol,workspace.atol,options.max_attempts,t,workspace.result,next,counts,workspace,options.activity_threshold);
#ifdef ASTR_ST4_COUNTS
    atomicAdd(st4_chemistry+0,static_cast<unsigned long long>(counts.accepted));
    atomicAdd(st4_chemistry+1,static_cast<unsigned long long>(counts.rejected));
    atomicAdd(st4_chemistry+2,static_cast<unsigned long long>(counts.jacobian));
    atomicAdd(st4_chemistry+3,static_cast<unsigned long long>(counts.projected));
    atomicAdd(st4_chemistry+4,static_cast<unsigned long long>(counts.skipped));
    atomicAdd(st4_chemistry+5,static_cast<unsigned long long>(counts.source));
    atomicMax(st4_chemistry+6,static_cast<unsigned long long>(__double_as_longlong(counts.max_projection_mass_fraction)));
    if(options.activity_threshold>0. && (i==box.first[0] || i==box.upper[0]) &&
       j==box.first[1]+box.size[1]/2 && k==box.first[2]+box.size[2]/2)
        printf("ASTR_ST_LOCAL_WITNESS %d %d %d %.17e %d %d\n",
            i,j,k,counts.activity_score,int(counts.skipped),status);
#endif
    if(counts.skipped) return;
    if(status==ok)status=store_primitives(fields,i,j,k,rho,momentum,t,workspace.result);
    if(status==ok) {
        for(int s=0;s<num_species;++s)at(fields.q,i,j,k,s+6)=workspace.result[s];
    } else atomicMax(failure,status);
}
}

extern "C" int astr_single_temperature_create(int device,int im,int jm,int km,int halo,int debug_sync,void **handle)
{
    int status=astr::create_state(device,im,jm,km,halo,debug_sync,data::num_conserved,handle);
    if(status)return status;
    auto &s=*static_cast<State *>(*handle);
    const int primitive[]={ASTR_DEVICE_RHO,ASTR_DEVICE_VELOCITY,ASTR_DEVICE_PRESSURE,ASTR_DEVICE_TEMPERATURE,
        ASTR_DEVICE_SPECIES,ASTR_DEVICE_SOUND_SPEED};
    const int components[]={1,3,1,1,num_species,1};
    for(int i=0;i<6&&!status;++i)
        status=astr::allocate_field(s.fields[primitive[i]],s.upper,s.halo,components[i]==1?3:4,components[i]);
    if(!status)status=static_cast<int>(cudaMalloc(&s.fluid_failure,sizeof(int)));
    if(!status)status=static_cast<int>(cudaMemsetAsync(s.fluid_failure,0,sizeof(int),s.stream));
    if(status)astr_device_state_destroy(handle);
    return status;
}

extern "C" int astr_single_temperature_refresh(void *handle,const int first[3],const int last[3])
{
    if(!handle||!first||!last)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    Box box{};const int status=region(s,first,last,s.halo,box);
    if(status)return status;
    const auto cleared=cudaMemsetAsync(s.fluid_failure,0,sizeof(int),s.stream);
    if(cleared!=cudaSuccess)return static_cast<int>(cleared);
    refresh<<<(box.count+255)/256,256,0,s.stream>>>(views(s),box,s.fluid_failure);
    return astr::finish_launch(s);
}

extern "C" int astr_single_temperature_open_ghosts(void *handle,const int ends[2],const double *target)
{
    auto &s=*static_cast<State *>(handle);
    OpenBoundaryTargets options{target[0],target[1],target[2],{}};
    for(int c=0;c<num_species;++c)options.inlet_species[c]=target[3+c];
    const int nj=s.upper[1]+1,nk=s.upper[2]+1;
    const size_t blocks=(static_cast<size_t>(nj)*nk+127)/128;
    for(int side=0;side<2;++side)if(ends[side]) {
        open_ghosts<<<blocks,128,0,s.stream>>>(views(s),options,side,s.upper[0],nj,nk,s.halo,s.fluid_failure);
        const int status=astr::finish_launch(s);if(status)return status;
    }
    return 0;
}

extern "C" int astr_single_temperature_swbli_prepare(void *handle,const int ends[4],const double *inlet_q,
    const double *top_q)
{
    if(!handle||!ends||(ends[0]&&!inlet_q)||(ends[3]&&!top_q))return ASTR_DEVICE_INVALID_ARGUMENT;
    if(!ends[0]&&!ends[3])return 0;
    auto &s=*static_cast<State *>(handle);
    auto &targets=s.fields[ASTR_DEVICE_INFLOW_TARGET];
    if(!targets.view.data) {
        const int upper[]={std::max(s.upper[0],s.upper[1]),0,1};
        const int status=astr::allocate_field(targets,upper,0,4,num_conserved);
        if(status)return status;
    }
    const auto view=targets.view;
    const size_t pitch=view.stride[3]*sizeof(double);
    if(ends[0]) {
        const size_t row=(s.upper[1]+1)*sizeof(double);
        const auto status=cudaMemcpy2DAsync(view.data,pitch,inlet_q,row,row,num_conserved,cudaMemcpyHostToDevice,s.stream);
        if(status!=cudaSuccess)return static_cast<int>(status);
    }
    if(ends[3]) {
        const size_t row=(s.upper[0]+1)*sizeof(double);
        const auto status=cudaMemcpy2DAsync(static_cast<double *>(view.data)+view.stride[2],pitch,top_q,row,row,
            num_conserved,cudaMemcpyHostToDevice,s.stream);
        if(status!=cudaSuccess)return static_cast<int>(status);
    }
    return static_cast<int>(cudaStreamSynchronize(s.stream));
}

extern "C" int astr_single_temperature_swbli_boundaries(void *handle,const int ends[4],double wall_temperature)
{
    if(!handle||!ends||!(wall_temperature>0.)||!std::isfinite(wall_temperature))
        return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto target=s.fields[ASTR_DEVICE_INFLOW_TARGET].view;
    if((ends[0]||ends[3])&&!target.data)return ASTR_DEVICE_NOT_ALLOCATED;
    if((ends[1]&&s.upper[0]<2)||(ends[2]&&s.upper[1]<2))return ASTR_DEVICE_INVALID_ARGUMENT;
    const auto cleared=cudaMemsetAsync(s.fluid_failure,0,sizeof(int),s.stream);
    if(cleared!=cudaSuccess)return static_cast<int>(cleared);
    for(int face:{1,2,3,0})if(ends[face]) {
        const size_t count=static_cast<size_t>(s.upper[face<2?1:0]+1)*(s.upper[2]+1);
        swbli_boundary<<<(count+127)/128,128,0,s.stream>>>(views(s),target,face,s.upper[0],s.upper[1],s.upper[2],
            s.halo,wall_temperature,s.fluid_failure);
        const int status=astr::finish_launch(s);if(status)return status;
    }
    return 0;
}

extern "C" int astr_single_temperature_advance(void *handle,const int first[3],const int last[3],
    double duration,double initial_step,double rtol,const double *atol_mass_fraction,int max_attempts,double activity_threshold)
{
    if(!handle||!first||!last||!atol_mass_fraction)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    Box box{};const int status=region(s,first,last,0,box);
    if(status)return status;
    ChemistryStep options{duration,initial_step,rtol,{},max_attempts,activity_threshold};
    for(int i=0;i<num_species;++i)options.atol[i]=atol_mass_fraction[i];
    const auto cleared=cudaMemsetAsync(s.fluid_failure,0,sizeof(int),s.stream);
    if(cleared!=cudaSuccess)return static_cast<int>(cleared);
#ifdef ASTR_ST4_COUNTS
    unsigned long long counters[7]{};
    const auto reset=cudaMemcpyToSymbolAsync(st4_chemistry,counters,sizeof(counters),0,cudaMemcpyHostToDevice,s.stream);
    if(reset!=cudaSuccess)return static_cast<int>(reset);
#endif
    advance_chemistry<<<(box.count+chemistry_threads-1)/chemistry_threads,chemistry_threads,0,s.stream>>>(
        views(s),box,options,s.fluid_failure);
#ifdef ASTR_ST4_COUNTS
    const int launch=astr::finish_launch(s);if(launch)return launch;
    const auto read=cudaMemcpyFromSymbolAsync(counters,st4_chemistry,sizeof(counters),0,cudaMemcpyDeviceToHost,s.stream);
    if(read!=cudaSuccess)return static_cast<int>(read);
    const auto done=cudaStreamSynchronize(s.stream);
    if(done!=cudaSuccess)return static_cast<int>(done);
    std::printf("ASTR_ST4_CHEMISTRY %zu %llu %llu %llu %llu\n",box.count,counters[0],counters[1],counters[2],counters[3]);
    double max_projection=0.;
    std::memcpy(&max_projection,counters+6,sizeof(max_projection));
    std::printf("ASTR_ST_LOCAL_CHEMISTRY %llu %llu %.17e\n",counters[4],counters[5],max_projection);
    return 0;
#else
    return astr::finish_launch(s);
#endif
}

extern "C" int astr_single_temperature_check(void *handle,int *state_status)
{
    if(!handle||!state_status)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto status=cudaMemcpyAsync(state_status,s.fluid_failure,sizeof(int),cudaMemcpyDeviceToHost,s.stream);
    return static_cast<int>(status==cudaSuccess?cudaStreamSynchronize(s.stream):status);
}
