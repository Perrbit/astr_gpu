#include "device_state_internal.cuh"
#include "single_temperature_state.h"
#include "single_temperature_open_boundary.cuh"
#include "single_temperature_ros2.cuh"
#ifdef ASTR_ST4_COUNTS
#include <cstdio>
#endif

namespace {
using astr::State;
using astr::at;
using namespace astr::single_temperature;

struct Box {
    int first[3], size[3], upper[3];
    size_t count;
};
struct Fields { AstrDeviceView q,rho,velocity,pressure,temperature,species,sound; };
struct ChemistryStep {
    double duration,initial_step,rtol,atol[num_species];
    int max_attempts;
};
#ifdef ASTR_SINGLE_TEMPERATURE_DCU_WORKSPACE
constexpr int chemistry_threads=32;
#else
constexpr int chemistry_threads=128;
#endif
#ifdef ASTR_ST4_COUNTS
__device__ unsigned long long st4_chemistry[4];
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
        const double *record=data::nasa7+15*s;
        rho_r+=r;
        rho_cv+=r*(nasa_cp_over_r(record+1+(t<=record[0]?7:0),t)-1.);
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
        options.rtol,workspace.atol,options.max_attempts,t,workspace.result,next,counts,workspace);
#ifdef ASTR_ST4_COUNTS
    atomicAdd(st4_chemistry+0,static_cast<unsigned long long>(counts.accepted));
    atomicAdd(st4_chemistry+1,static_cast<unsigned long long>(counts.rejected));
    atomicAdd(st4_chemistry+2,static_cast<unsigned long long>(counts.jacobian));
    atomicAdd(st4_chemistry+3,static_cast<unsigned long long>(counts.projected));
#endif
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

extern "C" int astr_single_temperature_advance(void *handle,const int first[3],const int last[3],
    double duration,double initial_step,double rtol,const double *atol_mass_fraction,int max_attempts)
{
    if(!handle||!first||!last||!atol_mass_fraction)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    Box box{};const int status=region(s,first,last,0,box);
    if(status)return status;
    ChemistryStep options{duration,initial_step,rtol,{},max_attempts};
    for(int i=0;i<num_species;++i)options.atol[i]=atol_mass_fraction[i];
    const auto cleared=cudaMemsetAsync(s.fluid_failure,0,sizeof(int),s.stream);
    if(cleared!=cudaSuccess)return static_cast<int>(cleared);
#ifdef ASTR_ST4_COUNTS
    unsigned long long counters[4]{};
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
