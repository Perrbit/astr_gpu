#include "device_state_internal.cuh"
#include "single_temperature_state.h"
#include "single_temperature_thermochemistry.cuh"

namespace {
using astr::at;
using astr::State;
using namespace astr::single_temperature;
constexpr int threads=128;
struct Extent { int n[3]; };
struct Spacing { double inverse[3]; };
struct Primitives { AstrDeviceView q,y,u,t,p; };

Primitives primitives(const State &s)
{
    return {s.fields[ASTR_DEVICE_Q].view,s.fields[ASTR_DEVICE_SPECIES].view,s.fields[ASTR_DEVICE_VELOCITY].view,
        s.fields[ASTR_DEVICE_TEMPERATURE].view,s.fields[ASTR_DEVICE_PRESSURE].view};
}

__device__ void point(size_t id,Extent size,int x[3])
{
    x[0]=id%size.n[0];id/=size.n[0];x[1]=id%size.n[1];x[2]=id/size.n[1];
}

__global__ void properties(Primitives p,AstrDeviceView transport,Extent size,size_t count,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];point(id,size,x);
    double z[num_species],d[num_species],mu,lambda;
    for(int s=0;s<num_species;++s)z[s]=at(p.q,x[0],x[1],x[2],s+6);
    const int status=mixture_transport(at(p.t,x[0],x[1],x[2]),at(p.p,x[0],x[1],x[2]),z,mu,lambda,d);
    if(status!=ok) {atomicMax(failure,status);return;}
    at(transport,x[0],x[1],x[2],1)=mu;
    at(transport,x[0],x[1],x[2],2)=lambda;
    for(int s=0;s<num_species;++s)at(transport,x[0],x[1],x[2],s+3)=d[s];
}

__device__ double derivative(AstrDeviceView view,const int x[3],int c,int axis,double inverse)
{
    int l[]={x[0],x[1],x[2]},r[]={x[0],x[1],x[2]};
    constexpr double w[]={.75,-.15,1./60.};
    double g=0.;
    for(int n=1;n<=3;++n) {
        l[axis]=x[axis]-n;r[axis]=x[axis]+n;
        g+=w[n-1]*(at(view,r[0],r[1],r[2],c)-at(view,l[0],l[1],l[2],c));
    }
    return g*inverse;
}

__global__ void nodal_flux(Primitives p,AstrDeviceView transport,AstrDeviceView flux,
    Extent size,size_t count,int axis,Spacing spacing,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];point(id,size,x);
    const double mu=at(transport,x[0],x[1],x[2],1),lambda=at(transport,x[0],x[1],x[2],2),
        t=at(p.t,x[0],x[1],x[2]),pressure=at(p.p,x[0],x[1],x[2]);
    double div=0.;
    for(int d=0;d<3;++d)div+=derivative(p.u,x,d+1,d,spacing.inverse[d]);
    double core=-lambda*derivative(p.t,x,1,axis,spacing.inverse[axis]);
    for(int d=0;d<3;++d) {
        const double normal=derivative(p.u,x,axis+1,d,spacing.inverse[d]);
        const double cross=d==axis?normal:derivative(p.u,x,d+1,axis,spacing.inverse[axis]);
        const double negative_stress=-mu*(normal+cross-(d==axis?(2./3.)*div:0.));
        at(flux,x[0],x[1],x[2],d+1)=negative_stress;
        core+=negative_stress*at(p.u,x[0],x[1],x[2],d+1);
    }
    // T/p converts the partial pressure per kelvin into mole fraction.
    int left[3][3],right[3][3];
    double lf[3],rf[3];
    for(int n=0;n<3;++n) {
        for(int d=0;d<3;++d)left[n][d]=right[n][d]=x[d];
        left[n][axis]-=n+1;right[n][axis]+=n+1;
        lf[n]=at(p.t,left[n][0],left[n][1],left[n][2])/at(p.p,left[n][0],left[n][1],left[n][2]);
        rf[n]=at(p.t,right[n][0],right[n][1],right[n][2])/at(p.p,right[n][0],right[n][1],right[n][2]);
    }
    double raw[num_species],y[num_species],j[num_species]{};
    constexpr double w[]={.75,-.15,1./60.};
    for(int s=0;s<num_species;++s) {
        double gradient=0.;
        // The species gas constant cancels between X_s and rho*W_s/W_mix.
        for(int n=0;n<3;++n)gradient+=w[n]*(rf[n]*at(p.q,right[n][0],right[n][1],right[n][2],s+6)
            -lf[n]*at(p.q,left[n][0],left[n][1],left[n][2],s+6));
        raw[s]=-at(transport,x[0],x[1],x[2],s+3)*(pressure/t)*gradient*spacing.inverse[axis];
        y[s]=at(p.y,x[0],x[1],x[2],s+1);
    }
    // Pairwise form of J_s = raw_s - Y_s*sum(raw), without subtracting
    // two large nearly equal terms for a dominant species.
    for(int s=0;s<num_species;++s)for(int r=0;r<s;++r) {
        const double pair=y[r]*raw[s]-y[s]*raw[r];
        j[s]+=pair;j[r]-=pair;
    }
    double carried=0.,sum_final=0.,scale=0.;
    for(int s=0;s<num_species;++s) {
        carried+=species_thermo(s,t).enthalpy*j[s];
        sum_final+=j[s];scale+=fabs(j[s]);
        at(flux,x[0],x[1],x[2],s+6)=j[s];
    }
    if(!isfinite(core)||!isfinite(carried)||!isfinite(scale))
        atomicMax(failure,static_cast<int>(invalid_transport));
    if(fabs(sum_final)>128.*DBL_EPSILON*scale)
        atomicMax(failure,static_cast<int>(invalid_composition));
    at(flux,x[0],x[1],x[2],4)=core;at(flux,x[0],x[1],x[2],5)=carried;
}

size_t physical(const State &s,Extent &size)
{
    for(int d=0;d<3;++d)size.n[d]=s.upper[d]+1;
    return static_cast<size_t>(size.n[0])*size.n[1]*size.n[2];
}
}

extern "C" int astr_single_temperature_transport_properties(void *handle)
{
    if(!handle)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto p=primitives(s);
    if(!p.y.data)return ASTR_DEVICE_NOT_ALLOCATED;
    auto &transport=s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_TRANSPORT];
    if(!transport.view.data) {
        const int status=astr::allocate_field(transport,s.upper,0,4,num_species+2);
        if(status)return status;
    }
    Extent size{};const size_t count=physical(s,size);
    properties<<<(count+threads-1)/threads,threads,0,s.stream>>>(p,transport.view,size,count,s.fluid_failure);
    return astr::finish_launch(s);
}

extern "C" int astr_single_temperature_diffusive_nodes(void *handle,const double inverse_spacing[3],int axis)
{
    if(!handle||!inverse_spacing||axis<0||axis>2)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto transport=s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_TRANSPORT].view;
    if(!transport.data)return ASTR_DEVICE_NOT_ALLOCATED;
    if(s.halo<3)return ASTR_DEVICE_INVALID_ARGUMENT;
    Spacing spacing{};
    for(int d=0;d<3;++d) {
        spacing.inverse[d]=inverse_spacing[d];
        if(!(spacing.inverse[d]>0.)||!std::isfinite(spacing.inverse[d]))return ASTR_DEVICE_INVALID_ARGUMENT;
    }
    auto &flux=s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX];
    if(!flux.view.data) {
        const int status=astr::allocate_field(flux,s.upper,s.halo,4,data::num_conserved);
        if(status)return status;
    }
    Extent size{};const size_t count=physical(s,size);
    nodal_flux<<<(count+threads-1)/threads,threads,0,s.stream>>>(primitives(s),transport,flux.view,
        size,count,axis,spacing,s.fluid_failure);
    return astr::finish_launch(s);
}
