#include "device_state_internal.cuh"
#include "single_temperature_state.h"
#include "single_temperature_thermochemistry.cuh"
#include "single_temperature_swbli.cuh"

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

template<bool Soret>
__global__ void properties(Primitives p,AstrDeviceView transport,Extent size,size_t count,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];point(id,size,x);
    double z[num_species],d[num_species],thermal[Soret?num_species:1],mu,lambda;
    for(int s=0;s<num_species;++s)z[s]=at(p.q,x[0],x[1],x[2],s+6);
    const int status=mixture_transport<Soret>(at(p.t,x[0],x[1],x[2]),at(p.p,x[0],x[1],x[2]),z,mu,lambda,d,thermal);
    if(status!=ok) {atomicMax(failure,status);return;}
    at(transport,x[0],x[1],x[2],1)=mu;
    at(transport,x[0],x[1],x[2],2)=lambda;
    for(int s=0;s<num_species;++s)at(transport,x[0],x[1],x[2],s+3)=d[s];
    if(Soret)for(int s=0;s<num_species;++s)at(transport,x[0],x[1],x[2],s+3+num_species)=thermal[s];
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

template<bool Swbli>
__device__ double boundary_derivative(AstrDeviceView v,const int x[3],int c,int axis,double inverse,Extent size,SwbliEnds ends)
{
    if(Swbli) {
        const auto stencil=swbli_gradient_stencil(x[axis],size.n[axis]-1,ends.lower[axis],ends.upper[axis]);
        if(stencil.count!=6) {
            double gradient=0.;int y[]={x[0],x[1],x[2]};
            const double center=at(v,x[0],x[1],x[2],c);
            for(int n=0;n<stencil.count;++n) {
                y[axis]=x[axis]+stencil.offsets[n];
                gradient+=stencil.weights[n]*(at(v,y[0],y[1],y[2],c)-center);
            }
            return inverse*gradient;
        }
    }
    return derivative(v,x,c,axis,inverse);
}

__global__ void velocity_gradients(AstrDeviceView u,AstrDeviceView grad,Extent size,size_t count,Spacing spacing,SwbliEnds ends)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];point(id,size,x);
    for(int d=0;d<3;++d)for(int c=1;c<=3;++c)
        at(grad,x[0],x[1],x[2],c,d+1)=boundary_derivative<true>(u,x,c,d,spacing.inverse[d],size,ends);
}

template<bool Swbli,bool Soret>
__global__ void nodal_flux(Primitives p,AstrDeviceView transport,AstrDeviceView flux,
    Extent size,size_t count,int axis,Spacing spacing,SwbliEnds ends,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];point(id,size,x);
    const double mu=at(transport,x[0],x[1],x[2],1),lambda=at(transport,x[0],x[1],x[2],2),
        t=at(p.t,x[0],x[1],x[2]),pressure=at(p.p,x[0],x[1],x[2]);
    double div=0.;
    for(int d=0;d<3;++d)div+=boundary_derivative<Swbli>(p.u,x,d+1,d,spacing.inverse[d],size,ends);
    const double grad_t=boundary_derivative<Swbli>(p.t,x,1,axis,spacing.inverse[axis],size,ends);
    double core=-lambda*grad_t;
    for(int d=0;d<3;++d) {
        const double normal=boundary_derivative<Swbli>(p.u,x,axis+1,d,spacing.inverse[d],size,ends);
        const double cross=d==axis?normal:boundary_derivative<Swbli>(p.u,x,d+1,axis,spacing.inverse[axis],size,ends);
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
    const bool wall=Swbli&&axis==1&&ends.lower[1]&&x[1]==0;
    SwbliStencil stencil{};
    if(Swbli)stencil=swbli_gradient_stencil(x[axis],size.n[axis]-1,ends.lower[axis],ends.upper[axis]);
    for(int s=0;s<num_species;++s) {
        double gradient=0.;
        // The species gas constant cancels between X_s and rho*W_s/W_mix.
        if(!Swbli||stencil.count==6) {
            for(int n=0;n<3;++n)gradient+=w[n]*(rf[n]*at(p.q,right[n][0],right[n][1],right[n][2],s+6)
                -lf[n]*at(p.q,left[n][0],left[n][1],left[n][2],s+6));
        } else if(!wall) {
            int a[]={x[0],x[1],x[2]};
            const double center=t/pressure*at(p.q,x[0],x[1],x[2],s+6);
            for(int n=0;n<stencil.count;++n) {
                a[axis]=x[axis]+stencil.offsets[n];
                const double value=at(p.t,a[0],a[1],a[2])/at(p.p,a[0],a[1],a[2])*at(p.q,a[0],a[1],a[2],s+6);
                gradient+=stencil.weights[n]*(value-center);
            }
        }
        raw[s]=-at(transport,x[0],x[1],x[2],s+3)*(pressure/t)*gradient*spacing.inverse[axis];
        if(Soret&&!wall)raw[s]-=at(transport,x[0],x[1],x[2],s+3+num_species)*(grad_t/t);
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

extern "C" int astr_single_temperature_enable_soret(void *handle)
{
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
    if(!handle)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    return astr::allocate_field(s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_TRANSPORT],s.upper,0,4,2+2*num_species);
#else
    return ASTR_DEVICE_INVALID_ARGUMENT;
#endif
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
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
    if(transport.view.extent[3]==2+2*num_species)
        properties<true><<<(count+threads-1)/threads,threads,0,s.stream>>>(p,transport.view,size,count,s.fluid_failure);
    else
#endif
        properties<false><<<(count+threads-1)/threads,threads,0,s.stream>>>(p,transport.view,size,count,s.fluid_failure);
    return astr::finish_launch(s);
}

template<bool Swbli>
static int diffusive_nodes(void *handle,const double inverse_spacing[3],int axis,SwbliEnds ends)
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
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
    if(transport.extent[3]==2+2*num_species)
        nodal_flux<Swbli,true><<<(count+threads-1)/threads,threads,0,s.stream>>>(primitives(s),transport,flux.view,
            size,count,axis,spacing,ends,s.fluid_failure);
    else
#endif
        nodal_flux<Swbli,false><<<(count+threads-1)/threads,threads,0,s.stream>>>(primitives(s),transport,flux.view,
            size,count,axis,spacing,ends,s.fluid_failure);
    return astr::finish_launch(s);
}

extern "C" int astr_single_temperature_diffusive_nodes(void *handle,const double inverse_spacing[3],int axis)
{
    return diffusive_nodes<false>(handle,inverse_spacing,axis,{});
}

extern "C" int astr_single_temperature_swbli_diffusive_nodes(void *handle,const double inverse_spacing[3],int axis,
    const int ends[4])
{
    return diffusive_nodes<true>(handle,inverse_spacing,axis,swbli_ends(ends));
}

extern "C" int astr_single_temperature_swbli_gradients(void *handle,const double inverse_spacing[3],const int ends[4])
{
    auto &s=*static_cast<State *>(handle);
    if(!s.gradients_ready) {
        const int status=astr::allocate_field(s.fields[ASTR_DEVICE_DVELOCITY],s.upper,0,5,3,3,sizeof(double));
        if(status)return status;
        s.gradients_ready=true;
    }
    Extent size{};const auto count=physical(s,size);
    velocity_gradients<<<(count+threads-1)/threads,threads,0,s.stream>>>(s.fields[ASTR_DEVICE_VELOCITY].view,
        s.fields[ASTR_DEVICE_DVELOCITY].view,size,count,{{inverse_spacing[0],inverse_spacing[1],inverse_spacing[2]}},
        swbli_ends(ends));
    return astr::finish_launch(s);
}
