#include "device_state_internal.cuh"
#include "halo_transport.h"
#include "single_temperature_state.h"
#include "single_temperature_thermochemistry.cuh"
#include "single_temperature_contact_projection.cuh"
#include "single_temperature_rk_density.cuh"
#include <cmath>
#include <cstdio>

namespace {
using astr::at;
using astr::State;
using namespace astr::single_temperature;
using astr::single_temperature::data::num_conserved;
constexpr int threads=128;
constexpr int base_field=ASTR_DEVICE_AIR5_CONVECTION_BASE;
#ifdef ASTR_ST4_COUNTS
__device__ unsigned long long st4_limiter[4];
#endif

struct Extent { int n[3]; };
struct Spacing { double inverse[3]; };
struct EndCells { bool inlet,outlet; };
struct ConvectiveFields { AstrDeviceView q,velocity,pressure,sound,temperature; };

__device__ bool half_cell(int axis,int i,int last,EndCells ends)
{
    return axis==0&&((i==0&&ends.inlet)||(i==last&&ends.outlet));
}

__device__ void index(size_t id,Extent size,int p[3])
{
    p[0]=id%size.n[0];id/=size.n[0];p[1]=id%size.n[1];p[2]=id/size.n[1];
}

__global__ void cfl_rates_kernel(AstrDeviceView velocity,AstrDeviceView sound,Extent size,
    size_t count,Spacing spacing,EndCells ends,unsigned long long *rates)
{
    __shared__ double block[3][threads];
    const unsigned lane=threadIdx.x;
    const size_t id=static_cast<size_t>(blockIdx.x)*threads+lane;
    if(id<count) {
        int x[3];index(id,size,x);
        const double a=at(sound,x[0],x[1],x[2]);
        for(int d=0;d<3;++d) {
            double speed=fabs(at(velocity,x[0],x[1],x[2],d+1))+a;
            if(half_cell(d,x[0],size.n[0]-1,ends)) {
                const int ghost=x[0]==0?-1:size.n[0];
                speed=2.*fmax(speed,fabs(at(velocity,ghost,x[1],x[2],1))+at(sound,ghost,x[1],x[2]));
            }
            block[d][lane]=speed*spacing.inverse[d];
        }
    } else for(int d=0;d<3;++d)block[d][lane]=0.;
    __syncthreads();
    for(unsigned stride=threads/2;stride;stride/=2) {
        if(lane<stride)for(int d=0;d<3;++d)block[d][lane]=fmax(block[d][lane],block[d][lane+stride]);
        __syncthreads();
    }
    // Acoustic rates are nonnegative; positive FP64 bit patterns are ordered.
    if(lane==0)for(int d=0;d<3;++d)
        atomicMax(&rates[d],static_cast<unsigned long long>(__double_as_longlong(block[d][0])));
}

__device__ double euler_flux(ConvectiveFields f,const int x[3],int axis,int c,double u)
{
    const double q=at(f.q,x[0],x[1],x[2],c);
    if(c==axis+2)return q*u+at(f.pressure,x[0],x[1],x[2]);
    if(c==5)return (q+at(f.pressure,x[0],x[1],x[2]))*u;
    return q*u;
}

template<bool SixthOrder>
struct FaceStencil {
    static constexpr int count=SixthOrder?6:2,first=SixthOrder?-2:0;
    double u[count],alpha=0.;
    __device__ FaceStencil(ConvectiveFields f,int x[3],int axis)
    {
        const int left=x[axis];
        for(int m=0;m<count;++m) {
            x[axis]=left+first+m;
            u[m]=at(f.velocity,x[0],x[1],x[2],axis+1);
            if(!SixthOrder)alpha=fmax(alpha,fabs(u[m])+at(f.sound,x[0],x[1],x[2]));
        }
        x[axis]=left;
    }
    __device__ double value(ConvectiveFields f,int x[3],int axis,int c) const
    {
        const int left=x[axis];double flux[count];
        for(int m=0;m<count;++m) {
            x[axis]=left+first+m;flux[m]=euler_flux(f,x,axis,c,u[m]);
        }
        const double right=at(f.q,x[0],x[1],x[2],c);
        x[axis]=left;
        if(SixthOrder)
            return (flux[0]+flux[5])*(1./60.)-(flux[1]+flux[4])*(2./15.)+(flux[2]+flux[3])*(37./60.);
        return .5*(flux[0]+flux[1]-alpha*(right-at(f.q,x[0],x[1],x[2],c)));
    }
};

template<bool SixthOrder>
__global__ void convective_faces(ConvectiveFields f,AstrDeviceView faces,Extent size,size_t count,int axis)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    const FaceStencil<SixthOrder> stencil(f,x,axis);
    for(int c=1;c<=num_conserved;++c)
        at(faces,x[0],x[1],x[2],c)=stencil.value(f,x,axis,c);
}

__global__ void rk_combine(AstrDeviceView q,AstrDeviceView save,AstrDeviceView base,
    Extent size,size_t count,double a)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    for(int c=1;c<=num_conserved;++c) {
        const double current=at(q,x[0],x[1],x[2],c);
        at(base,x[0],x[1],x[2],c)=current+a*(at(save,x[0],x[1],x[2],c)-current);
    }
}

__global__ void copy_physical(AstrDeviceView from,AstrDeviceView to,Extent size,size_t count)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    for(int c=1;c<=num_conserved;++c)at(to,x[0],x[1],x[2],c)=at(from,x[0],x[1],x[2],c);
}

__global__ void physical_euler_faces(ConvectiveFields f,AstrDeviceView face,Extent size,EndCells ends)
{
    const int id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=size.n[1]*size.n[2])return;
    for(int side=0;side<2;++side)if(side?ends.outlet:ends.inlet) {
        const int x[]={side?size.n[0]:-1,id%size.n[1],id/size.n[1]};
        const int i=side?x[0]-1:x[0];
        const double u=at(f.velocity,x[0],x[1],x[2],1);
        at(face,i,x[1],x[2],1)=at(f.q,x[0],x[1],x[2],2);
        for(int c=2;c<=num_conserved;++c)at(face,i,x[1],x[2],c)=euler_flux(f,x,0,c,u);
    }
}

__global__ void low_residual(AstrDeviceView base,AstrDeviceView face,Extent size,size_t count,int axis,double scale,
    EndCells ends)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    int prev[]={x[0],x[1],x[2]};--prev[axis];
    if(half_cell(axis,x[0],size.n[0]-1,ends))scale*=2.;
    for(int c=1;c<=num_conserved;++c)at(base,x[0],x[1],x[2],c)+=
        scale*(at(face,prev[0],prev[1],prev[2],c)-at(face,x[0],x[1],x[2],c));
}

template<bool Writeback>
__global__ void validate_cells(AstrDeviceView state,AstrDeviceView temp,Extent size,size_t count,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    const double rho=at(state,x[0],x[1],x[2],1),energy=at(state,x[0],x[1],x[2],5);
    double z[num_species],m[3],t;
    for(int s=0;s<num_species;++s)z[s]=at(state,x[0],x[1],x[2],s+6);
    for(int j=0;j<3;++j)m[j]=at(state,x[0],x[1],x[2],j+2);
    const double guess=at(temp,x[0],x[1],x[2]);
    double density;
    const int status=Writeback?rk_writeback_density(rho,m,energy,z,guess,density,t):
        temperature_from_state(rho,m,energy,z,guess,t);
    if(Writeback&&status==ok)at(state,x[0],x[1],x[2],1)=density;
    if(status!=ok&&atomicMax(failure,status)==ok) {
        double sum=0.,minimum=z[0];
        for(int c=0;c<num_species;++c) {sum+=z[c];minimum=fmin(minimum,z[c]);}
        printf("ASTR_SINGLE_TEMPERATURE inadmissible cell i=%d j=%d k=%d status=%d mass_defect=%.17e min_species=%.17e\n",
            x[0],x[1],x[2],status,sum-rho,minimum);
    }
}

// Preserve the chosen mixture mass correction while distributing only the
// species residual within the two cells' interval budgets.
__device__ void bound_species(double delta[num_conserved],const double l[],const double r[])
{
    for(int c=5;c<num_conserved;++c)
        delta[c]=fmin(l[c],fmax(-r[c],delta[c]));
    for(int pass=0;pass<=num_species;++pass) {
        double sum=0.;
        for(int c=5;c<num_conserved;++c)sum+=delta[c];
        // After a near-cancelling correction, the rounded old residual no
        // longer describes the mass imbalance of the represented vector.
        const double rest=delta[0]-sum;
        int best=-1;double selected=0.,error=fabs(rest);
        for(int c=5;c<num_conserved;++c) {
            const double next=fmin(l[c],fmax(-r[c],delta[c]+rest));
            const double remaining=fabs(rest-(next-delta[c]));
            if(remaining<error) {best=c;selected=next;error=remaining;}
        }
        if(best<0)break;
        delta[best]=selected;
    }
}

__device__ bool contact_correction(double delta[num_conserved],const double l[],const double r[],
    AstrDeviceView temperature,const int x[3],const int xp[3])
{
    double raw[num_species];
    for(int s=0;s<num_species;++s)raw[s]=delta[5+s];
    bound_species(delta,l,r);
    const double scale=fmax(l[0],r[0]);
    bool changed=false;
    for(int s=0;s<num_species;++s)changed|=fabs(delta[5+s]-raw[s])>128.*DBL_EPSILON*scale;
    if(!changed)return true;

    const ContactBudget budget(l+5,r+5);
    if(!budget.feasible(1.,delta[0],raw)) {
        // The feasible moments form a convex set containing zero. Keep the
        // largest represented common scale, including momentum and energy.
        double lower=0.,upper=1.;
        for(int n=0;n<52;++n) {
            const double w=.5*(lower+upper);
            if(budget.feasible(w,delta[0],raw))lower=w;
            else upper=w;
        }
        for(int c=0;c<5;++c)delta[c]*=lower;
        for(int s=0;s<num_species;++s)raw[s]*=lower;
    }
    if(!budget.nearest(raw,delta[0],scale,delta+5))return false;
    double mass=0.;
    for(int s=0;s<num_species;++s)mass+=delta[5+s];
    if(fabs(mass-delta[0])>32.*DBL_EPSILON*scale)return false;
    bound_species(delta,l,r); // Close roundoff after the convex projection.
    if(fabs(budget.moment(delta+5)-budget.moment(raw))>32.*DBL_EPSILON*scale)return false;
    // The same shared face must carry the energy of the species redistribution.
    const double t=.5*(at(temperature,x[0],x[1],x[2])+at(temperature,xp[0],xp[1],xp[2]));
    for(int s=0;s<num_species;++s)
        delta[4]+=species_thermo(s,t).energy*(delta[5+s]-raw[s]);
    return isfinite(delta[4]);
}

__device__ bool impulse_valid(const double q[],const double delta[],double w,const double cold_energy[])
{
    const double rho=q[0]+__dmul_rn(w,delta[0]);
    if(!(rho>0.))return false;
    double z[num_species],kin=0.,energy_floor=0.;
    for(int c=1;c<4;++c) {
        const double m=q[c]+__dmul_rn(w,delta[c]);
        kin+=m*m;
    }
    for(int s=0;s<num_species;++s) {
        z[s]=q[s+5]+__dmul_rn(w,delta[s+5]);
        energy_floor+=cold_energy[s]*z[s];
    }
    const double total=q[4]+__dmul_rn(w,delta[4]);
    const double internal=total-.5*kin/rho;
    return isfinite(internal)&&internal>=energy_floor&&validate_composition(rho,z)==ok;
}

__device__ double diffusive_face(AstrDeviceView flux,int x[3],int axis,int c)
{
    const int left=x[axis];double v[6];
    for(int n=0;n<6;++n) {x[axis]=left+n-2;v[n]=at(flux,x[0],x[1],x[2],c);}
    x[axis]=left;
    return (v[0]+v[5])*(1./60.)-(v[1]+v[4])*(2./15.)+(v[2]+v[3])*(37./60.);
}

__device__ bool limit_addition(const double l[],const double r[],double delta[],const double addition[],
    const double cold_energy[])
{
    double lower=0.,upper=1.,weight=1.,trial[num_conserved];
    for(int c=0;c<num_conserved;++c)trial[c]=delta[c]+addition[c];
    if(!impulse_valid(l,trial,-1.,cold_energy)||!impulse_valid(r,trial,1.,cold_energy)) {
        // Admit the largest tested scale on the segment of represented impulses.
        for(int n=0;n<52;++n) {
            const double w=.5*(lower+upper);
            if(w==lower||w==upper)break;
            for(int c=0;c<num_conserved;++c)trial[c]=delta[c]+w*addition[c];
            if(impulse_valid(l,trial,-1.,cold_energy)&&impulse_valid(r,trial,1.,cold_energy))lower=w;
            else upper=w;
        }
        weight=lower;
    }
    for(int c=0;c<num_conserved;++c)delta[c]+=weight*addition[c];
    return weight<1.;
}

template<bool Diffusion>
__global__ void limited_faces(ConvectiveFields f,AstrDeviceView base,AstrDeviceView face,AstrDeviceView diffusive,
    Extent size,size_t count,int axis,double scale,EndCells ends,int *failure)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    const FaceStencil<false> low(f,x,axis);const FaceStencil<true> high(f,x,axis);
    int xp[]={x[0],x[1],x[2]};++xp[axis];
    double l[num_conserved],r[num_conserved],delta[num_conserved],lsum=0.,rsum=0.;
    const bool left_half=half_cell(axis,x[0],size.n[0],ends),right_half=half_cell(axis,xp[0],size.n[0],ends);
    for(int c=0;c<num_conserved;++c) {
        l[c]=at(base,x[0],x[1],x[2],c+1);r[c]=at(base,xp[0],xp[1],xp[2],c+1);
        if(left_half)l[c]*=.5;
        if(right_half)r[c]*=.5;
        delta[c]=scale*(high.value(f,x,axis,c+1)-low.value(f,x,axis,c+1));
        if(!isfinite(delta[c])) {atomicMax(failure,static_cast<int>(nonfinite));return;}
        if(c>=5) {lsum+=l[c];rsum+=r[c];}
    }
    const double upper=nextafter(fmin(l[0],lsum),0.),lower=-nextafter(fmin(r[0],rsum),0.);
    const double mass=fmin(upper,fmax(lower,delta[0]));
    if(mass!=delta[0]) {
#ifdef ASTR_ST4_COUNTS
        atomicAdd(st4_limiter+0,1ULL);
#endif
        const double w=mass/delta[0];
        for(int c=1;c<num_conserved;++c)delta[c]*=w;
        delta[0]=mass;
    }
    if(!contact_correction(delta,l,r,f.temperature,x,xp)) {
        if(atomicMax(failure,static_cast<int>(invalid_composition))==ok)
            printf("ASTR_SINGLE_TEMPERATURE contact projection failed axis=%d i=%d j=%d k=%d\n",
                axis,x[0],x[1],x[2]);
        return;
    }
    double cold_energy[num_species];
    for(int s=0;s<num_species;++s)cold_energy[s]=species_thermo(s,data::temperature_bounds[0]).energy;
    double correction[num_conserved]{};
#ifdef ASTR_ST4_COUNTS
    if(limit_addition(l,r,correction,delta,cold_energy))atomicAdd(st4_limiter+1,1ULL);
#else
    limit_addition(l,r,correction,delta,cold_energy);
#endif
    if(Diffusion) {
        double core[num_conserved]{},species[num_conserved]{};
        for(int c=1;c<5;++c)core[c]=scale*diffusive_face(diffusive,x,axis,c);
        // Same factor on the nodal reconstruction of J_s and h_s*J_s.
        // Do not replace the reconstruction of the product by a product
        // of face averages, which would change the 643e operator.
        for(int c=4;c<num_conserved;++c)species[c]=scale*diffusive_face(diffusive,x,axis,c+1);
        for(int c=1;c<num_conserved;++c)if(!isfinite(core[c])||!isfinite(species[c])) {
            atomicMax(failure,static_cast<int>(invalid_transport));return;
        }
#ifdef ASTR_ST4_COUNTS
        if(limit_addition(l,r,correction,core,cold_energy))atomicAdd(st4_limiter+2,1ULL);
        if(limit_addition(l,r,correction,species,cold_energy))atomicAdd(st4_limiter+3,1ULL);
#else
        limit_addition(l,r,correction,core,cold_energy);
        limit_addition(l,r,correction,species,cold_energy);
#endif
    }
    double sum=0.,magnitude=fabs(correction[0]);
    for(int c=0;c<num_conserved;++c) {
        const double value=correction[c];
        at(face,x[0],x[1],x[2],c+1)=value;
        if(c>=5) {sum+=value;magnitude+=fabs(value);}
    }
    if(fabs(sum-correction[0])>128.*DBL_EPSILON*magnitude&&
        atomicMax(failure,static_cast<int>(invalid_composition))==ok)
        printf("ASTR_SINGLE_TEMPERATURE face closure axis=%d i=%d j=%d k=%d residual=%.17e magnitude=%.17e\n",
            axis,x[0],x[1],x[2],sum-correction[0],magnitude);
}

__global__ void physical_diffusive_faces(AstrDeviceView base,AstrDeviceView face,AstrDeviceView diffusive,
    Extent size,double scale,EndCells ends)
{
    const int id=blockIdx.x*blockDim.x+threadIdx.x;
    if(id>=size.n[1]*size.n[2])return;
    const int j=id%size.n[1],k=id/size.n[1];
    if(ends.inlet) {
        // The ghost side is a reservoir. Only the physical half-cell consumes a positivity budget.
        double q[num_conserved],delta[num_conserved]{},cold[num_species];
        for(int c=0;c<num_conserved;++c)q[c]=.5*at(base,0,j,k,c+1);
        for(int c=1;c<4;++c)delta[c]=scale*at(diffusive,0,j,k,c);
        delta[4]=scale*(at(diffusive,0,j,k,4)+at(diffusive,0,j,k,5));
        for(int s=0;s<num_species;++s) {
            delta[5+s]=scale*at(diffusive,0,j,k,6+s);
            cold[s]=species_thermo(s,data::temperature_bounds[0]).energy;
        }
        double weight=1.;
        if(!impulse_valid(q,delta,1.,cold)) {
            double lower=0.,upper=1.;
            for(int n=0;n<52;++n) {
                const double w=.5*(lower+upper);
                if(impulse_valid(q,delta,w,cold))lower=w;
                else upper=w;
            }
            weight=lower;
        }
        for(int c=0;c<num_conserved;++c)at(face,-1,j,k,c+1)=weight*delta[c];
    }
    if(ends.outlet)
        for(int c=1;c<=num_conserved;++c)at(face,size.n[0]-1,j,k,c)=0.;
}

__global__ void average_impulses(AstrDeviceView base,AstrDeviceView face,AstrDeviceView candidate,
    Extent size,size_t count,int axis,EndCells ends)
{
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=count)return;
    int x[3];index(id,size,x);
    int prev[]={x[0],x[1],x[2]};--prev[axis];
    const double volume=half_cell(axis,x[0],size.n[0]-1,ends)?2.:1.;
    for(int c=1;c<=num_conserved;++c) {
        const double q=at(base,x[0],x[1],x[2],c);
        const double left=q+volume*at(face,prev[0],prev[1],prev[2],c);
        const double right=q-volume*at(face,x[0],x[1],x[2],c);
        auto &v=at(candidate,x[0],x[1],x[2],c);
        // Average the six admissible states without rounding six copies of q/6.
        const double pair=.5*(left+right);
        if(axis==0)v=pair;
        else if(axis==1)v=.5*(v+pair);
        else v+=(pair-v)*(1./3.);
    }
}

ConvectiveFields convection_fields(const State &s)
{
    return {s.fields[ASTR_DEVICE_Q].view,s.fields[ASTR_DEVICE_VELOCITY].view,
        s.fields[ASTR_DEVICE_PRESSURE].view,s.fields[ASTR_DEVICE_SOUND_SPEED].view,s.fields[ASTR_DEVICE_TEMPERATURE].view};
}

int collective_check(void *handle,int *global_status)
{
    int local=0;const int status=astr_single_temperature_check(handle,&local);
    return status?status:astr_single_temperature_agree_status(handle,local,global_status);
}

int stage_check(void *handle,int *state_status,const char *phase,int rk=0,int axis=-1)
{
    const int status=collective_check(handle,state_status);
    if(!status&&*state_status)
        std::fprintf(stderr,"ASTR_SINGLE_TEMPERATURE failure phase=%s rk=%d axis=%d status=%d\n",
            phase,rk,axis,*state_status);
    return status;
}

int refresh_transported_state(void *handle,const int ends[2],const double *targets,int *state_status)
{
    const auto &s=*static_cast<State *>(handle);
    int status=0;
    for(int d=0;d<3;++d) {
        status=astr_device_exchange_axis(handle,ASTR_DEVICE_Q,d,0);if(status)return status;
    }
    const int first[]={ends[0]?0:-s.halo,-s.halo,-s.halo};
    const int last[]={s.upper[0]+(ends[1]?0:s.halo),s.upper[1]+s.halo,s.upper[2]+s.halo};
    status=astr_single_temperature_refresh(handle,first,last);if(status)return status;
    if(ends[0]||ends[1]) {
        status=astr_single_temperature_open_ghosts(handle,ends,targets);if(status)return status;
    }
    return stage_check(handle,state_status,"transport state refresh");
}
}

static int cfl_rates(void *handle,const double inverse_spacing[3],EndCells ends,double rates[3])
{
    if(!handle||!rates||!inverse_spacing)return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto sound=s.fields[ASTR_DEVICE_SOUND_SPEED].view;
    if(!sound.data)return ASTR_DEVICE_NOT_ALLOCATED;
    Spacing spacing{};
    Extent size{};
    size_t count=1;
    for(int d=0;d<3;++d) {
        spacing.inverse[d]=inverse_spacing[d];
        if(!(spacing.inverse[d]>0.)||!std::isfinite(spacing.inverse[d]))return ASTR_DEVICE_INVALID_ARGUMENT;
        size.n[d]=s.upper[d]+1;count*=size.n[d];
    }
    constexpr size_t bytes=3*sizeof(double);
    if(!s.cfl_values) {
        const auto status=cudaMalloc(&s.cfl_values,bytes);
        if(status!=cudaSuccess)return static_cast<int>(status);
    }
    auto status=cudaMemsetAsync(s.cfl_values,0,bytes,s.stream);
    if(status!=cudaSuccess)return static_cast<int>(status);
    cfl_rates_kernel<<<(count+threads-1)/threads,threads,0,s.stream>>>(s.fields[ASTR_DEVICE_VELOCITY].view,
        sound,size,count,spacing,ends,reinterpret_cast<unsigned long long *>(s.cfl_values));
    const int launch=astr::finish_launch(s);if(launch)return launch;
    status=cudaMemcpyAsync(rates,s.cfl_values,bytes,cudaMemcpyDeviceToHost,s.stream);
    if(status==cudaSuccess)status=cudaStreamSynchronize(s.stream);
    if(status!=cudaSuccess)return static_cast<int>(status);
    for(int d=0;d<3;++d)if(!(rates[d]>0.)||!std::isfinite(rates[d]))return ASTR_DEVICE_NONPHYSICAL;
    return 0;
}

extern "C" int astr_single_temperature_cfl_rates(void *handle,const double inverse_spacing[3],double rates[3])
{
    return cfl_rates(handle,inverse_spacing,{false,false},rates);
}

extern "C" int astr_single_temperature_open_cfl_rates(void *handle,const double inverse_spacing[3],
    const int ends[2],double rates[3])
{
    return cfl_rates(handle,inverse_spacing,{ends[0]!=0,ends[1]!=0},rates);
}

extern "C" int astr_single_temperature_convective_faces(void *handle,int axis,int sixth_order)
{
    if(!handle||axis<0||axis>2||(sixth_order!=0&&sixth_order!=1))return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto f=convection_fields(s);
    if(!f.sound.data)return ASTR_DEVICE_NOT_ALLOCATED;
    if(s.upper[axis]<1||s.halo<(sixth_order?2:1))return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &faces=s.fields[ASTR_DEVICE_INTERFACE_FLUX];
    if(!faces.view.data) {
        const int status=astr::allocate_field(faces,s.upper,1,4,num_conserved);
        if(status)return status;
    }
    Extent size{{s.upper[0]+1,s.upper[1]+1,s.upper[2]+1}};
    --size.n[axis];
    const size_t count=static_cast<size_t>(size.n[0])*size.n[1]*size.n[2];
    if(sixth_order)
        convective_faces<true><<<(count+threads-1)/threads,threads,0,s.stream>>>(f,faces.view,size,count,axis);
    else
        convective_faces<false><<<(count+threads-1)/threads,threads,0,s.stream>>>(f,faces.view,size,count,axis);
    return astr::finish_launch(s);
}

static int rk_transport(void *handle,const double inverse_spacing[3],double dt,int *state_status,bool diffusion,
    const int ends[2],const double *targets)
{
    if(!handle||!inverse_spacing||!state_status||!(dt>0.)||!std::isfinite(dt))
        return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    const auto f=convection_fields(s);
    if(!f.sound.data||!s.transport)return ASTR_DEVICE_NOT_ALLOCATED;
    if(s.halo<(diffusion?3:2))return ASTR_DEVICE_INVALID_ARGUMENT;
    for(int d=0;d<3;++d)
        if(s.upper[d]<s.halo||!(inverse_spacing[d]>0.)||!std::isfinite(6.*dt*inverse_spacing[d]))
            return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &budget=s.fields[base_field];
    int status=0;
    if(!budget.view.data)status=astr::allocate_field(budget,s.upper,s.halo,4,num_conserved);
    if(status)return status;
    const auto base=budget.view,save=s.fields[ASTR_DEVICE_SAVE].view,rhs=s.fields[ASTR_DEVICE_RHS].view,
        temp=s.fields[ASTR_DEVICE_TEMPERATURE].view;
    const Extent size{{s.upper[0]+1,s.upper[1]+1,s.upper[2]+1}};
    const size_t count=static_cast<size_t>(size.n[0])*size.n[1]*size.n[2],blocks=(count+threads-1)/threads;
    const EndCells open{ends[0]!=0,ends[1]!=0};
    const size_t end_blocks=(static_cast<size_t>(size.n[1])*size.n[2]+threads-1)/threads;
    constexpr double a[]={0.,.75,1./3.},b[]={1.,.25,2./3.};
    copy_physical<<<blocks,threads,0,s.stream>>>(f.q,save,size,count);
    status=astr::finish_launch(s);if(status)return status;
    for(int rk=0;rk<3;++rk) {
        status=refresh_transported_state(handle,ends,targets,state_status);if(status||*state_status)return status;
        rk_combine<<<blocks,threads,0,s.stream>>>(f.q,save,base,size,count,a[rk]);
        status=astr::finish_launch(s);if(status)return status;
        for(int d=0;d<3;++d) {
            status=astr_single_temperature_convective_faces(handle,d,0);if(status)return status;
            if(d==0&&(open.inlet||open.outlet)) {
                physical_euler_faces<<<end_blocks,threads,0,s.stream>>>(f,s.fields[ASTR_DEVICE_INTERFACE_FLUX].view,size,open);
                status=astr::finish_launch(s);if(status)return status;
            }
            status=astr_single_temperature_exchange_faces(handle,d);if(status)return status;
            low_residual<<<blocks,threads,0,s.stream>>>(base,s.fields[ASTR_DEVICE_INTERFACE_FLUX].view,
                size,count,d,b[rk]*dt*inverse_spacing[d],open);
            status=astr::finish_launch(s);if(status)return status;
        }
        validate_cells<false><<<blocks,threads,0,s.stream>>>(base,temp,size,count,s.fluid_failure);
        status=astr::finish_launch(s);if(status)return status;
        status=stage_check(handle,state_status,"low-order reference",rk+1);if(status||*state_status)return status;
        for(int d=0;d<3;++d) {status=astr_device_exchange_axis(handle,base_field,d,0);if(status)return status;}
        if(diffusion) {
            status=astr_single_temperature_transport_properties(handle);if(status)return status;
            status=stage_check(handle,state_status,"transport properties",rk+1);if(status||*state_status)return status;
        }
        const auto face=s.fields[ASTR_DEVICE_INTERFACE_FLUX].view;
        for(int d=0;d<3;++d) {
            auto face_size=size;--face_size.n[d];
            const size_t faces=count/size.n[d]*face_size.n[d];
            const double scale=6.*b[rk]*dt*inverse_spacing[d];
#ifdef ASTR_ST4_COUNTS
            unsigned long long counters[4]{};
            const auto reset=cudaMemcpyToSymbolAsync(st4_limiter,counters,sizeof(counters),0,cudaMemcpyHostToDevice,s.stream);
            if(reset!=cudaSuccess)return static_cast<int>(reset);
#endif
            if(diffusion) {
                status=astr_single_temperature_diffusive_nodes(handle,inverse_spacing,d);if(status)return status;
                status=stage_check(handle,state_status,"nodal diffusion",rk+1,d);if(status||*state_status)return status;
                status=astr_device_exchange_axis(handle,ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX,d,0);if(status)return status;
                limited_faces<true><<<(faces+threads-1)/threads,threads,0,s.stream>>>(f,base,face,
                    s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX].view,face_size,faces,d,scale,open,s.fluid_failure);
            } else {
                limited_faces<false><<<(faces+threads-1)/threads,threads,0,s.stream>>>(f,base,face,{},
                    face_size,faces,d,scale,open,s.fluid_failure);
            }
            status=astr::finish_launch(s);if(status)return status;
            status=stage_check(handle,state_status,"interior face limitation",rk+1,d);if(status||*state_status)return status;
#ifdef ASTR_ST4_COUNTS
            const auto read=cudaMemcpyFromSymbol(counters,st4_limiter,sizeof(counters));
            if(read!=cudaSuccess)return static_cast<int>(read);
            std::printf("ASTR_ST4_LIMITER %d %d %zu %llu %llu %llu %llu\n",
                rk+1,d+1,faces,counters[0],counters[1],counters[2],counters[3]);
#endif
            if(d==0&&(open.inlet||open.outlet)) {
                physical_diffusive_faces<<<end_blocks,threads,0,s.stream>>>(base,face,
                    s.fields[ASTR_DEVICE_SINGLE_TEMPERATURE_DIFFUSIVE_FLUX].view,size,scale,open);
                status=astr::finish_launch(s);if(status)return status;
            }
            status=astr_single_temperature_exchange_faces(handle,d);if(status)return status;
            average_impulses<<<blocks,threads,0,s.stream>>>(base,face,rhs,size,count,d,open);
            status=astr::finish_launch(s);if(status)return status;
        }
        validate_cells<true><<<blocks,threads,0,s.stream>>>(rhs,temp,size,count,s.fluid_failure);
        status=astr::finish_launch(s);if(status)return status;
        status=stage_check(handle,state_status,"RK candidate",rk+1);if(status||*state_status)return status;
        copy_physical<<<blocks,threads,0,s.stream>>>(rhs,f.q,size,count);
        status=astr::finish_launch(s);if(status)return status;
    }
    return refresh_transported_state(handle,ends,targets,state_status);
}

extern "C" int astr_single_temperature_rk_convection(void *handle,const double inverse_spacing[3],double dt,int *state_status)
{
    const int ends[]={0,0};
    return rk_transport(handle,inverse_spacing,dt,state_status,false,ends,nullptr);
}

extern "C" int astr_single_temperature_rk_transport(void *handle,const double inverse_spacing[3],double dt,int *state_status)
{
    const int ends[]={0,0};
    return rk_transport(handle,inverse_spacing,dt,state_status,true,ends,nullptr);
}

extern "C" int astr_single_temperature_refresh_open(void *handle,const int ends[2],const double *targets,int *state_status)
{
    return refresh_transported_state(handle,ends,targets,state_status);
}

extern "C" int astr_single_temperature_rk_transport_open(void *handle,const double inverse_spacing[3],double dt,
    const int ends[2],const double *targets,int *state_status)
{
    return rk_transport(handle,inverse_spacing,dt,state_status,true,ends,targets);
}

static int strang_step(void *handle,const double inverse_spacing[3],double dt,double initial_chemistry_step,
    double rtol,const double *atol_mass_fraction,int max_attempts,int *state_status,const int ends[2],const double *targets)
{
    if(!handle||!inverse_spacing||!atol_mass_fraction||!state_status||!(dt>0.)||!std::isfinite(dt))
        return ASTR_DEVICE_INVALID_ARGUMENT;
    auto &s=*static_cast<State *>(handle);
    if(!s.transport||s.halo<3)return ASTR_DEVICE_INVALID_ARGUMENT;
    const int origin[]={0,0,0};
    int status=astr_single_temperature_refresh(handle,origin,s.upper);if(status)return status;
    status=stage_check(handle,state_status,"initial chemistry state");if(status||*state_status)return status;
    for(int half=0;half<2;++half) {
        status=astr_single_temperature_advance(handle,origin,s.upper,.5*dt,initial_chemistry_step,rtol,atol_mass_fraction,max_attempts);
        if(status)return status;
        status=stage_check(handle,state_status,half==0?"first chemistry half":"second chemistry half");
        if(status||*state_status)return status;
        if(half==0) {
            status=rk_transport(handle,inverse_spacing,dt,state_status,true,ends,targets);
            if(status||*state_status)return status;
        }
    }
    return refresh_transported_state(handle,ends,targets,state_status);
}

extern "C" int astr_single_temperature_strang_step(void *handle,const double inverse_spacing[3],double dt,
    double initial_chemistry_step,double rtol,const double *atol_mass_fraction,int max_attempts,int *state_status)
{
    const int ends[]={0,0};
    return strang_step(handle,inverse_spacing,dt,initial_chemistry_step,rtol,atol_mass_fraction,max_attempts,
        state_status,ends,nullptr);
}

extern "C" int astr_single_temperature_strang_open_step(void *handle,const double inverse_spacing[3],double dt,
    double initial_chemistry_step,double rtol,const double *atol_mass_fraction,int max_attempts,
    const int ends[2],const double *targets,int *state_status)
{
    return strang_step(handle,inverse_spacing,dt,initial_chemistry_step,rtol,atol_mass_fraction,max_attempts,
        state_status,ends,targets);
}
