#include <cuda_runtime.h>
#include "single_temperature_thermochemistry.cuh"
#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
#include "single_temperature_ros2.cuh"
#include "single_temperature_open_boundary.cuh"
#include "single_temperature_rk_density.cuh"
#endif
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
extern "C" void single_temperature_metadata_probe(int counts[4],char digest[64]);
#endif

namespace {
using namespace astr::single_temperature;
constexpr int input_width=6+num_species, rates_offset=5+3*num_species+num_active*num_active;
#if defined(ASTR_SINGLE_TEMPERATURE_TROE)
constexpr int output_width=rates_offset+2*num_reactions;
#elif defined(ASTR_SINGLE_TEMPERATURE_NASA9)
constexpr int output_width=rates_offset+num_reactions;
#else
constexpr int output_width=rates_offset;
#endif
#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
constexpr int advance_input_width=9+2*num_species,advance_diagnostics=16;
constexpr int reactor_probe_attempt_limit=120000;
constexpr int trace_input_width=5+num_species+data::num_conserved;
constexpr int trace_output_width=2*data::num_conserved;
#endif

__global__ void evaluate(int n,const double *input,double *output,int *status)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    const double *q=input+input_width*i,*z=q+6;
    double *out=output+output_width*i;
    double t=0.;
    int result=temperature_from_state(q[0],q+1,q[4],z,q[5],t);
    if(!result) {
        const MixtureThermo prop=mixture_thermo(t,z);
        out[0]=t;out[1]=t*prop.gas_density;out[2]=(prop.cv+prop.gas_density)/q[0];
        for(int s=0;s<num_species;++s)out[5+s]=species_thermo(s,t).enthalpy;
        result=mixture_transport(t,out[1],z,out[3],out[4],out+5+num_species);
        if(!result) {
#if defined(ASTR_SINGLE_TEMPERATURE_TROE)
            result=source_at_temperature<num_active>(t,z,out+5+2*num_species,out+5+3*num_species,
                out+rates_offset,nullptr,out+rates_offset+num_reactions);
#elif defined(ASTR_SINGLE_TEMPERATURE_NASA9)
            result=source_at_temperature<num_active>(t,z,out+5+2*num_species,out+5+3*num_species,out+rates_offset);
#else
            result=source_at_temperature<num_active>(t,z,out+5+2*num_species,out+5+3*num_species);
#endif
        }
    }
    status[i]=result;
}

#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
template<int block_size>
__device__ int advance_model(const double *q,double *out,int diagnostics,double threshold)
{
    const double *z=q+6,*options=z+num_species;
    Ros2Counts counts;
    Ros2Workspace workspace;
    out[0]=q[5];
    const int status=ros2_advance<block_size>(q[0],q+1,q[4],z,options[0],options[1],options[2],options+3,
        reactor_probe_attempt_limit,
        out[0],out+diagnostics,out[1],counts,workspace,threshold);
    out[2]=counts.accepted;out[3]=counts.rejected;out[4]=counts.source;out[5]=counts.jacobian;
    out[6]=counts.state_rejected;out[7]=counts.elapsed;
    out[8]=counts.last_state_rejection;out[9]=counts.terminal_closure;
    out[10]=counts.first_negative_species;out[11]=counts.first_negative_phase;
    out[12]=counts.first_negative_value;out[13]=counts.first_negative_step;
    out[14]=counts.projected;out[15]=counts.max_projection_error;
    if(diagnostics>advance_diagnostics) {
        out[16]=counts.skipped;
        out[17]=counts.max_projection_mass_fraction;
    }
    return status;
}

__global__ void advance(int n,const double *input,double *output,int *status,int diagnostics,double threshold)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double *q=input+advance_input_width*i;
    double *out=output+2*(diagnostics+num_species)*i;
    status[2*i]=advance_model<num_active>(q,out,diagnostics,threshold);
    status[2*i+1]=advance_model<num_species>(q,out+diagnostics+num_species,diagnostics,threshold);
}

__global__ void boundary_traces(int n,const double *input,double *output,int *status)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double *in=input+trace_input_width*i;
    double *out=output+trace_output_width*i;
    OpenBoundaryTargets target{in[0],in[1],in[2],{}};
    for(int s=0;s<num_species;++s)target.inlet_species[s]=in[5+s];
    status[2*i]=premixed_inlet_trace(target,in[3],out);
    status[2*i+1]=pressure_outlet_trace(target,in[4],in+5+num_species,out+data::num_conserved);
}

__global__ void rk_density(int n,const double *input,double *output,int *status)
{
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    const double *q=input+input_width*i;
    status[i]=rk_writeback_density(q[0],q+1,q[4],q+6,q[5],output[2*i],output[2*i+1]);
}
#endif

void check(cudaError_t result)
{
    if(result==cudaSuccess) return;
    std::fprintf(stderr,"%s\n",cudaGetErrorString(result));
    std::exit(1);
}

#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
__global__ void evaluate_rate_range(double *rates)
{
    arrhenius_coefficients(1.e200,-1000.,1000.,true,rates[0],rates[1]);
    arrhenius_coefficients(-1.e200,-1000.,1000.,true,rates[2],rates[3]);
    arrhenius_coefficients(0.,-1000.,1000.,true,rates[4],rates[5]);
    arrhenius_coefficients(1.e200,-1000.,1000.,false,rates[6],rates[7]);
}

int rate_range()
{
    double *device,rates[8];
    check(cudaMalloc(&device,sizeof(rates)));
    evaluate_rate_range<<<1,1>>>(device);
    check(cudaMemcpy(rates,device,sizeof(rates),cudaMemcpyDeviceToHost));
    check(cudaFree(device));
    const double forward=static_cast<double>(1.e200L*std::exp(-1000.L));
    const double expected[8]={forward,1.e200,-forward,-1.e200,0.,0.,forward,0.};
    for(int i=0;i<8;++i) {
        if(expected[i]==0.?rates[i]!=0.:!(std::abs(rates[i]/expected[i]-1.)<=3.e-13)) {
            std::fprintf(stderr,"single-temperature rate %d: actual=%.17g expected=%.17g\n",i,rates[i],expected[i]);
            return 1;
        }
    }
    std::puts("SINGLE_TEMPERATURE_RATE_RANGE_PASS finite forward and reverse, signed and zero A, irreversible reverse");
    return 0;
}
#endif
}

int main(int argc,char **argv)
{
    int input_stride=input_width,output_stride=output_width,status_stride=1;
#ifdef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
    if(argc!=3)return 2;
#else
    if(argc==2&&std::strcmp(argv[1],"--rate-range")==0)return rate_range();
    const bool extended=argc==5&&std::strcmp(argv[3],"activity")==0;
    const bool integrate=extended||(argc==4&&std::strcmp(argv[3],"advance")==0);
    double threshold=0.;
    if(extended) {
        char *end;
        threshold=std::strtod(argv[4],&end);
        if(end==argv[4]||*end!='\0'||!std::isfinite(threshold)||threshold<0.) return 2;
    }
    const int diagnostics=advance_diagnostics+2*int(extended);
    const bool traces=argc==4&&std::strcmp(argv[3],"boundary-trace")==0;
    const bool density=argc==4&&std::strcmp(argv[3],"rk-density")==0;
    if(argc!=3&&!integrate&&!traces&&!density)return 2;
    int counts[4];char digest[64];
    single_temperature_metadata_probe(counts,digest);
    if(counts[0]!=num_species||counts[1]!=data::num_conserved||counts[2]!=num_reactions||
        counts[3]!=num_active||std::memcmp(digest,data::mechanism_digest,64)) return 3;
    input_stride=integrate?advance_input_width:traces?trace_input_width:input_width;
    output_stride=integrate?2*(diagnostics+num_species):traces?trace_output_width:density?2:output_width;
    status_stride=integrate||traces?2:1;
#endif
    FILE *f=std::fopen(argv[1],"rb");
    if(!f) return 2;
    int n=0;
    if(std::fread(&n,sizeof(n),1,f)!=1||n<=0) return 2;
    std::vector<double> input(size_t(n)*input_stride),output(size_t(n)*output_stride);
    std::vector<int> statuses(size_t(n)*status_stride);
    if(std::fread(input.data(),sizeof(double),input.size(),f)!=input.size()||std::fclose(f)!=0) return 2;
    double *xd,*od;int *sd;
    check(cudaMalloc(&xd,input.size()*sizeof(double)));
    check(cudaMalloc(&od,output.size()*sizeof(double)));
    check(cudaMalloc(&sd,statuses.size()*sizeof(int)));
    check(cudaMemcpy(xd,input.data(),input.size()*sizeof(double),cudaMemcpyHostToDevice));
    check(cudaMemset(od,0,output.size()*sizeof(double)));
#ifndef ASTR_SINGLE_TEMPERATURE_SAME_STATE_ONLY
    if(integrate) advance<<<(n+127)/128,128>>>(n,xd,od,sd,diagnostics,threshold);
    else if(traces) boundary_traces<<<(n+127)/128,128>>>(n,xd,od,sd);
    else if(density) rk_density<<<(n+127)/128,128>>>(n,xd,od,sd);
    else
#endif
        evaluate<<<(n+127)/128,128>>>(n,xd,od,sd);
    check(cudaGetLastError());check(cudaDeviceSynchronize());
    check(cudaMemcpy(output.data(),od,output.size()*sizeof(double),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(statuses.data(),sd,statuses.size()*sizeof(int),cudaMemcpyDeviceToHost));
    check(cudaFree(xd));check(cudaFree(od));check(cudaFree(sd));
    f=std::fopen(argv[2],"wb");
    if(!f) return 2;
    const bool complete=std::fwrite(statuses.data(),sizeof(int),statuses.size(),f)==statuses.size() &&
        std::fwrite(output.data(),sizeof(double),output.size(),f)==output.size();
    return std::fclose(f)==0&&complete?0:2;
}
