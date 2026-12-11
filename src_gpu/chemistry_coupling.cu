#include <new>
#include "chemistry_half_step.cuh"

namespace astr {
struct Air5ChemistryPlan {
    AstrAir5ChemistryOptions options{};
    AstrAir5ChemistryReport *report=nullptr;
    int64_t total=0;
};
int release_air5_chemistry(Air5ChemistryPlan *plan)
{
    if(!plan) return 0;
    const int status=static_cast<int>(cudaFree(plan->report));
    delete plan;
    return status;
}
}

extern "C" int astr_device_air5_chemistry_prepare(void *handle,const AstrAir5ChemistryOptions *options)
{
    if(!handle || !options || options->block_size<=0) return ASTR_DEVICE_INVALID_ARGUMENT;
    State &s=*static_cast<State *>(handle);
    if(!s.air5_ready || s.air5_chemistry) return ASTR_DEVICE_INVALID_ARGUMENT;
    s.air5_chemistry=new(std::nothrow) astr::Air5ChemistryPlan{};
    if(!s.air5_chemistry) return static_cast<int>(cudaErrorMemoryAllocation);
    auto &plan=*s.air5_chemistry;plan.options=*options;
    int status=static_cast<int>(cudaMalloc(&plan.report,sizeof(AstrAir5ChemistryReport)));
    if(status!=0) return status;
    if(options->compensated) {
        status=astr::allocate_field(s.fields[ASTR_DEVICE_AIR5_CARRY],s.upper,0,4,11);
        if(status!=0) return status;
        status=static_cast<int>(cudaMemsetAsync(s.fields[ASTR_DEVICE_AIR5_CARRY].view.data,0,
                                               s.fields[ASTR_DEVICE_AIR5_CARRY].bytes,s.stream));
        if(status!=0) return status;
    }
    if(options->history_enabled) {
        status=astr::allocate_field(s.fields[ASTR_DEVICE_AIR5_HISTORY],s.upper,0,3);
        if(status!=0) return status;
        status=static_cast<int>(cudaMemsetAsync(s.fields[ASTR_DEVICE_AIR5_HISTORY].view.data,0,
                                               s.fields[ASTR_DEVICE_AIR5_HISTORY].bytes,s.stream));
        if(status!=0) return status;
    }
    return astr_device_air5_chemistry_begin(handle);
}
extern "C" int astr_device_air5_chemistry_begin(void *handle)
{
    if(!handle) return ASTR_DEVICE_INVALID_ARGUMENT;
    State &s=*static_cast<State *>(handle);
    if(!s.air5_chemistry) return ASTR_DEVICE_NOT_ALLOCATED;
    s.air5_chemistry->total=0;
    begin_kernel<<<1,1,0,s.stream>>>(s.air5_chemistry->report);
    return astr::finish_launch(s);
}
extern "C" int astr_device_air5_chemistry_region(void *handle,const int first[3],const int last[3],double duration,int collect)
{
    if(!handle || !first || !last) return ASTR_DEVICE_INVALID_ARGUMENT;
    State &s=*static_cast<State *>(handle);
    if(!s.air5_chemistry) return ASTR_DEVICE_NOT_ALLOCATED;
    ChemistryBox box{};box.count=1;
    for(int d=0;d<3;++d) {
        if(first[d]<0 || last[d]>s.upper[d] || first[d]>last[d]) return ASTR_DEVICE_INVALID_ARGUMENT;
        box.first[d]=first[d];box.size[d]=last[d]-first[d]+1;box.count*=box.size[d];
    }
    auto &plan=*s.air5_chemistry;plan.total+=box.count;
    const dim3 block(plan.options.block_size),grid((box.count+block.x-1)/block.x);
    const AstrDeviceView q=s.fields[ASTR_DEVICE_Q].view,rho=s.fields[ASTR_DEVICE_RHO].view,
        vel=s.fields[ASTR_DEVICE_VELOCITY].view,t=s.fields[ASTR_DEVICE_TEMPERATURE].view,
        tv=s.fields[ASTR_DEVICE_AIR5_TV].view,p=s.fields[ASTR_DEVICE_PRESSURE].view,
        y=s.fields[ASTR_DEVICE_AIR5_SPECIES].view,carry=s.fields[ASTR_DEVICE_AIR5_CARRY].view,
        history=s.fields[ASTR_DEVICE_AIR5_HISTORY].view;
    if(!plan.options.specialized_dispatch)
        half_step_kernel<-1><<<grid,block,0,s.stream>>>(q,rho,vel,t,tv,p,y,carry,history,box,duration,plan.options,collect!=0,plan.report);
    else if(collect)
        half_step_kernel<1><<<grid,block,0,s.stream>>>(q,rho,vel,t,tv,p,y,carry,history,box,duration,plan.options,true,plan.report);
    else
        half_step_kernel<0><<<grid,block,0,s.stream>>>(q,rho,vel,t,tv,p,y,carry,history,box,duration,plan.options,false,plan.report);
    // Preserve workspace allocation flags across the ordered chemistry stage.
    return astr::finish_launch(s);
}
extern "C" int astr_device_air5_chemistry_status(void *handle,int *status)
{
    if(!handle || !status) return ASTR_DEVICE_INVALID_ARGUMENT;
    State &s=*static_cast<State *>(handle);
    if(!s.air5_chemistry) return ASTR_DEVICE_NOT_ALLOCATED;
    const int result=static_cast<int>(cudaMemcpyAsync(status,&s.air5_chemistry->report->status,sizeof(int),
                                                      cudaMemcpyDeviceToHost,s.stream));
    return result!=0?result:static_cast<int>(cudaStreamSynchronize(s.stream));
}
extern "C" int astr_device_air5_chemistry_report(void *handle,AstrAir5ChemistryReport *report)
{
    if(!handle || !report) return ASTR_DEVICE_INVALID_ARGUMENT;
    State &s=*static_cast<State *>(handle);
    if(!s.air5_chemistry) return ASTR_DEVICE_NOT_ALLOCATED;
    int status=static_cast<int>(cudaMemcpyAsync(report,s.air5_chemistry->report,sizeof(*report),cudaMemcpyDeviceToHost,s.stream));
    if(status!=0) return status;
    status=static_cast<int>(cudaStreamSynchronize(s.stream));
    if(status==0) report->total=s.air5_chemistry->total;
    return status;
}
