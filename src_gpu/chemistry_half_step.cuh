#pragma once
#include "device_state_internal.cuh"
#include "chemistry_coupling.h"
#include "chemistry_ros2_math.cuh"

namespace {
using astr::at;
using astr::State;
struct ChemistryBox {int first[3],size[3];size_t count;};

__global__ void begin_kernel(AstrAir5ChemistryReport *report)
{
    *report=AstrAir5ChemistryReport{};
    for(int i=0;i<3;++i) report->minimum_bits[i]=__double_as_longlong(DBL_MAX);
}
__device__ void record_failure(AstrAir5ChemistryReport *report,int i,int j,int k,int status,int phase,
    const double q[11],const double carry[6],bool compensated)
{
    atomicMax(&report->status,status);
    if(atomicCAS(report->failure,0,1)!=0) return;
    report->failure[1]=i;report->failure[2]=j;report->failure[3]=k;
    report->failure[4]=status;report->failure[5]=phase;
    for(int c=0;c<11;++c) report->failure_q[c]=q[c];
    for(int c=0;c<6;++c) report->failure_carry[c]=compensated?carry[c]:0.;
}
__device__ void minimum_bits(int64_t *address,double value)
{
    auto *word=reinterpret_cast<unsigned long long *>(address);
    unsigned long long old=*word;
    const long long incoming=__double_as_longlong(value);
    while(incoming<static_cast<long long>(old)) {
        const unsigned long long previous=old;
        old=atomicCAS(word,previous,static_cast<unsigned long long>(incoming));
        if(old==previous) break;
    }
}
__device__ void maximum_bits(int64_t *address,double value)
{
    auto *word=reinterpret_cast<unsigned long long *>(address);
    unsigned long long old=*word;
    const long long incoming=__double_as_longlong(value);
    while(incoming>static_cast<long long>(old)) {
        const unsigned long long previous=old;
        old=atomicCAS(word,previous,static_cast<unsigned long long>(incoming));
        if(old==previous) break;
    }
}

template<int diagnostics>
__global__ void half_step_kernel(AstrDeviceView q,AstrDeviceView rho,AstrDeviceView vel,AstrDeviceView t,
    AstrDeviceView tv,AstrDeviceView p,AstrDeviceView y,AstrDeviceView carry,AstrDeviceView history,
    ChemistryBox box,double duration,AstrAir5ChemistryOptions options,bool collect_flag,AstrAir5ChemistryReport *report)
{
    using namespace astr::air5;
    const size_t id=static_cast<size_t>(blockIdx.x)*blockDim.x+threadIdx.x;
    if(id>=box.count) return;
    const int i=id%box.size[0]+box.first[0],j=(id/box.size[0])%box.size[1]+box.first[1];
    const int k=id/(static_cast<size_t>(box.size[0])*box.size[1])+box.first[2];
    double local_q[11],input[6],final_state[6],trial_carry[6],original_carry[6],atol[6],suggested,trial_history=0;
    for(int c=0;c<11;++c) local_q[c]=at(q,i,j,k,c+1);
    for(int c=0;c<6;++c) {
        input[c]=local_q[5+c];
        original_carry[c]=options.compensated?at(carry,i,j,k,6+c):0.;trial_carry[c]=original_carry[c];
        atol[c]=c<5?options.atol_factor*local_q[0]:options.ev_atol_factor*fmax(fabs(input[5]),1.);
    }
    ActivityBranch branch=activity_full;
    int status=ok;
    const bool local=options.local_activity[0]>0.;
    if(local)
        status=local_activity_branch(local_q[0],local_q+1,local_q[4],input,duration,
            options.local_activity[0],options.local_activity[1],branch);
    const bool use_history=options.history_enabled && branch==activity_full;
    Ros2Counts counts;
    bool skipped=branch==activity_skip;
    if(status==ok && branch==activity_skip) {
        for(int c=0;c<6;++c) {
            if(options.compensated && !astr::air5::finite(original_carry[c])) status=nonfinite;
            final_state[c]=input[c];
        }
    } else if(status==ok) {
        if(use_history) trial_history=at(history,i,j,k);
        const bool vibration_only=branch==activity_vibration;
        const bool project=options.terminal_projection!=0&&!vibration_only &&
            (options.source_mode==coupled||options.source_mode==chemical);
        double flow_carry[5];
        if(project && options.compensated)
            for(int c=0;c<5;++c)flow_carry[c]=at(carry,i,j,k,c+1);
        status=ros2_advance(local_q[0],local_q+1,local_q[4],input,duration,duration,
            options.rtol,atol,200000,final_state,suggested,counts,vibration_only?vt_only:options.source_mode,
            options.source_only!=0,options.compensated?trial_carry:nullptr,use_history?&trial_history:nullptr,
            &options.activity_threshold,&skipped,vibration_only,project,project&&options.compensated?flow_carry:nullptr);
    }
    if(local) ++counts.rhs;
    if(status!=0) {
        record_failure(report,i,j,k,status,1,local_q,original_carry,options.compensated!=0);
        return;
    }
    for(int c=0;c<6;++c) local_q[5+c]=final_state[c];
    double density,velocity[3],temperature,vibration,pressure,fractions[5];
    status=astr::air5::conservative_to_primitive(local_q,options.preserve_all!=0,density,velocity,
                                               temperature,fractions,vibration,pressure);
    if(status!=0) {
        // Keep the captured failure state at the input phase, as in the original kernel.
        for(int c=0;c<11;++c) local_q[c]=at(q,i,j,k,c+1);
        record_failure(report,i,j,k,status,2,local_q,original_carry,options.compensated!=0);
        return;
    }
    const int write_from=branch==activity_skip?6:(branch==activity_vibration?5:0);
    for(int c=write_from;c<6;++c) {
        at(q,i,j,k,6+c)=final_state[c];
        if(options.compensated) at(carry,i,j,k,6+c)=trial_carry[c];
    }
    if(use_history) at(history,i,j,k)=trial_history;
    at(rho,i,j,k)=density;at(t,i,j,k)=temperature;at(tv,i,j,k)=vibration;at(p,i,j,k)=pressure;
    for(int c=0;c<3;++c) at(vel,i,j,k,c+1)=velocity[c];
    for(int c=0;c<5;++c) at(y,i,j,k,c+1)=fractions[c];
    const bool collect=diagnostics<0?collect_flag:diagnostics!=0;
    if(collect) {
        const int values[4]={counts.accepted,counts.rejected,counts.rhs,counts.jacobian};
        for(int c=0;c<4;++c) atomicMax(report->max_counts+c,values[c]);
        if(counts.projection_faces) {
            atomicAdd(reinterpret_cast<unsigned long long *>(&report->projected),
                static_cast<unsigned long long>(counts.projected));
            atomicAdd(reinterpret_cast<unsigned long long *>(&report->projection_faces),
                static_cast<unsigned long long>(counts.projection_faces));
            maximum_bits(&report->max_projection_bits,counts.max_projection);
        }
#ifdef ASTR_AIR5_WORKLOAD_PROBE
        for(int c=0;c<4;++c)
            atomicAdd(reinterpret_cast<unsigned long long *>(report->sum_counts+c),
                      static_cast<unsigned long long>(values[c]));
#endif
        double minimum=final_state[0];for(int c=1;c<5;++c) minimum=fmin(minimum,final_state[c]);
        minimum_bits(report->minimum_bits,minimum);minimum_bits(report->minimum_bits+1,temperature);
        minimum_bits(report->minimum_bits+2,vibration);
        maximum_bits(report->maximum_bits,temperature);maximum_bits(report->maximum_bits+1,vibration);
        if(skipped) atomicAdd(reinterpret_cast<unsigned long long *>(&report->skipped),1ULL);
        if(branch==activity_vibration) atomicAdd(reinterpret_cast<unsigned long long *>(&report->vibration_only),1ULL);
    }
}
}
