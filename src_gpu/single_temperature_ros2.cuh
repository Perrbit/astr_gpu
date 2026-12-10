#pragma once
#include "single_temperature_projection.cuh"

namespace astr { namespace single_temperature {
constexpr double ros2_gamma=1.707106781186547524400844362104849039;
struct Ros2Counts {
    int accepted=0,rejected=0,source=0,jacobian=0,state_rejected=0;
    double elapsed=0.;
    int last_state_rejection=ok;
    double terminal_closure=0.;
    int first_negative_species=-1,first_negative_phase=0;
    double first_negative_value=0.,first_negative_step=0.;
    int projected=0;
    double max_projection_error=0.;
    double max_projection_mass_fraction=0.;
    double activity_score=0.;
    bool skipped=false;
};

// GPUFusion/DCU does not reliably execute the large per-thread ROS-2 local
// arrays emitted for this fixed mechanism. One independent workspace per
// chemistry thread keeps the same arithmetic while placing the storage in the
// block's shared memory.
struct Ros2Workspace {
    double current[num_species],atol[num_species],result[num_species];
    double lu[num_species*num_species],k1[num_species],k2[num_species];
    double work[num_species],source[num_species];
    int pivot[num_species];
};

template<int n>
__device__ inline int lu_factor(double *a,int *pivot)
{
    for(int k=0;k<n;++k) {
        int row=k;
        for(int i=k+1;i<n;++i) if(fabs(a[i+n*k])>fabs(a[row+n*k]))row=i;
        if(a[row+n*k]==0.||!isfinite(a[row+n*k])) return singular_matrix;
        pivot[k]=row;
        if(row!=k) for(int j=0;j<n;++j) {
            const double x=a[row+n*j];a[row+n*j]=a[k+n*j];a[k+n*j]=x;
        }
        for(int i=k+1;i<n;++i) a[i+n*k]/=a[k+n*k];
        for(int j=k+1;j<n;++j)for(int i=k+1;i<n;++i) a[i+n*j]-=a[i+n*k]*a[k+n*j];
    }
    return ok;
}

template<int n>
__device__ inline void lu_solve(const double *a,const int *pivot,double *x)
{
    for(int k=0;k<n;++k) if(pivot[k]!=k) {
        const double saved=x[k];x[k]=x[pivot[k]];x[pivot[k]]=saved;
    }
    for(int i=1;i<n;++i) for(int j=0;j<i;++j)x[i]-=a[i+n*j]*x[j];
    for(int i=n-1;i>=0;--i) {
        for(int j=i+1;j<n;++j)x[i]-=a[i+n*j]*x[j];
        x[i]/=a[i+n*i];
    }
}

// The full block is only instantiated by the component comparison.
template<int n=num_active>
__device__ inline int ros2_advance(double rho,const double momentum[3],double total,const double z[num_species],
    double duration,double initial_step,double rtol,const double atol[num_species],int max_attempts,
    double &temperature,double result[num_species],double &next_step,Ros2Counts &counts,Ros2Workspace &workspace,
    double activity_threshold=0.)
{
    counts=Ros2Counts{};next_step=0.;
    if(!isfinite(duration)||!isfinite(initial_step)||!isfinite(rtol)||duration<=0.||initial_step<=0.||rtol<=0.)
        return invalid_step;
    double *current=workspace.current,t=0.;
    for(int s=0;s<num_species;++s) {
        if(!isfinite(atol[s])||atol[s]<=0.)return invalid_step;
        current[s]=z[s];
    }
    int status=temperature_from_state(rho,momentum,total,current,temperature,t);
    if(status!=ok)return status;
    if(activity_threshold>0.) {
        double index;
        status=activity_index(rho,t,current,duration,index);
        ++counts.source;
        if(status!=ok) return status;
        counts.activity_score=index;
        if(index<=activity_threshold) {
            for(int s=0;s<num_species;++s) result[s]=current[s];
            counts.skipped=true;counts.elapsed=duration;next_step=duration;temperature=t;
            return ok;
        }
    }
    double elapsed=0.,step=initial_step;
    bool previous_rejected=false;
    for(int attempt=0;attempt<max_attempts;++attempt) {
        const double remaining=duration-elapsed;
        step=fmin(step,remaining);
        if(step<=0.||elapsed+step==elapsed)return step_limit;
        double *lu=workspace.lu,*k1=workspace.k1,*k2=workspace.k2;
        double *work=workspace.work,*source=workspace.source;int *pivot=workspace.pivot;
        status=source_at_temperature<n>(t,current,source,lu);
        ++counts.source;++counts.jacobian;
        if(status!=ok)return status;
        const double scale=ros2_gamma*step;
        for(int i=0;i<n*n;++i)lu[i]*=-scale;
        for(int i=0;i<n;++i) {
            lu[i+n*i]+=1.;k1[i]=scale*source[n==num_species?i:data::active_species[i]];
        }
        status=lu_factor<n>(lu,pivot);
        double accepted_error=HUGE_VAL,t_trial=0.,correction=0.,mass_fraction_change=0.;
        bool projected=false;
        int phase=0;
        if(status==ok) {
            phase=1;
            lu_solve<n>(lu,pivot,k1);
            for(int s=0;s<num_species;++s)work[s]=current[s];
            for(int i=0;i<n;++i)work[n==num_species?i:data::active_species[i]]+=k1[i]/ros2_gamma;
            status=temperature_from_state(rho,momentum,total,work,t,t_trial);
        }
        if(status==ok) {
            status=source_at_temperature<0>(t_trial,work,source,workspace.lu);
            ++counts.source;
        }
        if(status==ok) {
            phase=2;
            for(int i=0;i<n;++i)k2[i]=scale*source[n==num_species?i:data::active_species[i]]-2.*k1[i];
            lu_solve<n>(lu,pivot,k2);
            for(int s=0;s<num_species;++s)work[s]=current[s];
            double squares=0.;bool negative=false;
            for(int i=0;i<n;++i) {
                const int s=n==num_species?i:data::active_species[i];
                work[s]+=(3.*k1[i]+k2[i])/(2.*ros2_gamma);
                const double error=(k1[i]+k2[i])/(2.*ros2_gamma*(atol[s]+rtol*fmax(current[s],work[s])));
                squares+=error*error;
                if(work[s]<0.) {
                    negative=true;
                    if(counts.first_negative_species<0) {
                        counts.first_negative_species=s;counts.first_negative_phase=phase;
                        counts.first_negative_value=work[s];counts.first_negative_step=step;
                    }
                }
            }
            accepted_error=sqrt(squares/num_active);
            if(!isfinite(accepted_error))accepted_error=HUGE_VAL;
            if(accepted_error<=1.&&negative) {
                projected=project_final_candidate(current,work,atol,rtol,rho,correction,mass_fraction_change);
                if(projected) accepted_error+=correction;
                else status=invalid_composition;
            }
            if(status==ok&&accepted_error<=1.)
                status=temperature_from_state(rho,momentum,total,work,t_trial,t_trial);
            if(status!=ok)accepted_error=HUGE_VAL;
        }
        if(accepted_error<=1.) {
            ++counts.accepted;
            if(projected) {
                ++counts.projected;
                counts.max_projection_error=fmax(counts.max_projection_error,correction);
                counts.max_projection_mass_fraction=fmax(counts.max_projection_mass_fraction,mass_fraction_change);
            }
            double growth=accepted_error==0.?5.:fmin(5.,fmax(.2,.9/sqrt(accepted_error)));
            if(previous_rejected) growth=fmin(growth,1.);
            next_step=step*growth;
            counts.elapsed=elapsed+step;
            if(step==remaining||counts.elapsed>=duration) {
                for(int s=0;s<num_species;++s)result[s]=work[s];
                temperature=t_trial;
                return ok;
            }
            elapsed=counts.elapsed;step=next_step;t=t_trial;previous_rejected=false;
            for(int s=0;s<num_species;++s)current[s]=work[s];
        } else {
            ++counts.rejected;previous_rejected=true;
            if(status!=ok) {
                ++counts.state_rejected;counts.last_state_rejection=status;
                if(phase&&status==invalid_composition&&counts.first_negative_species<0) {
                    for(int s=0;s<num_species;++s)if(work[s]<0.) {
                        counts.first_negative_species=s;counts.first_negative_phase=phase;
                        counts.first_negative_value=work[s];counts.first_negative_step=step;
                        break;
                    }
                }
            }
            step*=status==ok?fmax(.2,fmin(1.,.9/sqrt(accepted_error))):.5;
        }
    }
    double sum=0.;
    for(int s=0;s<num_species;++s)sum+=current[s];
    counts.terminal_closure=(sum-rho)/rho;
    return step_limit;
}

// Compatibility overload for standalone component probes. Production kernels
// pass their block-shared workspace explicitly through the overload above.
template<int n=num_active>
__device__ inline int ros2_advance(double rho,const double momentum[3],double total,const double z[num_species],
    double duration,double initial_step,double rtol,const double atol[num_species],int max_attempts,
    double &temperature,double result[num_species],double &next_step,Ros2Counts &counts)
{
    Ros2Workspace workspace;
    return ros2_advance<n>(rho,momentum,total,z,duration,initial_step,rtol,atol,max_attempts,
        temperature,result,next_step,counts,workspace);
}
}}
