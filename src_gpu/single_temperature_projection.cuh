#pragma once
#include "single_temperature_thermochemistry.cuh"

namespace astr { namespace single_temperature {

// Minimize the ROS-2 weighted increment to the raw candidate subject to
// active element totals and nonnegative species. Only called for a negative final candidate.
static __device__ bool project_final_candidate(const double current[num_species],double candidate[num_species],
    const double atol[num_species],double rtol,double rho,double &correction,double &mass_fraction_change)
{
    static_assert(num_active<32,"bounded fixed-mechanism face search requires fewer than 32 active species");
    constexpr int count=data::num_invariants;
    double scale[num_active],raw[num_active],old[num_active],best[num_active];
    unsigned negative=0;
    for(int i=0;i<num_active;++i) {
        const int s=data::active_species[i];
        old[i]=current[s];raw[i]=candidate[s];
        if(!isfinite(raw[i]))return false;
        scale[i]=atol[s]+rtol*fmax(old[i],raw[i]);
        if(raw[i]<0.)negative|=1U<<i;
    }
    double best_score=HUGE_VAL;
    for(unsigned face=0;face<(1U<<num_active);++face) {
        const unsigned mask=face^negative;
        double score=0.;
        for(int i=0;i<num_active;++i)if(mask&(1U<<i)) {
            const double fixed=-raw[i]/scale[i];
            score+=fixed*fixed;
        }
        if(score>=best_score)continue;

        // Orthogonalize the equality rows over free species. Apply the same
        // row operations to bound columns for the optimality check.
        double basis[count][num_active],rhs[count];
        int rank=0;
        for(int e=0;e<count;++e) {
            const double *a=data::element_constraints+e*num_active;
            double *row=basis[rank],b=0.,scale2=0.;
            for(int i=0;i<num_active;++i) {
                const bool fixed=mask&(1U<<i);
                row[i]=a[i]*scale[i];b+=a[i]*(old[i]-(fixed?0.:raw[i]));
                if(!fixed)scale2+=row[i]*row[i];
            }
            for(int h=0;h<rank;++h) {
                double dot=0.;
                for(int i=0;i<num_active;++i)if(!(mask&(1U<<i)))dot+=row[i]*basis[h][i];
                for(int i=0;i<num_active;++i)row[i]-=dot*basis[h][i];
                b-=dot*rhs[h];
            }
            double norm2=0.;
            for(int i=0;i<num_active;++i)if(!(mask&(1U<<i)))norm2+=row[i]*row[i];
            const double pivot=sqrt(norm2);
            if(pivot<=64.*DBL_EPSILON*sqrt(scale2))continue;
            for(int i=0;i<num_active;++i)row[i]/=pivot;
            rhs[rank++]=b/pivot;
        }

        double trial[num_active],sum=0.;bool feasible=true,optimal=true;
        score=0.;
        for(int i=0;i<num_active;++i) {
            double d=0.;
            for(int h=0;h<rank;++h)d+=basis[h][i]*rhs[h];
            if(mask&(1U<<i)) {
                const double bound=-raw[i]/scale[i];
                if(bound-d < -64.*DBL_EPSILON*fmax(fabs(bound),fabs(d)))optimal=false;
                trial[i]=0.;
            } else trial[i]=raw[i]+scale[i]*d;
            if(!isfinite(trial[i])||trial[i]<0.) {feasible=false;break;}
            const double actual=(trial[i]-raw[i])/scale[i];
            score+=actual*actual;sum+=trial[i];
        }
        if(!feasible||!isfinite(score)||score>=best_score)continue;
        for(int s=0;s<num_species;++s) {
            bool is_active=false;
            for(int i=0;i<num_active;++i)is_active|=data::active_species[i]==s;
            if(!is_active)sum+=current[s];
        }
        if(fabs(sum-rho)>128.*DBL_EPSILON*rho)continue;
        for(int e=0;e<count;++e) {
            double residual=0.,expected=0.;
            for(int i=0;i<num_active;++i) {
                const double a=data::element_constraints[e*num_active+i];
                residual+=a*(trial[i]-old[i]);expected+=a*old[i];
            }
            if(fabs(residual)>128.*DBL_EPSILON*expected) {feasible=false;break;}
        }
        if(!feasible)continue;
        best_score=score;
        for(int i=0;i<num_active;++i)best[i]=trial[i];
        if(optimal&&rank==count)break;
    }
    if(!isfinite(best_score))return false;
    mass_fraction_change=0.;
    for(int i=0;i<num_active;++i) {
        mass_fraction_change=fmax(mass_fraction_change,fabs(best[i]-raw[i])/rho);
        candidate[data::active_species[i]]=best[i];
    }
    correction=sqrt(best_score/num_active);
    return true;
}
}}
