#pragma once
#include "single_temperature_thermochemistry.cuh"

namespace astr { namespace single_temperature {

__device__ inline int rk_writeback_density(double rho,const double momentum[3],double energy,
    const double z[num_species],double guess,double &density,double &temperature)
{
    density=rho;
    const int provisional=temperature_from_state(rho,momentum,energy,z,guess,temperature);
    if(provisional!=ok)return provisional;

    // Round the redundant density from the already admitted species state.
    double sum=0.,error=0.;
    for(int s=0;s<num_species;++s) {
        const double term=z[s]-error;
        const double next=sum+term;
        error=(next-sum)-term;
        sum=next;
    }
    if(fabs(sum-rho)>128.*DBL_EPSILON*rho)return invalid_composition;
    if(sum==rho)return ok;
    const int adjusted=temperature_from_state(sum,momentum,energy,z,temperature,temperature);
    if(adjusted==ok)density=sum;
    return adjusted;
}

} }
