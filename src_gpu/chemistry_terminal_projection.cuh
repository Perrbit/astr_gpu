#pragma once
#include "chemistry_compensation_math.cuh"
#include "chemistry_properties_math.cuh"

namespace astr { namespace air5 {
struct SpeciesProjection {
    double high[5],carry[5],scaled_rms;
    int faces;
};

// The two element masses span total species mass for neutral AIR5.
__device__ inline bool project_terminal_species(double rho,const double reference[5],const double reference_carry[5],
    const double raw[5],const double raw_carry[5],const double weight[5],SpeciesProjection &result)
{
    double element[2][5],inventory[2]{};
    unsigned negative=0;
    if(!finite(rho) || rho<=0.)return false;
    for(int s=0;s<5;++s) {
        if(!finite(reference[s]) || !finite(reference_carry[s]) || reference[s]<reference_carry[s] ||
           !finite(raw[s]) || !finite(raw_carry[s]) || !finite(weight[s]) || weight[s]<=0.)return false;
        if(raw[s]<raw_carry[s])negative|=1U<<s;
        for(int e=0;e<2;++e) {
            element[e][s]=data::atom_count[2*s+e]*data::molar_mass[2+e]/data::molar_mass[s];
            inventory[e]+=element[e][s]*(reference[s]-reference_carry[s]);
        }
    }
    double best=DBL_MAX;
    int faces=0;
    for(unsigned choice=0;choice<32;++choice) {
        const unsigned fixed=choice^negative;
        double cost=0.;
        for(int s=0;s<5;++s)if(fixed&(1U<<s)) {
            const double change=(raw_carry[s]-raw[s])/weight[s];
            cost+=change*change;
        }
        if(cost>=best)continue;
        ++faces;
        double basis[2][5],rhs[2];int rank=0;
        // Solve for the weighted increment on the free species.
        for(int e=0;e<2;++e) {
            double *row=basis[rank],b=0.,norm_before=0.;
            for(int s=0;s<5;++s) {
                const bool on_bound=fixed&(1U<<s);
                row[s]=on_bound?0.:element[e][s]*weight[s];
                const double delta=on_bound?reference[s]-reference_carry[s]:
                    (reference[s]-raw[s])-(reference_carry[s]-raw_carry[s]);
                b+=element[e][s]*delta;
                norm_before+=row[s]*row[s];
            }
            for(int h=0;h<rank;++h) {
                double dot=0.;for(int s=0;s<5;++s)dot+=row[s]*basis[h][s];
                for(int s=0;s<5;++s)row[s]-=dot*basis[h][s];
                b-=dot*rhs[h];
            }
            double norm2=0.;for(int s=0;s<5;++s)norm2+=row[s]*row[s];
            const double norm=sqrt(norm2);
            if(norm<=64.*DBL_EPSILON*sqrt(norm_before))continue;
            for(int s=0;s<5;++s)row[s]/=norm;
            rhs[rank++]=b/norm;
        }
        SpeciesProjection trial{};
        double residual[2]{},mass=0.;
        bool valid=true;cost=0.;
        for(int s=0;s<5;++s) {
            if(!(fixed&(1U<<s))) {
                double scaled=0.;for(int h=0;h<rank;++h)scaled+=basis[h][s]*rhs[h];
                trial.high[s]=raw[s];trial.carry[s]=raw_carry[s];
                compensated_add(trial.high[s],trial.carry[s],weight[s]*scaled);
                compensated_normalize(trial.high[s],trial.carry[s]);
            }
            const double high=trial.high[s],low=trial.carry[s];
            if(!finite(high) || !finite(low) || high<low){valid=false;break;}
            mass+=high-low;
            const double delta=(high-reference[s])-(low-reference_carry[s]);
            for(int e=0;e<2;++e)residual[e]+=element[e][s]*delta;
            const double change=((high-raw[s])-(low-raw_carry[s]))/weight[s];
            cost+=change*change;
        }
        if(!valid || !finite(cost) || cost>=best || fabs(mass-rho)>128.*DBL_EPSILON*rho ||
           fabs(residual[0])>1.e-14*inventory[0] || fabs(residual[1])>1.e-14*inventory[1])continue;
        best=cost;result=trial;
    }
    if(best==DBL_MAX)return false;
    // Vibrational energy is unchanged: the sixth scaled increment is zero.
    result.scaled_rms=sqrt(best/6.);
    result.faces=faces;
    return true;
}
}}
