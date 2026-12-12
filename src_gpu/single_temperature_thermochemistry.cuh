#pragma once
#include "single_temperature_mechanism_data.h"
#include <cfloat>
#include <cmath>

namespace astr { namespace single_temperature {
using data::num_species;
using data::num_reactions;
using data::num_active;

enum Status { ok, nonfinite, invalid_density, invalid_composition, temperature_out_of_range, invalid_transport,
              invalid_step, singular_matrix, step_limit, invalid_boundary };

struct SpeciesThermo { double energy, cv, enthalpy, h_rt, g_rt; };
struct MixtureThermo { double energy, cv, gas_density; };
struct ActivityData {
    double production[num_species],loss[num_species],energy[num_species],cv;
};

#ifdef ASTR_SINGLE_TEMPERATURE_NASA9
__device__ inline const double *nasa9_coefficients(int s,double t)
{
    int row=data::nasa9_offsets[s+1]-1;
    for(;row>data::nasa9_offsets[s] && t<data::nasa9[10*row];--row) {}
    return data::nasa9+10*row+1;
}
#else
__device__ inline const double *nasa7_coefficients(int s,double t)
{
    const double *r=data::nasa7+15*s;
    return r+1+(t<=r[0]?7:0);
}
#endif

__device__ inline double fit_cp_over_r(const double *a,double t)
{
#ifdef ASTR_SINGLE_TEMPERATURE_NASA9
    const double inv=1./t;
    return (((a[6]*t+a[5])*t+a[4])*t+a[3])*t+a[2]+(a[0]*inv+a[1])*inv;
#else
    return (((a[4]*t+a[3])*t+a[2])*t+a[1])*t+a[0];
#endif
}

__device__ inline double species_cp_over_r(int s,double t)
{
#ifdef ASTR_SINGLE_TEMPERATURE_NASA9
    return fit_cp_over_r(nasa9_coefficients(s,t),t);
#else
    return fit_cp_over_r(nasa7_coefficients(s,t),t);
#endif
}

__device__ inline SpeciesThermo species_thermo(int s,double t)
{
#ifdef ASTR_SINGLE_TEMPERATURE_NASA9
    const double *a=nasa9_coefficients(s,t);
    const double inv=1./t,log_t=log(t);
    const double h_rt=(((a[6]*.2*t+a[5]*.25)*t+a[4]/3.)*t+a[3]*.5)*t+a[2]
        +(-a[0]*inv+a[1]*log_t+a[7])*inv;
    const double s_r=(((a[6]*.25*t+a[5]/3.)*t+a[4]*.5)*t+a[3])*t+a[2]*log_t+a[8]
        -(a[0]*.5*inv+a[1])*inv;
#else
    const double *a=nasa7_coefficients(s,t);
    const double h_rt=(((a[4]*.2*t+a[3]*.25)*t+a[2]/3.)*t+a[1]*.5)*t+a[0]+a[5]/t;
    const double s_r=(((a[4]*.25*t+a[3]/3.)*t+a[2]*.5)*t+a[1])*t+a[0]*log(t)+a[6];
#endif
    const double cp_rt=fit_cp_over_r(a,t);
    const double r_s=data::gas_constant/data::molecular_weights[s];
    return {(h_rt-1.)*r_s*t,(cp_rt-1.)*r_s,h_rt*r_s*t,h_rt,h_rt-s_r};
}

__device__ inline int validate_composition(double rho,const double z[num_species])
{
    if(!isfinite(rho)||rho<=0) return invalid_density;
    double sum=0.;
    for(int s=0;s<num_species;++s) {
        if(!isfinite(z[s])) return nonfinite;
        if(z[s]<0.) return invalid_composition;
        sum+=z[s];
    }
    return fabs(sum-rho)<=128.*DBL_EPSILON*rho?ok:invalid_composition;
}

__device__ inline MixtureThermo mixture_thermo(double t,const double z[num_species])
{
    MixtureThermo m{};
    for(int s=0;s<num_species;++s) {
        const SpeciesThermo prop=species_thermo(s,t);
        m.energy+=z[s]*prop.energy;
        m.cv+=z[s]*prop.cv;
        m.gas_density+=z[s]*(data::gas_constant/data::molecular_weights[s]);
    }
    return m;
}

__device__ inline int temperature_from_state(double rho,const double momentum[3],double total,
    const double z[num_species],double guess,double &t)
{
    const int status=validate_composition(rho,z);
    if(status!=ok) return status;
    const double kinetic=.5*(momentum[0]*momentum[0]+momentum[1]*momentum[1]+momentum[2]*momentum[2])/rho;
    const double target=total-kinetic;
    if(!isfinite(target)) return nonfinite;
    double low=data::temperature_bounds[0],high=data::temperature_bounds[1];
    const MixtureThermo lower=mixture_thermo(low,z),upper=mixture_thermo(high,z);
    const double scale=fmax(fabs(total)+kinetic,fmax(fabs(lower.energy),fabs(upper.energy)));
    const double tolerance=16.*DBL_EPSILON*scale;
    if(target<lower.energy-tolerance||target>upper.energy+tolerance) return temperature_out_of_range;
    t=guess>low&&guess<high?guess:(low+high)*.5;
    for(int iteration=0;iteration<64;++iteration) {
        const MixtureThermo m=mixture_thermo(t,z);
        const double residual=m.energy-target;
        if(!isfinite(residual)||!isfinite(m.cv)||m.cv<=0.) return nonfinite;
        if(fabs(residual)<=tolerance) return ok;
        if(residual<0.) low=t; else high=t;
        const double trial=t-residual/m.cv;
        t=trial>low&&trial<high?trial:(low+high)*.5;
    }
    return temperature_out_of_range;
}

__device__ inline double concentration_product(const double c[num_species],const int *powers,int derivative=-1)
{
    if(derivative>=0&&powers[derivative]==0) return 0.;
    double result=derivative<0?1.:powers[derivative];
    for(int s=0;s<num_species;++s)
        for(int k=0;k<powers[s]-(s==derivative);++k) result*=c[s];
    return result;
}

__device__ inline void arrhenius_coefficients(double a,double exponent,double reverse_correction,
    bool reversible,double &kf,double &kr)
{
    if(a==0.) { kf=kr=0.;return; }
    const double log_a=log(fabs(a));
    kf=copysign(exp(log_a+exponent),a);
    // Combine exponents before evaluating the reverse coefficient.
    kr=reversible?copysign(exp(log_a+(exponent+reverse_correction)),a):0.;
}

#ifdef ASTR_SINGLE_TEMPERATURE_TROE
// Evaluate k/[M] so that the existing progress-rate assembly supplies the
// collider once. The two slopes are d(log(k/[M]))/dT and d(log(k))/d(log([M])).
template<bool jacobian>
__device__ inline double troe_exponent(double t,double log_t,double collider,const double *low,
    const double *high,const double *coeff,double &temp_slope,double &collider_slope)
{
    constexpr double ln10=2.302585092994045684;
    const double inv_t=1./t,ta0=low[2]/data::gas_constant,tainf=high[2]/data::gas_constant;
    const double low_exp=low[1]*log_t-ta0*inv_t;
    const double f3=coeff[1]==0.?0.:(1.-coeff[0])*exp(-t/coeff[1]);
    const double f1=coeff[2]==0.?0.:coeff[0]*exp(-t/coeff[2]);
    const double f2=coeff[3]==0.?0.:exp(-coeff[3]*inv_t);
    const double center=f3+f1+f2,log_center=log(center),h=log_center/ln10;
    if(collider==0.) {
        // Pr -> 0: k tends to zero linearly in collider concentration.
        constexpr double shape=.14*.14/(1.+.14*.14);
        collider_slope=1.;temp_slope=0.;
        return low_exp+shape*log_center;
    }
    const double log_pr=log(collider)+log(low[0])-log(high[0])+low_exp-(high[1]*log_t-tainf*inv_t);
    const double small=exp(-fabs(log_pr)),log_denom=fmax(log_pr,0.)+log1p(small);
    const double x=log_pr/ln10-.4-.67*h,y=.75-1.27*h-.14*x;
    const double x2=x*x,y2=y*y,inv_shape=1./(x2+y2),shape=y2*inv_shape;
    if(jacobian) {
        const double gx=-2.*x*shape*inv_shape,gy=2.*y*x2*inv_shape*inv_shape;
        const double log_f_pr=h*(gx-.14*gy);
        const double slope_center=((coeff[1]==0.?0.:-f3/coeff[1])+
            (coeff[2]==0.?0.:-f1/coeff[2])+f2*coeff[3]*inv_t*inv_t)/center;
        const double weight=(log_pr>=0.?1.:small)/(1.+small);
        const double limited_slope=log_f_pr-weight;
        const double slope_low=(low[1]+ta0*inv_t)*inv_t,slope_high=(high[1]+tainf*inv_t)*inv_t;
        collider_slope=1.+limited_slope;
        temp_slope=slope_low+limited_slope*(slope_low-slope_high)+
            (shape+h*(-.67*gx+(-1.27+.14*.67)*gy))*slope_center;
    }
    return low_exp-log_denom+shape*log_center;
}
#endif

// Column-major active block; the inert densities, momentum and total energy are fixed.
template<int jacobian_size,bool measure_activity=false>
__device__ inline int source_at_temperature(double t,const double z[num_species],double source[num_species],
    double *jacobian,double *reverse_rates=nullptr,ActivityData *activity=nullptr,double *forward_rates=nullptr)
{
    static_assert(jacobian_size==0 || jacobian_size==num_active || jacobian_size==num_species,"invalid Jacobian size");
    if(!isfinite(t)||t<data::temperature_bounds[0]||t>data::temperature_bounds[1]) return temperature_out_of_range;
    double c[num_species],h_rt[num_species],g_rt[num_species],energy[num_species],cv=0.;
    for(int s=0;s<num_species;++s) {
        const SpeciesThermo thermo=species_thermo(s,t);
        c[s]=z[s]/data::molecular_weights[s];
        h_rt[s]=thermo.h_rt;g_rt[s]=thermo.g_rt;energy[s]=thermo.energy;
        cv+=z[s]*thermo.cv;source[s]=0.;
        if(measure_activity) {
            activity->production[s]=0.;activity->loss[s]=0.;activity->energy[s]=thermo.energy;
        }
    }
    if(measure_activity) activity->cv=cv;
    for(int i=0;i<jacobian_size*jacobian_size;++i) jacobian[i]=0.;
    const double log_t=log(t),log_reference_c=log(data::reference_pressure/(data::gas_constant*t));
    for(int r=0;r<num_reactions;++r) {
        const int *lhs=data::reactants+r*num_species,*rhs=data::products+r*num_species;
        const double *eff=data::third_body_efficiencies+r*num_species,*rate=data::arrhenius+3*r;
        const bool reversible=data::reversible[r],third_body=data::has_third_body[r];
        double collider=third_body?0.:1.,delta_g=0.,delta_h=0.;int delta_n=0;
        for(int s=0;s<num_species;++s) {
            if(third_body) collider+=eff[s]*c[s];
            if(reversible) {
                const int dn=rhs[s]-lhs[s];
                delta_n+=dn;delta_g+=dn*g_rt[s];delta_h+=dn*h_rt[s];
            }
        }
        const double activation_t=rate[2]/data::gas_constant;
        double kf,kr;
        const double reverse_correction=delta_g-delta_n*log_reference_c;
#ifdef ASTR_SINGLE_TEMPERATURE_TROE
        const int falloff=data::troe_index[r];
        double temp_slope=0.,collider_slope=1.;
        if(falloff>=0) {
            const double *low=data::troe_low_arrhenius+3*falloff;
            const double exponent=troe_exponent<jacobian_size!=0>(t,log_t,collider,low,rate,
                data::troe_coefficients+4*falloff,temp_slope,collider_slope);
            arrhenius_coefficients(low[0],exponent,reverse_correction,reversible,kf,kr);
        } else
#endif
        arrhenius_coefficients(rate[0],rate[1]*log_t-activation_t/t,reverse_correction,reversible,kf,kr);
        if(reverse_rates || forward_rates) {
            const double scale=
#ifdef ASTR_SINGLE_TEMPERATURE_TROE
                falloff>=0?collider:
#endif
                1.;
            if(reverse_rates) reverse_rates[r]=scale*kr;
            if(forward_rates) forward_rates[r]=scale*kf;
        }
        const double forward=kf*concentration_product(c,lhs);
        const double reverse=reversible?kr*concentration_product(c,rhs):0.;
        const double base=forward-reverse,progress=collider*base;
        if(measure_activity) for(int s=0;s<num_species;++s) {
            const double mass=data::molecular_weights[s]*collider;
            activity->production[s]+=mass*(rhs[s]*forward+lhs[s]*reverse);
            activity->loss[s]+=mass*(lhs[s]*forward+rhs[s]*reverse);
        }
        for(int s=0;s<num_species;++s) if(rhs[s]!=lhs[s])
            source[s]+=(rhs[s]-lhs[s])*data::molecular_weights[s]*progress;
        if(jacobian_size) {
            const double temp_diff=
#ifdef ASTR_SINGLE_TEMPERATURE_TROE
                falloff>=0?collider*(base*temp_slope+reverse*(delta_h-delta_n)/t):
#endif
                collider*(base*(rate[1]+activation_t/t)+reverse*(delta_h-delta_n))/t;
            for(int j=0;j<jacobian_size;++j) {
                const int s=jacobian_size==num_species?j:data::active_species[j];
                const double concentration_diff=collider*(kf*concentration_product(c,lhs,s)-
                    (reversible?kr*concentration_product(c,rhs,s):0.))+(third_body?eff[s]*base
#ifdef ASTR_SINGLE_TEMPERATURE_TROE
                    *collider_slope
#endif
                    :0.);
                const double derivative=concentration_diff/data::molecular_weights[s]-temp_diff*energy[s]/cv;
                for(int i=0;i<jacobian_size;++i) {
                    const int m=jacobian_size==num_species?i:data::active_species[i];
                    if(rhs[m]!=lhs[m]) jacobian[i+jacobian_size*j]+=(rhs[m]-lhs[m])*data::molecular_weights[m]*derivative;
                }
            }
        }
    }
    for(int s=0;s<num_species;++s) if(!isfinite(source[s])) return nonfinite;
    for(int i=0;i<jacobian_size*jacobian_size;++i) if(!isfinite(jacobian[i])) return nonfinite;
    return ok;
}

__device__ inline int activity_index(double rho,double t,const double z[num_species],double duration,double &index)
{
    ActivityData a;
    double source[num_species];
    const int status=source_at_temperature<0,true>(t,z,source,nullptr,nullptr,&a);
    if(status!=ok) return status;
    if(!isfinite(a.cv)||a.cv<=0.) return nonfinite;
    index=0.;
    double heat=0.;
    for(int s=0;s<num_species;++s) {
        const double generation=a.production[s],loss=a.loss[s];
        const double scale=1.e-12+1.e-6*fabs(z[s]/rho);
        const double component=((duration*fmax(generation,loss))/rho)/scale;
        if(!isfinite(generation)||!isfinite(loss)||!isfinite(component)) return nonfinite;
        index=fmax(index,component);
        heat+=fabs(a.energy[s])*(generation+loss);
    }
    const double temperature=((duration*heat)/a.cv)/(1.e-5+1.e-7*fabs(t));
    if(!isfinite(temperature)) return nonfinite;
    index=fmax(index,temperature);
    return ok;
}

__device__ inline double fit5(const double *a,double x)
{
    return (((a[4]*x+a[3])*x+a[2])*x+a[1])*x+a[0];
}

template<bool Soret=false>
__device__ inline int mixture_transport(double t,double p,const double z[num_species],
    double &viscosity,double &conductivity,double diffusion[num_species],double *thermal=nullptr)
{
    const double root_t=sqrt(t),log_t=log(t);
    double x[num_species],mu[num_species],binary[num_species][num_species],total=0.,concentration=0.;
    for(int i=0;i<num_species;++i) {
        total+=z[i];x[i]=z[i]/data::molecular_weights[i];concentration+=x[i];
    }
    double lambda_a=0.,lambda_h=0.;
    int pair=0;
    for(int i=0;i<num_species;++i) {
        x[i]/=concentration;
        const double v=fit5(data::viscosity+5*i,log_t);
        mu[i]=root_t*v*v;
        const double k=root_t*fit5(data::conductivity+5*i,log_t);
        lambda_a+=x[i]*k;lambda_h+=x[i]/k;
        for(int j=i;j<num_species;++j,++pair)
            binary[i][j]=binary[j][i]=t*root_t*fit5(data::binary_diffusion+5*pair,log_t)/p;
    }
    viscosity=0.;conductivity=.5*(lambda_a+1./lambda_h);
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
    double amplitude[num_species];
#endif
    for(int i=0;i<num_species;++i) {
        double denominator=0.,diff_denominator=0.,other_mass=0.,other_viscosity=0.;
        for(int j=0;j<num_species;++j) {
            const double ratio=data::molecular_weights[i]/data::molecular_weights[j];
            const double pi=1.+sqrt(mu[i]/mu[j])*sqrt(sqrt(1./ratio));
            const double weight=x[j]*pi*pi/sqrt(8.*(1.+ratio));
            denominator+=weight;
            if(i!=j) {diff_denominator+=x[j]/binary[i][j];other_mass+=z[j];if(Soret)other_viscosity+=weight;}
        }
        viscosity+=x[i]*mu[i]/denominator;
        // The dominant pure species has no diffusive flux; its coefficient is zero in Cantera's mixture model.
        diffusion[i]=other_mass==0.?0.:other_mass/(total*diff_denominator);
        if(!isfinite(diffusion[i])||diffusion[i]<0.) return invalid_transport;
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
        if(Soret) {
            amplitude[i]=(3.75*mu[i]/data::molecular_weights[i])*x[i]/(x[i]+1.065*other_viscosity);
            thermal[i]=0.;
        }
#endif
    }
#ifdef ASTR_SINGLE_TEMPERATURE_SORET
    if(Soret) {
        // Chapman--Cowling mixture-averaged thermal diffusion, in kg/(m s).
        int pair=0;
        for(int i=0;i<num_species;++i)for(int j=i+1;j<num_species;++j,++pair) {
            const double *fit=data::soret_pairs+data::soret_pair_width*pair;
            const double log_reduced=log_t+fit[0];
            double cstar=fit[data::soret_pair_width-1];
            for(int k=data::soret_pair_width-2;k>=1;--k)cstar=cstar*log_reduced+fit[k];
            const double exchange=(1.2*cstar-1.)*(z[i]*amplitude[j]-z[j]*amplitude[i])/
                (binary[i][j]*(data::molecular_weights[i]+data::molecular_weights[j]));
            thermal[i]+=exchange;thermal[j]-=exchange;
        }
        double sum=0.;
        for(int i=0;i<num_species;++i) {
            thermal[i]*=diffusion[i]*data::molecular_weights[i]/concentration;
            sum+=thermal[i];
        }
        for(int i=0;i<num_species;++i) {
            thermal[i]-=(z[i]/total)*sum;
            if(!isfinite(thermal[i]))return invalid_transport;
        }
    }
#else
    static_assert(!Soret,"the mechanism has no thermal diffusion data");
#endif
    return isfinite(viscosity)&&isfinite(conductivity)&&viscosity>0.&&conductivity>0.?ok:invalid_transport;
}
}}
