#pragma once
#include "chemistry_properties_math.cuh"

namespace astr { namespace air5 { namespace boundary {
struct BackflowReference {
    double temperature=0.,tv=0.,y[5]{},tangent[2]{},normal_mach=0.;
};
__device__ inline int similarity_farfield(const double base[11],double origin,double x,double result[11])
{
    for(int c=0;c<11;++c)result[c]=0.;
    const double density=base[0];if(density<=0. || origin<=0. || x<0.)return invalid_density;
    const double scale=sqrt(origin/(origin+x)),momentum=base[2]*scale;
    for(int c=0;c<11;++c)result[c]=base[c];
    result[2]=momentum;result[4]=base[4]+(momentum*momentum-base[2]*base[2])/(2.*density);return ok;
}
__device__ inline int hbl_outflow(const double one[11],const double two[11],bool preserve,double result[11])
{
    double high[11],trial[11],rho,u[3],t,y[5],tv,p;
    for(int c=0;c<11;++c)result[c]=high[c]=(4.*one[c]-two[c])/3.;
    int status=conservative_to_primitive(result,preserve,rho,u,t,y,tv,p);if(status==ok)return ok;
    for(int c=0;c<11;++c)result[c]=one[c];
    status=conservative_to_primitive(result,preserve,rho,u,t,y,tv,p);
    if(status!=ok) {for(int c=0;c<11;++c)result[c]=0.;return status;}
    for(int c=0;c<11;++c)trial[c]=high[c];bool species_limited=false;
    constexpr double inward=1.-256.*0x1p-52;
    for(int c=6;c<=9;++c)if(high[c]<0.) {
        species_limited=true;
        double theta=one[c]<=0.?0.:(one[c]/(one[c]-high[c]))*inward;
        theta=fmax(0.,fmin(1.,theta));trial[c]=fma(theta,high[c]-one[c],one[c]);
    }
    if(species_limited) {
        // Original device path closes the dependent species by successive subtraction.
        trial[5]=high[0];for(int c=6;c<=9;++c)trial[5]-=trial[c];
        status=conservative_to_primitive(trial,preserve,rho,u,t,y,tv,p);
        if(status==ok) {for(int c=0;c<11;++c)result[c]=trial[c];return ok;}
    }
    double upper=1.;
    for(int c=5;c<=9;++c)if(high[c]<0.)upper=one[c]<=0.?0.:fmin(upper,one[c]/(one[c]-high[c]));
    upper=fmax(0.,fmin(1.,upper));if(upper<1.)upper*=inward;
    // Original NVHPC CPU/device code fuses these blends, including near cancellation.
    for(int c=0;c<11;++c)trial[c]=fma(upper,high[c]-one[c],one[c]);
    status=conservative_to_primitive(trial,preserve,rho,u,t,y,tv,p);
    if(status==ok) {for(int c=0;c<11;++c)result[c]=trial[c];return ok;}
    double lower=0.;
    for(int iteration=0;iteration<64;++iteration) {
        const double theta=.5*(lower+upper);
        for(int c=0;c<11;++c)trial[c]=fma(theta,high[c]-one[c],one[c]);
        status=conservative_to_primitive(trial,preserve,rho,u,t,y,tv,p);
        if(status==ok) {lower=theta;for(int c=0;c<11;++c)result[c]=trial[c];}
        else upper=theta;
    }
    return ok;
}
__device__ inline int pressure_outlet(const double inner[11],double target,bool preserve,double result[11])
{
    for(int c=0;c<11;++c)result[c]=0.;
    if(!finite(target)||target<=0.)return out_of_domain;
    double rho,u[3],temperature,y[5],tv,pressure;
    int status=conservative_to_primitive(inner,preserve,rho,u,temperature,y,tv,pressure);if(status)return status;
    if(u[0]<=0)return out_of_domain;
    double r=0,cv=0;
    for(int s=0;s<5;++s) {r+=y[s]*gas_constant(s);cv+=y[s]*cv_tr(s);}
    const double gamma=1.+r/cv,c=sqrt(gamma*pressure/rho);
    if(u[0]>=c || target==pressure) {for(int m=0;m<11;++m)result[m]=inner[m];return ok;}
    const double dp=target-pressure,new_rho=rho+dp/(c*c);
    if(new_rho<=0)return invalid_density;
    u[0]-=dp/(rho*c);
    if(u[0]<=0 || u[0]>=sqrt(gamma*target/new_rho))return out_of_domain;
    temperature=target/(new_rho*r);
    return primitive_to_conservative(new_rho,u,temperature,y,tv,result);
}
__device__ inline int isothermal_wall(const double one[11],const double two[11],double wall_t,bool preserve,double result[11],
    double wall_velocity=0.)
{
    for(int c=0;c<11;++c)result[c]=0.;
    double rho_one,rho_two,u_one[3],u_two[3],t_one,t_two,y_one[5],y_two[5],tv_one,tv_two,p_one,p_two;
    int status=conservative_to_primitive(one,preserve,rho_one,u_one,t_one,y_one,tv_one,p_one);if(status)return status;
    status=conservative_to_primitive(two,preserve,rho_two,u_two,t_two,y_two,tv_two,p_two);if(status)return status;
    const double extrapolated_p=(4.*p_one-p_two)/3.;
    const double wall_p=finite(extrapolated_p) && extrapolated_p>0.?extrapolated_p:p_one;
    double r=0.;for(int s=0;s<5;++s)r+=(y_one[s]*data::ru)/data::molar_mass[s];
    const double wall_rho=wall_p/(r*wall_t),velocity[3]={0.,wall_velocity,0.};
    return primitive_to_conservative(wall_rho,velocity,wall_t,y_one,wall_t,result);
}
__device__ inline double zero_gradient(double one,double two) {return (4.*one-two)/3.;}

__device__ inline int pressure_outlet_backflow(double rho,const double u[3],double p,double sound,double target,
    const BackflowReference &ref,double result[11])
{
    if(!finite(target) || target<=0.)return out_of_domain;
    double r=0.,cv=0.;
    for(int s=0;s<5;++s) {r+=ref.y[s]*gas_constant(s);cv+=ref.y[s]*cv_tr(s);}
    const double rt=r*ref.temperature,a=sqrt((1.+r/cv)*rt);
    if(u[0]<=-sound) {
        // All characteristics enter from the supplied external state.
        if(!(ref.normal_mach>1.))return out_of_domain;
        const double velocity[3]={-ref.normal_mach*a,ref.tangent[0],ref.tangent[1]};
        return primitive_to_conservative(target/rt,velocity,ref.temperature,ref.y,ref.tv,result);
    }
    const double impedance=rho*sound;
    if(!finite(a)||!(a>0.)||!finite(impedance)||!(impedance>0.))return out_of_domain;
    // Intersect the linear outgoing characteristic with the stagnation or sonic endpoint.
    const double predicted=u[0]+(p-target)/impedance;
    const double normal=fmax(-a,fmin(0.,predicted));
    const double face_pressure=normal==predicted?target:fma(impedance,u[0]-normal,p);
    const double velocity[3]={normal,ref.tangent[0],ref.tangent[1]};
    return primitive_to_conservative(face_pressure/rt,velocity,ref.temperature,ref.y,ref.tv,result);
}

__device__ inline int open_face(const double one[11],const double two[11],bool outlet,
    double target,bool preserve,double result[11],const BackflowReference *backflow=nullptr)
{
    double r1,r2,u1[3],u2[3],t,y1[5],y2[5],tv1,tv2,p1,p2;
    int status=conservative_to_primitive(one,preserve,r1,u1,t,y1,tv1,p1);if(status)return status;
    status=conservative_to_primitive(two,preserve,r2,u2,t,y2,tv2,p2);if(status)return status;
    double rho=zero_gradient(r1,r2),p=zero_gradient(p1,p2),tv=zero_gradient(tv1,tv2),u[3],y[5],r=0.,cv=0.;
    const bool extrapolate=finite(rho) && rho>0. && finite(p) && p>0. && finite(tv) && tv>0.;
    if(!extrapolate) {rho=r1;p=p1;tv=tv1;}
    for(int d=0;d<3;++d)u[d]=extrapolate?zero_gradient(u1[d],u2[d]):u1[d];
    double theta=1.;
    bool limit_composition=false;
    for(int s=0;s<5;++s) {
        y[s]=extrapolate?zero_gradient(y1[s],y2[s]):y1[s];
        if(y[s]<0.) {
            limit_composition=true;
            theta=fmin(theta,y1[s]/(y1[s]-y[s]));
        }
    }
    if(limit_composition) {
        // Round the bound inward for the same slope used in the fused update.
        theta=nextafter(theta,0.);
        for(int s=0;s<5;++s)y[s]=fma(theta,y[s]-y1[s],y1[s]);
    }
    for(int s=0;s<5;++s) {
        r+=y[s]*gas_constant(s);cv+=y[s]*cv_tr(s);
    }
    if(outlet) {
        const double gamma=1.+r/cv,c=sqrt(gamma*p/rho);
        if(u[0]<0.)return backflow?pressure_outlet_backflow(rho,u,p,c,target,*backflow,result):out_of_domain;
        if(u[0]<c) {
            const double dp=target-p;
            const double corrected_u=u[0]-dp/(rho*c),corrected_rho=rho+dp/(c*c);
            if(!(corrected_rho>0.) || corrected_u<=0. || corrected_u>=sqrt(gamma*target/corrected_rho)) {
                // Limit the incoming pressure correction, not the extrapolated flow.
                // Keep the admissible stored state to avoid rounding across sonic.
                status=primitive_to_conservative(rho,u,p/(rho*r),y,tv,result);
                if(status!=ok)return status;
                double lower=0.,upper=1.;
                for(int iteration=0;iteration<64;++iteration) {
                    const double fraction=.5*(lower+upper);
                    if(fraction==lower || fraction==upper)break;
                    const double delta=fraction*dp;
                    const double trial_rho=rho+delta/(c*c),trial_p=p+delta;
                    const double trial_u[3]={u[0]-delta/(rho*c),u[1],u[2]};
                    double trial[11],sound,recovered[3];
                    if(trial_rho>0. && trial_u[0]>0. && trial_u[0]<sqrt(gamma*trial_p/trial_rho) &&
                       primitive_to_conservative(trial_rho,trial_u,trial_p/(trial_rho*r),y,tv,trial)==ok &&
                       frozen_sound(trial,sound,recovered)==ok && recovered[0]>0. && recovered[0]<sound) {
                        lower=fraction;
                        for(int m=0;m<11;++m)result[m]=trial[m];
                    } else upper=fraction;
                }
                return ok;
            }
            u[0]=corrected_u;
            rho=corrected_rho;
            p=target;
        }
    }
    return primitive_to_conservative(rho,u,p/(rho*r),y,tv,result);
}
}}}
