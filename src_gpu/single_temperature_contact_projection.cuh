#pragma once
#include "single_temperature_thermochemistry.cuh"

namespace astr { namespace single_temperature {

struct ContactBudget {
    double lo[num_species],hi[num_species],w[num_species];
    int order[num_species];

    __device__ ContactBudget(const double *left,const double *right)
    {
        double lightest=data::molecular_weights[0];
        for(int s=1;s<num_species;++s)lightest=fmin(lightest,data::molecular_weights[s]);
        for(int s=0;s<num_species;++s) {
            lo[s]=-right[s];hi[s]=left[s];
            w[s]=lightest/data::molecular_weights[s];
            int j=s;
            while(j>0&&w[order[j-1]]>w[s]) {order[j]=order[j-1];--j;}
            order[j]=s;
        }
    }

    __device__ double moment(const double *z) const
    {
        double value=0.;
        for(int s=0;s<num_species;++s)value+=w[s]*z[s];
        return value;
    }

    __device__ double extreme(double mass,bool maximum) const
    {
        double z[num_species],remaining=mass;
        for(int s=0;s<num_species;++s) {z[s]=lo[s];remaining-=lo[s];}
        for(int j=0;j<num_species;++j) {
            const int s=order[maximum?num_species-1-j:j];
            const double share=fmin(fmax(remaining,0.),hi[s]-lo[s]);
            z[s]+=share;remaining-=share;
        }
        return moment(z);
    }

    __device__ bool feasible(double weight,double mass,const double *raw) const
    {
        double target=0.;
        for(int s=0;s<num_species;++s)target+=w[s]*(weight*raw[s]);
        return extreme(weight*mass,false)<=target&&target<=extreme(weight*mass,true);
    }

    __device__ double clip(double value,int s) const {return fmin(hi[s],fmax(lo[s],value));}

    __device__ double mass_at(const double *shifted,double shift) const
    {
        double mass=0.;
        for(int s=0;s<num_species;++s)mass+=clip(shifted[s]-shift,s);
        return mass;
    }

    __device__ void project_mass(const double *raw,double mass,double beta,double *out) const
    {
        double shifted[num_species],knots[2*num_species];
        for(int s=0;s<num_species;++s) {
            shifted[s]=raw[s]-beta*w[s];
            knots[2*s]=shifted[s]-hi[s];knots[2*s+1]=shifted[s]-lo[s];
        }
        for(int i=1;i<2*num_species;++i) {
            const double knot=knots[i];int j=i;
            while(j>0&&knots[j-1]>knot) {knots[j]=knots[j-1];--j;}
            knots[j]=knot;
        }
        int left=0,right=2*num_species-1;
        double a=mass_at(shifted,knots[left]),b=mass_at(shifted,knots[right]);
        double shift=knots[left];
        if(mass<=b)shift=knots[right];
        else if(mass<a) {
            while(right-left>1) {
                const int i=(left+right)/2;
                const double value=mass_at(shifted,knots[i]);
                if(value>mass) {left=i;a=value;}
                else {right=i;b=value;}
            }
            shift=knots[left]+(a-mass)/(a-b)*(knots[right]-knots[left]);
        }
        for(int s=0;s<num_species;++s)out[s]=clip(shifted[s]-shift,s);
    }

    __device__ bool nearest(const double *raw,double mass,double scale,double *out) const
    {
        double bottom=raw[0]-hi[0],top=raw[0]-lo[0],gap=HUGE_VAL;
        for(int s=1;s<num_species;++s) {
            bottom=fmin(bottom,raw[s]-hi[s]);top=fmax(top,raw[s]-lo[s]);
            const double dw=w[order[s]]-w[order[s-1]];
            if(dw>0.)gap=fmin(gap,dw);
        }
        // Eliminating the mass multiplier gives a monotone second moment
        // with piecewise-linear slope -sum((w-weight_mean)^2) on free species.
        double beta=0.,lower=-(top-bottom)/gap,upper=-lower;
        const double target=moment(raw);
        for(int k=0;k<64;++k) {
            project_mass(raw,mass,beta,out);
            const double residual=moment(out)-target;
            if(fabs(residual)<=2.*DBL_EPSILON*scale)return true;
            if(residual>0.)lower=beta;
            else upper=beta;
            double mean=0.;int count=0;
            for(int s=0;s<num_species;++s)if(lo[s]<out[s]&&out[s]<hi[s]) {mean+=w[s];++count;}
            if(count)mean/=count;
            double slope=0.;
            for(int s=0;s<num_species;++s)if(lo[s]<out[s]&&out[s]<hi[s]) {
                const double d=w[s]-mean;slope+=d*d;
            }
            const double next=slope>0.?beta+residual/slope:beta;
            beta=lower<next&&next<upper?next:.5*(lower+upper);
        }
        return fabs(moment(out)-target)<=32.*DBL_EPSILON*scale;
    }
};

}} // namespace astr::single_temperature
