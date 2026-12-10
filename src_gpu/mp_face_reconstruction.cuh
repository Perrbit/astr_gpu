#pragma once

namespace astr { namespace mp_face {
__device__ inline double minmod2(double a,double b)
{
    if(a>0 && b>0)return fmin(fabs(a),fabs(b));
    if(a<0 && b<0)return -fmin(fabs(a),fabs(b));
    return 0.;
}
__device__ inline double minmod4(double a,double b,double c,double d)
{
    const double m=fmin(fmin(fabs(a),fabs(b)),fmin(fabs(c),fabs(d)));
    if(a>0 && b>0 && c>0 && d>0)return m;
    if(a<0 && b<0 && c<0 && d<0)return -m;
    return 0.;
}
__device__ inline double polynomial(const double v[7],int order,bool fused=false)
{
    if(order==3)return (fused?fma(5.,v[1],-v[0])+2.*v[2]:-v[0]+5.*v[1]+2.*v[2])/6.;
    const int center=order==5?2:3;
    double linear;
    if(fused) {
        if(order==5)linear=fma(-3.,v[4],fma(27.,v[3],fma(47.,v[2],fma(-13.,v[1],2.*v[0]))))/60.;
        else {
            double f=fma(319.,v[3],fma(-101.,v[2],fma(25.,v[1],-3.*v[0])));
            linear=fma(4.,v[6],fma(-38.,v[5],fma(214.,v[4],f)))/420.;
        }
    } else linear=order==5?(2.*v[0]-13.*v[1]+47.*v[2]+27.*v[3]-3.*v[4])/60.:
        (-3.*v[0]+25.*v[1]-101.*v[2]+319.*v[3]+214.*v[4]-38.*v[5]+4.*v[6])/420.;
    const double mp=v[center]+minmod2(v[center+1]-v[center],4.*(v[center]-v[center-1]));
    if(linear>=fmin(v[center],mp) && linear<=fmax(v[center],mp))return linear;
    const double dm=v[center-2]-2.*v[center-1]+v[center],d0=v[center-1]-2.*v[center]+v[center+1];
    const double dp=v[center]-2.*v[center+1]+v[center+2];
    const double dhm=minmod4(4.*dm-d0,4.*d0-dm,dm,d0),dhp=minmod4(4.*d0-dp,4.*dp-d0,d0,dp);
    const double upper_limit=v[center]+4.*(v[center]-v[center-1]),average=.5*(v[center]+v[center+1]);
    const double median=average-.5*dhp,base=v[center]+.5*(v[center]-v[center-1]);
    const double curvature=fused?fma(4./3.,dhm,base):base+(4./3.)*dhm;
    const double lower=fmax(fmin(fmin(v[center],v[center+1]),median),fmin(fmin(v[center],upper_limit),curvature));
    const double upper=fmin(fmax(fmax(v[center],v[center+1]),median),fmax(fmax(v[center],upper_limit),curvature));
    return linear+minmod2(lower-linear,upper-linear);
}
}}
