#pragma once
#include "single_temperature_thermochemistry.cuh"

namespace astr { namespace single_temperature {

struct OpenBoundaryTargets {
    double inlet_temperature, inlet_mass_flux, outlet_pressure;
    double inlet_species[num_species];
};

__device__ inline int open_boundary_trace(double temperature,double pressure,const double *y,
    double axial,double v,double w,bool axial_is_mass_flux,double *q)
{
    const int composition=validate_composition(1.,y);
    if(composition!=ok)return composition;
    if(!(pressure>0.)||!isfinite(pressure)||!(temperature>=data::temperature_bounds[0]&&
        temperature<=data::temperature_bounds[1]))return invalid_boundary;
    const MixtureThermo gas=mixture_thermo(temperature,y);
    const double rho=pressure/(gas.gas_density*temperature);
    if(!(rho>0.)||!isfinite(rho))return invalid_density;
    const double u=axial_is_mass_flux?axial/rho:axial;
    const double a2=(1.+gas.gas_density/gas.cv)*pressure/rho;
    if(!(u>0.&&u*u<a2)||!isfinite(a2)||!isfinite(v)||!isfinite(w))return invalid_boundary;
    q[0]=rho;
    q[1]=axial_is_mass_flux?axial:rho*u;
    q[2]=rho*v;q[3]=rho*w;
    q[4]=rho*(gas.energy+.5*(u*u+v*v+w*w));
    for(int s=0;s<num_species;++s)q[5+s]=rho*y[s];
    return isfinite(q[4])?ok:nonfinite;
}

__device__ inline int premixed_inlet_trace(const OpenBoundaryTargets &target,double interior_pressure,double *q)
{
    return open_boundary_trace(target.inlet_temperature,interior_pressure,target.inlet_species,
        target.inlet_mass_flux,0.,0.,true,q);
}

__device__ inline int pressure_outlet_trace(const OpenBoundaryTargets &target,double interior_temperature,
    const double *interior,double *q)
{
    const double rho=interior[0];
    const int composition=validate_composition(rho,interior+5);
    if(composition!=ok)return composition;
    double y[num_species];
    for(int s=0;s<num_species;++s)y[s]=interior[5+s]/rho;
    return open_boundary_trace(interior_temperature,target.outlet_pressure,y,
        interior[1]/rho,interior[2]/rho,interior[3]/rho,false,q);
}

}} // namespace astr::single_temperature
