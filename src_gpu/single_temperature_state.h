#pragma once
#ifdef __cplusplus
extern "C" {
#endif

int astr_single_temperature_create(int device,int im,int jm,int km,int halo,int debug_sync,void **handle);
/* Inclusive, zero-based spatial bounds. Face halo nodes are supported;
 * corner halos are not needed by the tensor-product transport stencils. */
int astr_single_temperature_refresh(void *handle,const int first[3],const int last[3]);
int astr_single_temperature_advance(void *handle,const int first[3],const int last[3],
    double duration,double initial_step,double rtol,const double *atol_mass_fraction,int max_attempts,double activity_threshold);
int astr_single_temperature_check(void *handle,int *state_status);
/* Local directional maxima; MPI_MAX each direction before summing for C_upper. */
int astr_single_temperature_cfl_rates(void *handle,const double inverse_spacing[3],double rates[3]);
/* Single-axis scratch for i=0..last-1. Reconstruction: 0 LLF, 1 central,
 * 7 physical-space LLF/MP7 (raw face, before the species/energy limiter). */
int astr_single_temperature_convective_faces(void *handle,int axis,int reconstruction);
int astr_single_temperature_exchange_faces(void *handle,int axis);
int astr_single_temperature_agree_status(void *handle,int local_status,int *global_status);
/* Periodic Cartesian SSP-RK3 transport with frozen chemistry (convection only). */
int astr_single_temperature_rk_convection(void *handle,const double inverse_spacing[3],double dt,int *state_status);
/* Frozen-chemistry SSP-RK3 convection and diffusion. Periodic Cartesian grid. */
int astr_single_temperature_rk_transport(void *handle,const double inverse_spacing[3],double dt,int *state_status);
int astr_single_temperature_strang_step(void *handle,const double inverse_spacing[3],double dt,
    double initial_chemistry_step,double rtol,const double *atol_mass_fraction,int max_attempts,int *state_status,
    double activity_threshold);
/* x-open, y/z-periodic. ends marks this rank's physical inlet/outlet.
 * targets: inlet T, inlet mass flux, outlet pressure, then inlet Y in mechanism order. */
int astr_single_temperature_refresh_open(void *handle,const int ends[2],const double *targets,int *state_status);
int astr_single_temperature_open_cfl_rates(void *handle,const double inverse_spacing[3],const int ends[2],double rates[3]);
int astr_single_temperature_rk_transport_open(void *handle,const double inverse_spacing[3],double dt,
    const int ends[2],const double *targets,int *state_status);
int astr_single_temperature_strang_open_step(void *handle,const double inverse_spacing[3],double dt,
    double initial_chemistry_step,double rtol,const double *atol_mass_fraction,int max_attempts,
    const int ends[2],const double *targets,int *state_status,double activity_threshold);

/* Stage internals: physical nodes only. Diffusive channels are -tau_i, the
 * mechanical/conductive energy flux, then species enthalpy and species mass. */
int astr_single_temperature_transport_properties(void *handle);
int astr_single_temperature_enable_soret(void *handle);
int astr_single_temperature_diffusive_nodes(void *handle,const double inverse_spacing[3],int axis);
int astr_single_temperature_open_ghosts(void *handle,const int ends[2],const double *targets);
/* SWBLI prescribed faces: inlet_q(j,c), top_q(i,c), with node index fastest.
 * ends are physical x-, x+, y-, y+ ownership on this rank. */
int astr_single_temperature_swbli_prepare(void *handle,const int ends[4],const double *inlet_q,const double *top_q);
int astr_single_temperature_swbli_boundaries(void *handle,const int ends[4],double wall_temperature);
int astr_single_temperature_swbli_refresh(void *handle,const int ends[4],double wall_temperature,int *state_status);
int astr_single_temperature_swbli_gradients(void *handle,const double inverse_spacing[3],const int ends[4]);
int astr_single_temperature_swbli_diffusive_nodes(void *handle,const double inverse_spacing[3],int axis,const int ends[4]);
int astr_single_temperature_swbli_step(void *handle,const double inverse_spacing[3],double dt,double rtol,
    const double *atol_mass_fraction,int max_attempts,double activity_threshold,const int ends[4],double wall_temperature,
    double shock_threshold,int *state_status);

#ifdef __cplusplus
}
#endif
