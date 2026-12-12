module single_temperature_device_state
  use, intrinsic :: iso_c_binding, only: c_int,c_ptr,c_double
  use single_temperature_mechanism_data, only: num_species
  implicit none
  private
  public :: single_temperature_create,single_temperature_refresh,single_temperature_advance,single_temperature_check
  public :: single_temperature_cfl_rates,single_temperature_strang_step
  public :: single_temperature_refresh_open,single_temperature_open_cfl_rates,single_temperature_strang_open_step
  public :: single_temperature_swbli_prepare,single_temperature_swbli_refresh,single_temperature_swbli_step
  public :: single_temperature_enable_soret

  interface
    integer(c_int) function single_temperature_enable_soret(handle) bind(C,name='astr_single_temperature_enable_soret')
      import c_int,c_ptr
      type(c_ptr),value :: handle
    end function
    integer(c_int) function single_temperature_create(device,im,jm,km,halo,debug_sync,handle) &
        bind(C,name='astr_single_temperature_create')
      import c_int,c_ptr
      integer(c_int),value :: device,im,jm,km,halo,debug_sync
      type(c_ptr),intent(out) :: handle
    end function
    integer(c_int) function single_temperature_refresh(handle,first,last) bind(C,name='astr_single_temperature_refresh')
      import c_int,c_ptr
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: first(3),last(3)
    end function
    integer(c_int) function single_temperature_advance(handle,first,last,duration,initial_step,rtol,atol,max_attempts, &
        activity_threshold) &
        bind(C,name='astr_single_temperature_advance')
      import c_int,c_ptr,c_double,num_species
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: first(3),last(3)
      real(c_double),value :: duration,initial_step,rtol,activity_threshold
      real(c_double),intent(in) :: atol(num_species)
      integer(c_int),value :: max_attempts
    end function
    integer(c_int) function single_temperature_check(handle,state_status) bind(C,name='astr_single_temperature_check')
      import c_int,c_ptr
      type(c_ptr),value :: handle
      integer(c_int),intent(out) :: state_status
    end function
    integer(c_int) function single_temperature_cfl_rates(handle,inverse_spacing,rates) &
        bind(C,name='astr_single_temperature_cfl_rates')
      import c_int,c_ptr,c_double
      type(c_ptr),value :: handle
      real(c_double),intent(in) :: inverse_spacing(3)
      real(c_double),intent(out) :: rates(3)
    end function
    integer(c_int) function single_temperature_strang_step(handle,inverse_spacing,dt,initial_step,rtol,atol,max_attempts, &
        state_status,activity_threshold) bind(C,name='astr_single_temperature_strang_step')
      import c_int,c_ptr,c_double,num_species
      type(c_ptr),value :: handle
      real(c_double),intent(in) :: inverse_spacing(3),atol(num_species)
      real(c_double),value :: dt,initial_step,rtol,activity_threshold
      integer(c_int),value :: max_attempts
      integer(c_int),intent(out) :: state_status
    end function
    integer(c_int) function single_temperature_refresh_open(handle,ends,targets,state_status) &
        bind(C,name='astr_single_temperature_refresh_open')
      import c_int,c_ptr,c_double,num_species
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: ends(2)
      real(c_double),intent(in) :: targets(3+num_species)
      integer(c_int),intent(out) :: state_status
    end function
    integer(c_int) function single_temperature_open_cfl_rates(handle,inverse_spacing,ends,rates) &
        bind(C,name='astr_single_temperature_open_cfl_rates')
      import c_int,c_ptr,c_double
      type(c_ptr),value :: handle
      real(c_double),intent(in) :: inverse_spacing(3)
      integer(c_int),intent(in) :: ends(2)
      real(c_double),intent(out) :: rates(3)
    end function
    integer(c_int) function single_temperature_strang_open_step(handle,inverse_spacing,dt,initial_step,rtol,atol, &
        max_attempts,ends,targets,state_status,activity_threshold) bind(C,name='astr_single_temperature_strang_open_step')
      import c_int,c_ptr,c_double,num_species
      type(c_ptr),value :: handle
      real(c_double),intent(in) :: inverse_spacing(3),atol(num_species),targets(3+num_species)
      real(c_double),value :: dt,initial_step,rtol,activity_threshold
      integer(c_int),value :: max_attempts
      integer(c_int),intent(in) :: ends(2)
      integer(c_int),intent(out) :: state_status
    end function
    integer(c_int) function single_temperature_swbli_prepare(handle,ends,inlet,top) &
        bind(C,name='astr_single_temperature_swbli_prepare')
      import c_int,c_ptr,c_double
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: ends(4)
      real(c_double),intent(in) :: inlet(*),top(*)
    end function
    integer(c_int) function single_temperature_swbli_refresh(handle,ends,wall_temperature,state_status) &
        bind(C,name='astr_single_temperature_swbli_refresh')
      import c_int,c_ptr,c_double
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: ends(4)
      real(c_double),value :: wall_temperature
      integer(c_int),intent(out) :: state_status
    end function
    integer(c_int) function single_temperature_swbli_step(handle,inverse_spacing,dt,rtol,atol,max_attempts, &
        activity_threshold,ends,wall_temperature,shock_threshold,state_status) bind(C,name='astr_single_temperature_swbli_step')
      import c_int,c_ptr,c_double,num_species
      type(c_ptr),value :: handle
      real(c_double),intent(in) :: inverse_spacing(3),atol(num_species)
      real(c_double),value :: dt,rtol,activity_threshold,wall_temperature,shock_threshold
      integer(c_int),value :: max_attempts
      integer(c_int),intent(in) :: ends(4)
      integer(c_int),intent(out) :: state_status
    end function
  end interface
end module single_temperature_device_state
