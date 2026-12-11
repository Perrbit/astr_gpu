module chemistry_flow_runtime
  use case_model_options, only: get_case_option,apply_ode_tolerances,apply_local_activity
  use iso_fortran_env, only: real64
  use chemistry_air5_data, only: air5_num_species
  use chemistry_model, only: chemistry_status_ok
  use chemistry_state_layout, only: air5_num_conservative
  use chemistry_flow_state, only: air5_primitive_to_conservative, &
    air5_conservative_to_primitive,configure_air5_species_cache
  use chemistry_source, only: air5_source_mode_coupled, &
    air5_source_mode_chemical,air5_source_mode_vt,air5_source_mode_frozen
  implicit none
  private

  integer, save :: active_source_mode=air5_source_mode_coupled
  logical, save :: source_mode_configured=.false.
  logical, save :: convection_species_budget=.false.
  logical, save :: convection_consistent_species=.false.
  logical, save :: convection_symmetric_species=.false.
  logical, save :: convection_limiter_configured=.false.
  logical, save :: diffusion_layered=.false.,diffusion_limiter_configured=.false.
  logical, save :: integration_control_configured=.false.
  logical, protected, save, public :: air5_conservative_filter=.false.
  integer, parameter, public :: air5_filter_identity(5)=[1,123,5,1,1]
  integer, protected, save, public :: air5_tolerance_choice=0
  logical, protected, save, public :: air5_history_enabled=.false.
  real(real64), protected, save, public :: air5_chemistry_rtol=1.0e-9_real64
  real(real64), protected, save, public :: air5_chemistry_atol_factor=1.0e-13_real64
  real(real64), protected, save, public :: air5_chemistry_ev_atol_factor=1.0e-13_real64
  real(real64), protected, save, public :: air5_profile_ode(3)=[1.0e-9_real64,1.0e-13_real64,1.0e-13_real64]
  real(real64), protected, save, public :: air5_activity_threshold=0.0_real64
  real(real64), protected, save, public :: air5_local_activity(2)=0.0_real64
  integer, parameter, public :: air5_local_activity_version=1
  integer, parameter, public :: air5_activity_algorithm_version=1
  logical, protected, save, public :: air5_terminal_projection=.false.,air5_terminal_policy_explicit=.false.
  real(real64), allocatable, save, public :: air5_step_history(:,:,:)

  public :: air5_field_primitive_to_conservative
  public :: air5_field_conservative_to_primitive
  public :: air5_reacting_flowtype
  public :: air5_postshock_flowtype
  public :: air5_normal_shock_flowtype
  public :: air5_open_x_flowtype
  public :: air5_hbl_flowtype
  public :: air5_shock_capturing_enabled
  public :: configure_air5_source_mode
  public :: air5_active_source_mode
  public :: air5_convection_species_budget
  public :: air5_consistent_species_convection
  public :: air5_symmetric_species_convection
  public :: air5_layered_diffusion
  public :: configure_air5_integration_control

contains

  subroutine configure_air5_integration_control(im,jm,km)
    use mpi
    use ieee_arithmetic, only: ieee_is_finite
#ifdef ASTR_GPU_CPP
    use commvar, only: use_gpu
#endif
    integer, intent(in) :: im,jm,km
    character(32) :: value
    integer :: status,ierr,local(5),lowest(5),highest(5),rank
    real(real64) :: root_threshold,ode(3)
    logical :: ode_ok

    if(integration_control_configured) return
    local=0
    call get_case_option('ros2_terminal_policy',value,status=status)
    air5_terminal_policy_explicit=status==0
    if(air5_terminal_policy_explicit) then
      select case(trim(value))
      case('reject-only')
        air5_terminal_projection=.false.
      case('project')
#ifdef ASTR_GPU_CPP
        air5_terminal_projection=use_gpu
        if(.not.use_gpu) local(3)=1
#else
        local(3)=1
#endif
      case default
        local(3)=1
      end select
    elseif(status/=1) then
      local(3)=1
#ifdef ASTR_GPU_CPP
    else
      air5_terminal_projection=use_gpu
#endif
    endif
    call get_case_option('filter_mode',value,status=status)
    if(status/=1) then
      if(status/=0) local(3)=1
      select case(trim(value))
      case('legacy'); local(4)=0
      case('conservative-flux'); local(4)=1
      case default; local(3)=1
      end select
    endif
    call get_case_option('chemistry_tolerance',value,status=status)
    if(status/=1) then
      if(status/=0) local(3)=1
      select case(trim(value))
      case('baseline'); local(1)=0
      case('loose'); local(1)=1
      case('tight'); local(1)=2
      case default; local(3)=1
      end select
    endif
    call get_case_option('step_history',value,status=status)
    if(status/=1) then
      if(status/=0) local(3)=1
      select case(trim(value))
      case('off'); local(2)=0
      case('previous'); local(2)=1
      case default; local(3)=1
      end select
    endif
    call get_case_option('low_activity_threshold',value,status=status)
    if(status/=1) then
      if(status/=0) local(3)=1
      if(trim(value)/='off') then
        read(value,*,iostat=status) air5_activity_threshold
        if(status/=0) local(3)=1
      endif
    endif
    if(.not.ieee_is_finite(air5_activity_threshold)) then
      local(3)=1
    else if(air5_activity_threshold<0.0_real64) then
      local(3)=1
    else
      local(5)=merge(1,0,air5_activity_threshold>0.0_real64)
    endif
#ifdef ASTR_AIR5_REFERENCE_LEVEL
    if(any(local(1:2)/=0).or.local(5)/=0) local(3)=1
#endif
    call MPI_Allreduce(local,lowest,5,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Allreduce(local,highest,5,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(highest(3)/=0.or.any(lowest/=highest)) then
      if(rank==0) write(*,'(A)') 'invalid or rank-inconsistent AIR5 integration control options'
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    if(local(5)/=0) then
      root_threshold=air5_activity_threshold
      call MPI_Bcast(root_threshold,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS.or.root_threshold/=air5_activity_threshold) then
        if(rank==0) write(*,'(A)') 'rank-inconsistent AIR5 activity threshold'
        call MPI_Abort(MPI_COMM_WORLD,1,status)
      endif
    endif
    air5_tolerance_choice=local(1)
    air5_conservative_filter=local(4)==1
    select case(air5_tolerance_choice)
    case(1)
      air5_chemistry_rtol=1.0e-8_real64
      air5_chemistry_atol_factor=1.0e-12_real64
    case(2)
      air5_chemistry_rtol=1.0e-10_real64
      air5_chemistry_atol_factor=1.0e-14_real64
    end select
#ifdef ASTR_AIR5_REFERENCE_LEVEL
    ! Distinct checkpoint control IDs keep test references out of production restarts.
    air5_tolerance_choice=ASTR_AIR5_REFERENCE_LEVEL
#if ASTR_AIR5_REFERENCE_LEVEL == 11
    air5_chemistry_rtol=1.0e-11_real64
    air5_chemistry_atol_factor=1.0e-15_real64
#elif ASTR_AIR5_REFERENCE_LEVEL == 12
    air5_chemistry_rtol=1.0e-12_real64
    air5_chemistry_atol_factor=1.0e-16_real64
#endif
    if(rank==0) write(*,'(A,2ES25.16)') 'AIR5_TEST_REFERENCE rtol/atol_factor=', &
      air5_chemistry_rtol,air5_chemistry_atol_factor
#endif
    air5_profile_ode=[air5_chemistry_rtol,air5_chemistry_atol_factor,air5_chemistry_atol_factor]
    ode=air5_profile_ode
    call apply_ode_tolerances(ode,ode_ok)
#ifdef ASTR_AIR5_REFERENCE_LEVEL
    ode_ok=ode_ok.and.all(ode==air5_profile_ode)
#endif
    if(.not.ode_ok) then
      if(rank==0) write(*,'(A)') 'invalid AIR5 ODE tolerance overrides'
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    air5_chemistry_rtol=ode(1)
    air5_chemistry_atol_factor=ode(2)
    air5_chemistry_ev_atol_factor=ode(3)
    air5_history_enabled=local(2)==1
    if(air5_history_enabled) then
      allocate(air5_step_history(0:im,0:jm,0:km))
      air5_step_history=0.0_real64
    endif
    integration_control_configured=.true.
    if(rank==0) write(*,'(A,I0,A,L1)') 'AIR5_INTEGRATION_CONTROL tolerance=', &
      air5_tolerance_choice,' history=',air5_history_enabled
    if(rank==0) write(*,'(A,3(1x,ES25.16E3))') 'AIR5_ODE rtol/atol_y/atol_ev_factor=',ode
#ifdef ASTR_GPU_CPP
    if(rank==0.and.use_gpu) write(*,'(2A)') 'AIR5_ROS2_TERMINAL_POLICY=', &
      trim(merge('project    ','reject-only',air5_terminal_projection))
#endif
    if(rank==0.and.air5_activity_threshold>0.0_real64) write(*,'(A,ES24.16,A,I0)') &
      'AIR5_LOW_ACTIVITY threshold=',air5_activity_threshold,' algorithm=',air5_activity_algorithm_version
  end subroutine configure_air5_integration_control

  pure logical function air5_reacting_flowtype(flowtype)
    character(len=*), intent(in) :: flowtype

    select case(trim(flowtype))
    case('air5reactor','air5postshock','air5normalshock','air5tgv','air5hbl','air5sbli')
      air5_reacting_flowtype=.true.
    case default
      air5_reacting_flowtype=.false.
    end select
  end function air5_reacting_flowtype

  pure logical function air5_postshock_flowtype(flowtype)
    character(len=*), intent(in) :: flowtype

    air5_postshock_flowtype=trim(flowtype)=='air5postshock'
  end function air5_postshock_flowtype

  pure logical function air5_normal_shock_flowtype(flowtype)
    character(len=*), intent(in) :: flowtype

    air5_normal_shock_flowtype=trim(flowtype)=='air5normalshock'
  end function air5_normal_shock_flowtype

  pure logical function air5_open_x_flowtype(flowtype)
    character(len=*), intent(in) :: flowtype

    air5_open_x_flowtype=air5_postshock_flowtype(flowtype) .or. &
      air5_normal_shock_flowtype(flowtype)
  end function air5_open_x_flowtype

  pure logical function air5_hbl_flowtype(flowtype)
    character(len=*), intent(in) :: flowtype

    air5_hbl_flowtype=trim(flowtype)=='air5hbl' .or. trim(flowtype)=='air5sbli'
  end function air5_hbl_flowtype

  logical function air5_shock_capturing_enabled()
    use commvar, only: lcomb,conschm,recon_schem,lchardecomp

    air5_shock_capturing_enabled=lcomb .and. trim(conschm)=='643e' .and. &
      recon_schem==3 .and. .not.lchardecomp
  end function air5_shock_capturing_enabled

  subroutine configure_air5_source_mode()
    use mpi
    use commvar, only: use_gpu
    character(len=16) :: value
    integer :: choice,lowest,highest,status,ierr,rank
    logical :: local_ok

    if(source_mode_configured) return
    value=''
    call get_case_option('source_mode',value,status=status)
    choice=-1
    if(status==1 .or. (status==0 .and. len_trim(value)==0)) then
      choice=air5_source_mode_coupled
      value='coupled'
    endif
    if(status==0) then
      select case(trim(adjustl(value)))
      case('coupled')
        choice=air5_source_mode_coupled
      case('chemical')
        choice=air5_source_mode_chemical
      case('vt')
        choice=air5_source_mode_vt
      case('frozen')
        choice=air5_source_mode_frozen
      end select
    endif
    call MPI_Allreduce(choice,lowest,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Allreduce(choice,highest,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    if(lowest<0 .or. lowest/=highest) then
      if(rank==0) write(*,'(A)') &
        'Invalid or inconsistent ASTR_AIR5_SOURCE_MODE: expected coupled, chemical, vt, or frozen'
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    call apply_local_activity(air5_local_activity,local_ok)
    if(air5_local_activity(2)>0.0_real64.and.air5_local_activity(1)==0.0_real64) local_ok=.false.
    if(air5_local_activity(1)>0.0_real64) then
#if !defined(ASTR_GPU_CPP) || defined(ASTR_AIR5_REFERENCE_LEVEL)
      local_ok=.false.
#endif
      local_ok=local_ok.and.use_gpu.and.choice==air5_source_mode_coupled.and.air5_activity_threshold==0.0_real64
    endif
    if(.not.local_ok) then
      if(rank==0) write(*,'(A)') 'AIR5 local activity requires C++ GPU coupled chemistry, valid thresholds, and AP6 off'
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    active_source_mode=choice
    source_mode_configured=.true.
    if(rank==0) write(*,'(A,A)') 'ASTR_AIR5_SOURCE_MODE=',trim(adjustl(value))
    if(rank==0.and.air5_local_activity(1)>0.0_real64) write(*,'(A,2(1x,ES25.16E3))') &
      'AIR5_LOCAL_ACTIVITY chemistry/VT=',air5_local_activity
    if(rank==0.and.choice==air5_source_mode_frozen) &
      write(*,'(A)') 'AIR5 frozen diagnostic: chemistry and V-T sources disabled'
    call configure_air5_convection_limiter()
  end subroutine configure_air5_source_mode

  subroutine configure_air5_convection_limiter()
    use mpi
    use commvar, only: use_gpu
    character(len=32) :: value
    integer :: choice,lowest,highest,status,ierr,rank

    if(convection_limiter_configured) return
    value=''
    call get_case_option('convection_limiter',value,status=status)
    choice=-1
    if(status==1 .or. (status==0 .and. len_trim(value)==0)) then
      value='full_state'
      choice=0
    elseif(status==0) then
      select case(trim(adjustl(value)))
      case('full_state'); choice=0
      case('species_budget'); choice=1
      case('consistent_species'); choice=2
      case('symmetric_species'); choice=3
      end select
    endif
    call MPI_Allreduce(choice,lowest,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Allreduce(choice,highest,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    if(lowest<0 .or. lowest/=highest) then
      if(rank==0) write(*,'(A)') &
        'Invalid ASTR_AIR5_CONVECTION_LIMITER: full_state/species_budget/consistent_species/symmetric_species required'
      call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    endif
    convection_species_budget=choice==1
    convection_consistent_species=choice==2
    convection_symmetric_species=choice==3
    call configure_air5_species_cache(convection_symmetric_species)
    convection_limiter_configured=.true.
    if(rank==0) write(*,'(A,A)') 'ASTR_AIR5_CONVECTION_LIMITER=',trim(adjustl(value))
  end subroutine configure_air5_convection_limiter

  logical function air5_convection_species_budget()
    if(.not.convection_limiter_configured) call configure_air5_convection_limiter()
    air5_convection_species_budget=convection_species_budget
  end function air5_convection_species_budget

  logical function air5_consistent_species_convection()
    if(.not.convection_limiter_configured) call configure_air5_convection_limiter()
    air5_consistent_species_convection=convection_consistent_species
  end function air5_consistent_species_convection

  logical function air5_symmetric_species_convection()
    if(.not.convection_limiter_configured) call configure_air5_convection_limiter()
    air5_symmetric_species_convection=convection_symmetric_species
  end function air5_symmetric_species_convection

  logical function air5_layered_diffusion()
    use mpi
    character(len=32) :: value
    integer :: choice,lowest,highest,status,ierr,rank

    if(.not.diffusion_limiter_configured) then
      value=''
      call get_case_option('diffusion_limiter',value,status=status)
      choice=-1
      if(status==1 .or. (status==0 .and. len_trim(value)==0)) then
        value='full_state'
        choice=0
      elseif(status==0) then
        select case(trim(adjustl(value)))
        case('full_state'); choice=0
        case('layered'); choice=1
        end select
      endif
      call MPI_Allreduce(choice,lowest,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
      call MPI_Allreduce(choice,highest,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
      call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
      if(lowest<0 .or. lowest/=highest) then
        if(rank==0) write(*,'(A)') &
          'Invalid or inconsistent ASTR_AIR5_DIFFUSION_LIMITER: expected full_state or layered'
        call MPI_Abort(MPI_COMM_WORLD,1,ierr)
      endif
      diffusion_layered=choice==1
      diffusion_limiter_configured=.true.
      if(rank==0) write(*,'(A,A)') 'ASTR_AIR5_DIFFUSION_LIMITER=',trim(adjustl(value))
    endif
    air5_layered_diffusion=diffusion_layered
  end function air5_layered_diffusion

  integer function air5_active_source_mode()
    if(.not.source_mode_configured) &
      error stop 'fixed air5 source mode is not configured'
    air5_active_source_mode=active_source_mode
  end function air5_active_source_mode

  subroutine air5_field_primitive_to_conservative(q,rho,velocity,temperature, &
      mass_fraction,tv,status,failed_index)
    real(real64), intent(inout) :: q(0:,0:,0:,:)
    real(real64), intent(in) :: rho(0:,0:,0:),velocity(0:,0:,0:,:), &
      temperature(0:,0:,0:),mass_fraction(0:,0:,0:,:),tv(0:,0:,0:)
    integer, intent(out) :: status,failed_index(3)
    real(real64) :: local_q(air5_num_conservative)
    integer :: i,j,k

    status=chemistry_status_ok
    failed_index=-1
    if(size(q,4)/=air5_num_conservative .or. &
       size(mass_fraction,4)/=air5_num_species) then
      status=-1
      return
    endif
    do k=0,ubound(q,3)
      do j=0,ubound(q,2)
        do i=0,ubound(q,1)
          call air5_primitive_to_conservative(rho(i,j,k),velocity(i,j,k,:), &
            temperature(i,j,k),mass_fraction(i,j,k,:),tv(i,j,k),local_q,status)
          if(status/=chemistry_status_ok) then
            failed_index=[i,j,k]
            return
          endif
          q(i,j,k,:)=local_q
        enddo
      enddo
    enddo
  end subroutine air5_field_primitive_to_conservative

  subroutine air5_field_conservative_to_primitive(q,rho,velocity,pressure, &
      temperature,mass_fraction,tv,status,failed_index)
    real(real64), intent(in) :: q(0:,0:,0:,:)
    real(real64), intent(inout) :: rho(0:,0:,0:),velocity(0:,0:,0:,:), &
      pressure(0:,0:,0:),temperature(0:,0:,0:), &
      mass_fraction(0:,0:,0:,:),tv(0:,0:,0:)
    integer, intent(out) :: status,failed_index(3)
    integer :: i,j,k

    status=chemistry_status_ok
    failed_index=-1
    if(size(q,4)/=air5_num_conservative .or. &
       size(mass_fraction,4)/=air5_num_species) then
      status=-1
      return
    endif
    do k=0,ubound(q,3)
      do j=0,ubound(q,2)
        do i=0,ubound(q,1)
          call air5_conservative_to_primitive(q(i,j,k,:),rho(i,j,k), &
            velocity(i,j,k,:),temperature(i,j,k),mass_fraction(i,j,k,:), &
            tv(i,j,k),pressure(i,j,k),status)
          if(status/=chemistry_status_ok) then
            failed_index=[i,j,k]
            return
          endif
        enddo
      enddo
    enddo
  end subroutine air5_field_conservative_to_primitive

end module chemistry_flow_runtime
