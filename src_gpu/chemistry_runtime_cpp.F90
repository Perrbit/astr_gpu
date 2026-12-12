module chemistry_runtime_cpp
  use iso_c_binding, only: c_ptr,c_int,c_double,c_size_t,c_int8_t
  use iso_fortran_env, only: int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi
  use astr_precision, only: real_bytes
  use commvar, only: im,jm,km,hm,is,ie,js,je,ks,ke,numq,num_species,num_modequ, &
    flowtype,lfilter,diffterm,nondimen,ndims,conschm,difschm,rkscheme,turbmode,lchardecomp,recon_schem, &
    lihomo,ljhomo,lkhomo,limmbou,lrestart,shkcrt,lcracon,deltat,nstep,rkstep,feqchkpt,spg_def
  use commarray, only: q,dxi,jacob,x
  use parallel, only: isize,jsize,ksize,mpileft,mpiright,mpidown,mpiup,mpiback,mpifront,mpirank,lio, &
    irk,krk,mpi_jmin
  use chemistry_flow_state, only: air5_conservative_to_primitive
  use chemistry_flow_runtime
  use chemistry_flow_solver, only: air5_filter_configuration
  use chemistry_compensation, only: air5_compensated,air5_carry
  use wall_blowing_random, only: legacy_random_state_size,get_legacy_random_state,put_legacy_random_state
  use chemistry_postshock_boundary, only: get_air5_postshock_boundary
  use chemistry_hbl_boundary, only: get_air5_hbl_boundary,get_air5_incident_top,air5_dynamic_top, &
    get_air5_top_rate,get_air5_top_reference_sound
  use case_model_options, only: get_case_option
  use boundary_high_order, only: high_order_wall_enabled,high_order_wall_axis,high_order_adiabatic_wall_enabled
  use device_state
  use halo_transport, only: device_transport_prepare,device_exchange_axis
  use sponge_operator_cpp, only: sponge_prepare_cpp,sponge_apply_cpp
  use sponge_layer, only: lspg_im,lspg_jm,spg_i0,spg_j0,spg_k0,spg_km, &
    spg_im_beg,spg_im_end,spg_jm_beg,spg_jm_end,sponge_damp_coef_im,sponge_damp_coef_jm
  use shock_sensor_cpp, only: shock_prepare_cpp
  use chemistry_device_properties
  use chemistry_device_coupling
  use chemistry_device_boundary
  use chemistry_device_transport
  use chemistry_device_step
  use chemistry_mean_statistics_cpp, only: accumulate_air5_mean_statistics_cpp,set_air5_mean_sampling_cpp
  use chemistry_conservation_cpp, only: sample_air5_conservation_cpp
  use bc, only: configure_wall_blowing,wall_blowing_amplitude,wall_blowing_velocity,wall_blowing_xa,wall_blowing_xc,bctype,pout
  implicit none
  private
  public :: initialize_air5_cpp,advance_air5_cpp,check_air5_cpp_state,transfer_air5_aux_cpp
  public :: sample_air5_mean_cpp
  public :: air5_wall_sample_state
  type(air5_rk_options),save :: options
  integer(c_int),save :: first(3,2),last(3,2),regions,physical_low(3),physical_high(3)
  integer(c_int),save :: recovered_core(3,2)
  logical,save :: reacts,open_x,hbl,normal,reports_only,packed,activity,reuse_primitives
  logical,save :: wall_blowing=.false.,hbl_open_faces=.false.
  logical,save :: sponge_layers(2)=.false.
  integer,allocatable,save :: wall_rng_before_sample(:)
  real(c_double),save :: outlet_pressure,wall_temperature
  real(c_double),save :: wall_heat_floor=0.0_c_double
  integer(c_int),save :: wall_heat_first(3),wall_heat_last(3)
  real(c_double),save,protected,public :: air5_outlet_backflow_mach=0.0_c_double
#ifdef ASTR_BUILD_TESTING
  integer,save :: probe_unit=0,probe_steps(2)=0,probe_points(3,2)=0
  interface
    integer(c_int) function probe_convection(handle,ntypes,point,capturing,rhs) &
        bind(C,name='astr_device_air5_convection_sample')
      import c_int,c_ptr,c_double
      type(c_ptr),value :: handle
      integer(c_int),intent(in) :: ntypes(3),point(3)
      integer(c_int),value :: capturing
      real(c_double),intent(out) :: rhs(11,3)
    end function
    integer(c_int) function probe_memcpy_2d(host,host_pitch,device,device_pitch,width,height,direction) &
        bind(C,name='cudaMemcpy2D')
      import c_int,c_ptr,c_size_t
      type(c_ptr),value :: host,device
      integer(c_size_t),value :: host_pitch,device_pitch,width,height
      integer(c_int),value :: direction
    end function
  end interface
#endif
contains
  subroutine initialize_air5_cpp(handle,transport_mode)
    type(c_ptr),intent(in) :: handle
    integer(c_int),intent(in) :: transport_mode
    type(air5_device_options) :: chemistry
    integer(c_int) :: lower(3),upper(3),periodic(3),scalar,flux_mode
    integer :: status
    integer :: filter_global(3),filter_offset(3)
    character(14),parameter :: flux_modes(0:2)=[character(14)::'separate','packed','packed-overlap']
    character(32) :: value
    real(c_double) :: left_q(11),right_q(11),farfield_q(11),incident_q(11,2),origin,incident_x
    real(c_double) :: filter_tr(5),filter_v(5)
    real(c_double) :: rho_ref,u_ref(3),t_ref,y_ref(5),tv_ref,p_ref
    real(c_double),allocatable :: inlet(:,:)
    logical :: incident

    call require(real_bytes==8.and.numq==11.and.num_species==5.and.num_modequ==1.and..not.nondimen, &
      'fixed AIR5 requires dimensional FP64 eleven-variable state')
    call require(ndims==3.and.trim(turbmode)=='none'.and.rkscheme=='rk3'.and..not.limmbou.and..not.lcracon, &
      'fixed AIR5 requires 3D laminar RK3 without immersed boundaries or crashfix')
    call require(conschm=='643e'.and.difschm=='643e'.and..not.lchardecomp.and. &
      any(recon_schem==[0,3,5]).and.hm>=3.and.min(im,jm,km)>=6,'fixed AIR5 explicit stencil configuration')
    call require(all(jacob(0:im,0:jm,0:km)>0.0_c_double),'fixed AIR5 requires positive grid Jacobian')
    call require(.not.lrestart,'AIR5 C++ exact and non-exact restart are not yet connected')
    open_x=air5_open_x_flowtype(flowtype);hbl=air5_hbl_flowtype(flowtype)
    normal=air5_normal_shock_flowtype(flowtype);reacts=air5_reacting_flowtype(flowtype)
    periodic=merge(1,0,[lihomo,ljhomo,lkhomo])
    call require(all(periodic==[merge(0,1,open_x.or.hbl),merge(0,1,hbl),1]),'fixed AIR5 boundary topology')
    reuse_primitives=env_choice('ASTR_AIR5_PRIMITIVE_REUSE',[character(9)::'off','chemistry'])==1

    lower=[mpileft,mpidown,mpiback];upper=[mpiright,mpiup,mpifront]
    physical_low=merge(1,0,lower==MPI_PROC_NULL.and.periodic==0)
    physical_high=merge(1,0,upper==MPI_PROC_NULL.and.periodic==0)
    call get_case_option('wall_blowing_mode',value,status=status)
    wall_blowing=.false.
    if(status==0.and.trim(value)=='legacy_random')then
      call require(trim(flowtype)=='air5hbl'.and.bctype(3)==41,'AIR5 legacy_random requires an air5hbl lower bc41')
      call configure_wall_blowing(air5_wall=.true.)
      wall_blowing=wall_blowing_amplitude>1.0e-10_c_double
    endif
    if(wall_blowing.and.physical_low(2)==1) allocate(wall_rng_before_sample(legacy_random_state_size()))
    options%upper=[im,jm,km];options%ntypes=3
    where(physical_low==1) options%ntypes=1
    where(physical_high==1) options%ntypes=2
    where(physical_low==1.and.physical_high==1) options%ntypes=4
    first(:,1)=[is,js,ks];last(:,1)=[ie,je,ke]
    options%characteristic_top=hbl.and.air5_dynamic_top()
    hbl_open_faces=flowtype=='air5hbl'.and.all(bctype==[11,21,41,50,1,1])
    if(hbl_open_faces)call require(.not.options%characteristic_top,'AIR5 bc50 cannot use the characteristic top')
    sponge_layers=.false.
    if(hbl_open_faces.and.spg_def=='layer')then
      call require(all([spg_i0,spg_j0,spg_k0,spg_km]==0),'AIR5 bc21/bc50 only supports x+ and y+ sponge layers')
      sponge_layers=[lspg_im,lspg_jm]
    endif
    regions=1
    if(options%characteristic_top)then
      options%top_rate=get_air5_top_rate()
      options%top_reference_sound=get_air5_top_reference_sound()
      if(physical_high(2)==1)then
        regions=2
        first(:,2)=[physical_low(1),jm,0_c_int];last(:,2)=[im,jm,km]
      endif
    endif
    recovered_core(:,1)=max(first(:,1),1_c_int)
    recovered_core(:,2)=min(last(:,1),options%upper-1_c_int)
    if(reuse_primitives.and.reacts)call require(all(recovered_core(:,2)>=recovered_core(:,1)), &
      'AIR5 chemistry reuse requires a nonempty recovered interior')
    options%halo=hm;options%comm=MPI_COMM_WORLD
    options%symmetric_convection=air5_symmetric_species_convection()
    options%preserve=merge(1_c_int,0_c_int,options%symmetric_convection)
    options%convection_mode=air5_conv_full_state
    if(air5_convection_species_budget())options%convection_mode=air5_conv_species_budget
    if(air5_consistent_species_convection())options%convection_mode=air5_conv_consistent_species
    options%capturing=air5_shock_capturing_enabled();options%shock_threshold=shkcrt
    options%filtering=lfilter;options%conservative_filter=air5_conservative_filter
    options%viscous=diffterm;options%layered=air5_layered_diffusion()
    options%zero_lower_y=hbl.and.physical_low(2)==1
    options%compensated=air5_compensated
    options%wall_axis=-1;options%wall_family=0
    if(high_order_wall_enabled)then
      options%wall_axis=high_order_wall_axis-1
      options%wall_family=merge(1,0,high_order_adiabatic_wall_enabled)
    endif
    options%floor=0.0_c_double
    value=''
    call get_case_option('source_evaluation',value,status=status)
    call require(status==1.or.(status==0.and.any(value==[character(32)::'joint','source-only'])), &
      'AIR5 source_evaluation must be joint or source-only')
    chemistry%source_only=merge(1,0,value=='source-only')
    chemistry%source_mode=air5_active_source_mode()
    chemistry%compensated=merge(1,0,options%compensated)
    chemistry%history_enabled=merge(1,0,air5_history_enabled)
    chemistry%preserve_all=options%preserve
    chemistry%rtol=air5_chemistry_rtol;chemistry%atol_factor=air5_chemistry_atol_factor
    chemistry%ev_atol_factor=air5_chemistry_ev_atol_factor
    chemistry%activity_threshold=air5_activity_threshold
    chemistry%local_activity=air5_local_activity
    chemistry%terminal_projection=merge(1_c_int,0_c_int,air5_terminal_projection)
    call require(chemistry%activity_threshold==0.0_c_double.or.air5_local_activity(1)==0.0_c_double, &
      'AIR5 local activity cannot be combined with AP6')
    chemistry%block_size=merge(128,32,env_choice('ASTR_AIR5_CHEMISTRY_BLOCK_SIZE',[character(3)::'128','32'])==0)
    chemistry%specialized_dispatch=env_choice('ASTR_AIR5_CHEMISTRY_DISPATCH', &
      [character(11)::'general','specialized'],merge(1,0, &
      chemistry%terminal_projection /= 0 .and. ASTR_GPU_CPP_NAME == 'gpufusion'))
    reports_only=env_choice('ASTR_AIR5_CHEMISTRY_DIAGNOSTICS',[character(12)::'every-step','report-steps'])==1
    options%phase_timing=env_choice('ASTR_AIR5_PHASE_TIMING',['0','1'])==1
    packed=env_choice('ASTR_AIR5_CHEMISTRY_REDUCTIONS',[character(8)::'baseline','packed'])==1
    activity=chemistry%activity_threshold>0.0_c_double.or.air5_local_activity(1)>0.0_c_double
    call check(air5_device_prepare(handle),'resident AIR5 fields')
    call check(air5_geometry_prepare(handle),'AIR5 geometry')
    call prepare_air5_wall_heat(handle)
    call check(air5_chemistry_prepare(handle,chemistry),'AIR5 chemistry workspace')
    if(any(sponge_layers))call prepare_air5_sponge(handle)
    call check(air5_rk_prepare(handle),'AIR5 RK workspace')
    call check(device_transport_prepare(handle,options%comm,lower,upper,[isize,jsize,ksize], &
      11_c_int,transport_mode,0_c_int,periodic),'AIR5 halo transport')
    if(options%symmetric_convection.or.options%characteristic_top)then
      call check(air5_faces_prepare(handle),'AIR5 convection faces')
      call check(air5_symmetric_prepare(handle,options%floor,merge(1_c_int,0_c_int,options%characteristic_top)), &
        'AIR5 symmetric convection workspace')
    endif
    if(.not.options%symmetric_convection)then
      call check(air5_convection_budget_prepare(handle,merge(1,0,options%convection_mode==air5_conv_consistent_species)), &
        'AIR5 convection workspaces')
    endif
    if(options%viscous)then
      flux_mode=env_choice('ASTR_AIR5_FLUX_HALO',flux_modes)
      call check(air5_transport_prepare(handle,merge(1,0,options%layered)),'AIR5 viscous fields')
      call check(air5_diffusion_prepare(handle),'AIR5 diffusion workspaces')
      call check(air5_flux_transport_prepare(handle,flux_mode),'AIR5 flux transport')
      if(lio) write(*,'(a,a)') 'ASTR_CPP_AIR5_FLUX_HALO=',trim(flux_modes(flux_mode))
    elseif(options%capturing)then
      call check(air5_velocity_gradients_prepare(handle),'AIR5 inviscid gradients')
    endif
    if(options%capturing)call check(shock_prepare_cpp(handle),'AIR5 sensor fields')
    if(options%filtering)then
      scalar=1-env_choice('ASTR_GPU_FILTER_WORKSPACE',[character(6)::'scalar','full'])
      if(options%conservative_filter)then
        call air5_filter_configuration(filter_global,filter_offset,filter_tr,filter_v)
        call check(air5_filter_prepare(handle,filter_tr,filter_v,int(filter_global,c_int), &
          int(filter_offset,c_int),periodic,scalar),'AIR5 conservative filter workspace')
      else
        call check(air5_legacy_linear_prepare(handle,scalar),'AIR5 explicit filter workspace')
      endif
    endif
    if(open_x)then
      call get_air5_postshock_boundary(left_q,right_q,outlet_pressure)
      call check(air5_fixed_boundary_prepare(handle,left_q,right_q),'AIR5 x boundary targets')
    endif
    if(hbl)then
      call get_air5_hbl_boundary(inlet,farfield_q,wall_temperature,origin)
      if(physical_low(1)==1)call check(air5_profile_boundary_prepare(handle,inlet,size(inlet,kind=c_size_t)), &
        'AIR5 inlet profile')
      if(hbl_open_faces)then
        call air5_conservative_to_primitive(farfield_q,rho_ref,u_ref,t_ref,y_ref,tv_ref,p_ref,status)
        call check(status,'AIR5 outlet reference state')
        outlet_pressure=p_ref*pout
        call require(ieee_is_finite(outlet_pressure).and.outlet_pressure>0.0_c_double, &
          'AIR5 bc21 outlet pressure must be finite and positive')
        call get_case_option('outlet_backflow_mach',value,status=status)
        air5_outlet_backflow_mach=0.0_c_double
        if(status==0) then
          read(value,*,iostat=status) air5_outlet_backflow_mach
          call require(status==0.and.air5_outlet_backflow_mach>1.0_c_double, &
            'AIR5 bc21 outlet_backflow_mach must be greater than one')
        endif
        if(physical_high(1)==1) &
          call check(air5_hbl_backflow_prepare(handle,[t_ref,tv_ref,y_ref,u_ref(2:3),air5_outlet_backflow_mach]), &
            'AIR5 bc21 backflow reference')
        if(lio)write(*,'(a,es23.15)') 'ASTR_CPP_AIR5_OPEN_FACES x+=bc21 y+=bc50 outlet_pressure_Pa=',outlet_pressure
      else if(physical_high(2)==1)then
        call get_air5_incident_top(incident,incident_x,incident_q)
        call check(air5_top_boundary_prepare(handle,farfield_q,incident_q,origin,incident_x, &
          merge(1,0,incident),x(0:im,jm,0:km,1),int(im+1,c_size_t)*int(km+1,c_size_t)),'AIR5 top targets')
      endif
      if(regions==2)call check(air5_characteristic_top_prepare(handle,x(0:im,jm,0:km,2)-x(0:im,jm-1,0:km,2), &
        int(im+1,c_size_t)*int(km+1,c_size_t)),'AIR5 characteristic top geometry')
    endif
    call check(device_state_upload(handle,device_q,q,8_c_size_t*size(q,kind=c_size_t)),'AIR5 initial q upload')
    call check(device_state_upload(handle,device_metric,dxi,8_c_size_t*size(dxi,kind=c_size_t)),'AIR5 metric upload')
    call check(device_state_upload(handle,device_jacobian,jacob,8_c_size_t*size(jacob,kind=c_size_t)),'AIR5 Jacobian upload')
    call transfer_air5_aux_cpp(handle,.false.)
    if(wall_blowing) call check(refresh_air5_wall_velocity(handle),'AIR5 initial random wall velocity')
    call check(air5_prepare_spatial_state(handle,options%upper,options%halo,options%preserve, &
      options%compensated,options%comm,state_boundary),'AIR5 initial spatial state')
    if(lio)write(*,'(a,l1,a,l1,a,l1)')'ASTR_GPU_CPP AIR5 resident RK3; Strang=',reacts, &
      ' compensation=',air5_compensated,' primitive_reuse=',reuse_primitives
    if(lio)write(*,'(a,i0,a,i0)') 'ASTR_CPP_AIR5_CHEMISTRY block=',chemistry%block_size, &
      ' specialized=',chemistry%specialized_dispatch
    if(lio.and.wall_blowing) write(*,'(a)') 'ASTR_CPP_AIR5_WALL_BLOWING legacy_random; sampled once per flow RK writeback'
#ifdef ASTR_BUILD_TESTING
    if(hbl_open_faces.and.wall_blowing)call initialize_c17_probe()
#endif
  end subroutine

  subroutine transfer_air5_aux_cpp(handle,writing)
    type(c_ptr),intent(in) :: handle
    logical,intent(in) :: writing
    integer(c_size_t) :: bytes
    if(air5_compensated)then
      bytes=8_c_size_t*size(air5_carry,kind=c_size_t)
      if(writing)then
        call check(device_state_download(handle,device_air5_carry,air5_carry,bytes),'AIR5 low part download')
      else
        call check(device_state_upload(handle,device_air5_carry,air5_carry,bytes),'AIR5 low part upload')
      endif
    endif
    if(air5_history_enabled)then
      bytes=8_c_size_t*size(air5_step_history,kind=c_size_t)
      if(writing)then
        call check(device_state_download(handle,device_air5_history,air5_step_history,bytes),'AIR5 chemistry history download')
      else
        call check(device_state_upload(handle,device_air5_history,air5_step_history,bytes),'AIR5 chemistry history upload')
      endif
    endif
  end subroutine

  subroutine sample_air5_mean_cpp()
    call set_air5_mean_sampling_cpp(.true.)
    call accumulate_air5_mean_statistics_cpp(reshape([physical_low,physical_high],[3,2]))
  end subroutine

  subroutine advance_air5_cpp(handle)
    type(c_ptr),intent(in) :: handle
    type(air5_rk_diagnostics) :: diagnostics
    real(c_double) :: started
    options%dt=deltat
    options%collect=report_step()
    ! Match the complete-step preparation preceding the old chemistry call.
    call check(air5_prepare_spatial_state(handle,options%upper,options%halo,options%preserve, &
      options%compensated,options%comm,state_boundary),'AIR5 complete-step input state')
    if(reacts)then
      call snapshot(handle,'pre_chemistry',1)
      call chemistry_half(handle,1)
      call snapshot(handle,'post_chemistry',1)
    endif
    call sample_air5_conservation_cpp(handle,int(nstep,int64),0)
    do rkstep=1,3
      if(options%phase_timing) started=MPI_Wtime()
      call check(air5_rk_transport_stage(handle,rkstep,.true.,options,first(:,:regions),last(:,:regions),diagnostics, &
        state_boundary,no_boundary_rhs &
#ifdef ASTR_BUILD_TESTING
        ,observe_raw_convection,observe_conservative_filter,sample_c17_probe &
#endif
        ,refresh_wall_velocity=refresh_air5_wall_velocity,post_update_sponge=apply_air5_post_update &
        ),'AIR5 transport stage')
      if(options%phase_timing) then
        call log_phase('transport',rkstep,MPI_Wtime()-started)
        if(options%viscous) call log_phase('viscous_halo',rkstep,diagnostics%viscous_halo_seconds)
      endif
      call snapshot(handle,'post_update',rkstep)
    enddo
    call sample_air5_conservation_cpp(handle,int(nstep,int64)+1,1)
    if(reacts)then
      call snapshot(handle,'post_transport',1)
      call chemistry_half(handle,2)
      call snapshot(handle,'post_chemistry',2)
    endif
  end subroutine

  subroutine chemistry_half(handle,half)
    type(c_ptr),intent(in) :: handle
    integer,intent(in) :: half
    type(air5_device_report) :: local
    type(air5_chemistry_global_report) :: global
    integer :: status
    real(c_double) :: started,applied
    logical :: collect
    collect=.not.reports_only.or.report_step().or.options%phase_timing
#ifdef ASTR_BUILD_TESTING
    call snapshot_blowing_chemistry(handle,'chemistry_input',half)
    if(half==1)call sample_c17_probe(handle,'chem1_input')
    if(half==2)call sample_c17_probe(handle,'chem2_input')
#endif
    if(options%phase_timing) started=MPI_Wtime()
    status=air5_chemistry_apply_regions(handle,regions,first(:,:regions),last(:,:regions),0.5_c_double*options%dt, &
      collect,packed,activity,options%comm,local,global)
    if(status/=0.and.local%failure(1)/=0)then
      write(*,'(a,8(i0,1x))') 'AIR5_CHEMISTRY_FAILURE rank/step/half/i/j/k/status/phase=', &
        mpirank,nstep,half,local%failure(2:6)
      write(*,'(a,11(es25.17,1x))') 'AIR5_CHEMISTRY_FAILURE q=',local%failure_q
      write(*,'(a,6(es25.17,1x))') 'AIR5_CHEMISTRY_FAILURE carry=',local%failure_carry
    endif
    call check(status,'AIR5 chemistry half-step')
    if(options%phase_timing) applied=MPI_Wtime()
#ifdef ASTR_BUILD_TESTING
    call snapshot_blowing_chemistry(handle,'chemistry_commit',half)
    if(half==1)call sample_c17_probe(handle,'chem1_commit')
    if(half==2)call sample_c17_probe(handle,'chem2_commit')
#endif
    if(reuse_primitives)then
      call refresh_after_chemistry(handle,half,recovered_core)
    else
      call refresh_after_chemistry(handle,half)
    endif
    if(collect.and.local%projection_faces>0) write(*,'(a,5(1x,i0),1x,es24.16)') &
      'AIR5_TERMINAL_PROJECTION rank/step/half/accepted/faces/max_scaled=',mpirank,nstep,half, &
      local%projected,local%projection_faces,transfer(local%max_projection_bits,0.0_c_double)
    if(options%phase_timing) then
      call log_phase('chemistry_and_reduction',half,applied-started)
      call log_phase('chemistry_refresh',half,MPI_Wtime()-applied)
      write(*,'(a,9(1x,i0))') 'ASTR_AIR5_RANK_CHEMISTRY',mpirank,nstep,half, &
        local%total,local%skipped,local%max_counts
#ifdef ASTR_AIR5_WORKLOAD_PROBE
      write(*,'(a,7(1x,i0))') 'ASTR_AIR5_WORKLOAD',mpirank,nstep,half,local%sum_counts
#endif
    endif
    if(lio.and.report_step())then
      write(*,'(a,i0,a,5(es12.4,1x),a,4(i0,1x))') 'AIR5_CHEMISTRY half=',half, &
        ' min_rhos/min_T/max_T/min_Tv/max_Tv=',global%minimums(1:2),global%maximums(1), &
        global%minimums(3),global%maximums(2),' max_acc/rej/rhs/jac=',global%max_counts
      if(air5_activity_threshold>0.0_c_double)write(*,'(a,i0,a,i0,a,i0)') &
        'AIR5_ACTIVITY half=',half,' skipped_calls=',global%skipped, &
        ' total_calls=',global%total
      if(air5_local_activity(1)>0.0_c_double)write(*,'(a,i0,a,3(1x,i0))') &
        'AIR5_LOCAL_ACTIVITY half=',half,' full/VT/skip=',global%total-global%vibration_only-global%skipped, &
        global%vibration_only,global%skipped
    endif
  end subroutine

#ifdef ASTR_BUILD_TESTING
  subroutine initialize_c17_probe()
    use parallel, only: ig0,jg0,kg0
    character(1024) :: path
    character(64) :: filename
    integer :: unit,rc,n
    integer :: location(3)

    call get_environment_variable('ASTR_TEST_C17_PROBE',path,status=rc)
    if(rc==1)return
    call require(rc==0,'C17 probe path')
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*)probe_steps
    read(unit,*)probe_points
    close(unit)
    do n=1,size(probe_points,2)
      location=probe_points(:,n)-[ig0,jg0,kg0]
      if(any(location<0).or.any(location>[im,jm,km]))cycle
      write(filename,'(a,i0,a)') 'c17_probe_rank',mpirank,'.log'
      open(newunit=probe_unit,file=filename,status='new',action='write')
      write(probe_unit,'(a)') '# attempted_step stage phase time dt global_ijk xyz jacobian q_or_rhs(11) carry(11)'
      exit
    enddo
  end subroutine

  subroutine sample_c17_probe(handle,phase)
    use commvar, only: time
    use parallel, only: ig0,jg0,kg0
    type(c_ptr),intent(in) :: handle
    character(*),intent(in) :: phase
    type(device_view) :: state,carry
    integer(c_int) :: field
    integer :: n,i,j,k,j0,l,layers(4),stage,axis
    real(c_double) :: values(11),low(11),directional(11,3)
    character(5),parameter :: direction_names(3)=['rhs_x','rhs_y','rhs_z']

    if(probe_unit==0.or.nstep+1<probe_steps(1).or.nstep+1>probe_steps(2))return
    stage=merge(rkstep,0,phase(1:3)/='che')
    field=merge(device_rhs,device_q,phase=='rhs_conv'.or.phase=='rhs_full')
    call check(device_state_view(handle,field,state),'C17 probe state')
    if(field==device_q.and.options%compensated) &
      call check(device_state_view(handle,device_air5_carry,carry),'C17 probe carry')
    call check(device_state_synchronize(handle),'C17 probe synchronization')
    do n=1,size(probe_points,2)
      i=probe_points(1,n)-ig0
      j0=probe_points(2,n)-jg0
      k=probe_points(3,n)-kg0
      if(i<0.or.i>im.or.j0<0.or.j0>jm.or.k<0.or.k>km)cycle
      layers=[0,j0-1,j0,j0+1]
      do l=1,size(layers)
        j=layers(l)
        if(field==device_rhs.and.l==1)cycle  ! No transport RHS at the prescribed wall.
        if(j<0.or.j>jm)cycle
        call c17_probe_point(state,[i,j,k],values)
        low=0.
        if(field==device_q.and.options%compensated)call c17_probe_point(carry,[i,j,k],low)
        write(probe_unit,'(2(i0,1x),a,1x,2(es26.17e3,1x),3(i0,1x),26(es26.17e3,1x))') &
          nstep+1,stage,phase,time,deltat,i+ig0,j+jg0,k+kg0,x(i,j,k,1:3),jacob(i,j,k),values,low
        if(phase=='rhs_conv'.and.j==j0.and..not.options%symmetric_convection.and. &
           options%convection_mode==air5_conv_full_state)then
          call check(probe_convection(handle,options%ntypes,[i,j,k],merge(1_c_int,0_c_int,options%capturing), &
            directional),'C17 probe convection axes')
          do axis=1,3
            write(probe_unit,'(2(i0,1x),a,1x,2(es26.17e3,1x),3(i0,1x),26(es26.17e3,1x))') &
              nstep+1,stage,direction_names(axis),time,deltat,i+ig0,j+jg0,k+kg0, &
              x(i,j,k,1:3),jacob(i,j,k),directional(:,axis),low
          enddo
        endif
      enddo
    enddo
    flush(probe_unit)
  end subroutine

  subroutine c17_probe_point(view,point,values)
    use iso_c_binding, only: c_intptr_t,c_null_ptr,c_loc
    type(device_view),intent(in) :: view
    integer,intent(in) :: point(3)
    real(c_double),intent(out),target :: values(11)
    type(c_ptr) :: address
    integer(c_intptr_t) :: offset
    integer(c_size_t),parameter :: word=8_c_size_t
    integer(c_int),parameter :: device_to_host=2_c_int

    offset=sum(int(point-view%lower(1:3),c_intptr_t)*int(view%stride(1:3),c_intptr_t))
    address=transfer(transfer(view%data,0_c_intptr_t)+int(word,c_intptr_t)*offset,c_null_ptr)
    call check(probe_memcpy_2d(c_loc(values),word,address,word*view%stride(4), &
      word,size(values,kind=c_size_t),device_to_host),'C17 probe download')
  end subroutine

  subroutine snapshot_blowing_chemistry(handle,label,half)
    use validation_io, only: rhs_validation_requested,write_air5_filter_validation_snapshot, &
      write_physical_scalar_validation_snapshot
    type(c_ptr),intent(in) :: handle
    character(*),intent(in) :: label
    integer,intent(in) :: half
    real(c_double),allocatable :: high(:,:,:,:),carry(:,:,:,:),history(:,:,:)
    if(.not.(hbl_open_faces.and.wall_blowing.and.options%compensated.and.air5_history_enabled))return
    if(.not.rhs_validation_requested())return
    allocate(high(-hm:im+hm,-hm:jm+hm,-hm:km+hm,11),carry(0:im,0:jm,0:km,11),history(0:im,0:jm,0:km))
    call check(device_state_download(handle,device_q,high,8_c_size_t*size(high,kind=c_size_t)),'AIR5 frozen chemistry q')
    call check(device_state_download(handle,device_air5_carry,carry,8_c_size_t*size(carry,kind=c_size_t)), &
      'AIR5 frozen chemistry carry')
    call check(device_state_download(handle,device_air5_history,history,8_c_size_t*size(history,kind=c_size_t)), &
      'AIR5 frozen chemistry history')
    call write_air5_filter_validation_snapshot(label,half,high(0:im,0:jm,0:km,:),carry)
    call write_physical_scalar_validation_snapshot(label//'_history',history,half)
    if(label=='chemistry_input') write(*,'(a,9(1x,i0),1x,es25.17)') &
      'ASTR_AIR5_FROZEN_HALF rank/step/half/first/last/duration=',mpirank,nstep,half,first(:,1),last(:,1),options%dt/2
  end subroutine
#endif

  subroutine log_phase(label,stage,seconds)
    character(*),intent(in) :: label
    integer,intent(in) :: stage
    real(c_double),intent(in) :: seconds
    write(*,'(a,3(1x,i0),1x,a,1x,es24.16e3)') &
      'ASTR_AIR5_PHASE_TIMING',mpirank,nstep,stage,label,seconds
  end subroutine

  subroutine refresh_after_chemistry(handle,half,recovered)
    type(c_ptr),intent(in) :: handle
    integer,intent(in) :: half
    integer(c_int),optional,intent(in) :: recovered(3,2)
    if(half==1.or.options%compensated)then
      call check(air5_prepare_spatial_state(handle,options%upper,options%halo,options%preserve, &
        options%compensated,options%comm,state_boundary,recovered),'AIR5 post-chemistry spatial state')
    else
      if(hbl)call check(state_boundary(handle),'AIR5 post-chemistry HBL boundary')
      call check(air5_refresh_physical_primitives(handle,options%upper,options%preserve,options%comm,recovered), &
        'AIR5 post-chemistry physical primitives')
    endif
    if(present(recovered).and.report_step())write(*,'(a,i0,a,i0,a,i0,a,i0,a,i0)') &
      'ASTR_AIR5_PRIMITIVE_SHELL rank=',mpirank,' step=',nstep,' half=',half, &
      ' recovered_nodes=',product(int(recovered(:,2)-recovered(:,1)+1,int64)), &
      ' physical_nodes=',product(int(options%upper+1,int64))
  end subroutine

  integer(c_int) function state_boundary(handle) result(status)
    type(c_ptr),intent(in) :: handle
    integer(c_int) :: failed_stage
    status=0
    if(open_x)status=air5_postshock_boundary_apply(handle,physical_low(1),physical_high(1),normal, &
      outlet_pressure,options%preserve,options%comm)
    if(hbl)then
      if(hbl_open_faces)then
        status=air5_hbl_boundary_apply(handle,physical_low,physical_high,wall_temperature,options%characteristic_top, &
          options%preserve,options%compensated,options%comm,failed_stage,outlet_pressure)
      else
        status=air5_hbl_boundary_apply(handle,physical_low,physical_high,wall_temperature,options%characteristic_top, &
          options%preserve,options%compensated,options%comm,failed_stage)
      endif
      if(status/=0.and.hbl_open_faces.and.lio)write(*,'(a,i0,a,i0)') &
        'AIR5 bc21/bc50 boundary stage=',failed_stage,' status=',status
    endif
  end function

  integer(c_int) function refresh_air5_wall_velocity(handle) result(status)
    type(c_ptr),intent(in) :: handle
    real(c_double),allocatable :: velocity(:,:)
    status=0
    if(.not.wall_blowing.or.physical_low(2)==0) return
    call get_legacy_random_state(wall_rng_before_sample)
    velocity=wall_blowing_velocity()
    call reconcile_wall_velocity(velocity)
    call check(air5_wall_velocity_upload(handle,velocity,size(velocity,kind=c_size_t)),'AIR5 random wall velocity upload')
  end function

  subroutine air5_wall_sample_state(handle,state,writing)
    type(c_ptr),intent(in) :: handle
    integer,intent(inout) :: state(:)
    logical,intent(in) :: writing
    integer :: expected(size(state)),actual(size(state))
    logical :: ok

    if(writing) then
      state=0
      if(allocated(wall_rng_before_sample)) state=wall_rng_before_sample
    elseif(allocated(wall_rng_before_sample)) then
      ! The control record has already restored the post-sample RNG.
      call get_legacy_random_state(expected)
      call put_legacy_random_state(state,ok)
      call require(ok,'AIR5 checkpoint wall sample RNG')
      call check(refresh_air5_wall_velocity(handle),'AIR5 checkpoint wall sample replay')
      call get_legacy_random_state(actual)
      call require(all(actual==expected),'AIR5 checkpoint wall sample replay changed the RNG sequence')
    endif
  end subroutine

  subroutine prepare_air5_sponge(handle)
    type(c_ptr),intent(in) :: handle
    integer(c_int) :: begin(2),ending(2)
    integer :: layer,lo(3,2),hi(3,2),counts(2)
    real(c_double),allocatable :: xcoef(:),ycoef(:)
    begin=-1;ending=-1;counts=0
    if(sponge_layers(1))then
      begin(1)=spg_im_beg;ending(1)=spg_im_end
    endif
    if(sponge_layers(2))then
      begin(2)=spg_jm_beg;ending(2)=spg_jm_end
    endif
    do layer=1,2
      if(begin(layer)<0)cycle
      lo(:,layer)=[is,js,ks];hi(:,layer)=[ie,je,ke]
      lo(layer,layer)=max(lo(layer,layer),begin(layer))
      hi(layer,layer)=min(hi(layer,layer),ending(layer))
      counts(layer)=product(max(0,hi(:,layer)-lo(:,layer)+1))
    enddo
    allocate(xcoef(counts(1)),ycoef(counts(2)))
    if(counts(1)>0)then
      call require(all(lbound(sponge_damp_coef_im)<=lo(:,1)).and.all(ubound(sponge_damp_coef_im)>=hi(:,1)), &
        'AIR5 x+ sponge coefficient bounds do not cover the requested layer')
      xcoef(:)=reshape(sponge_damp_coef_im(lo(1,1):hi(1,1),lo(2,1):hi(2,1),lo(3,1):hi(3,1)),[counts(1)])
    endif
    if(counts(2)>0)then
      call require(all(lbound(sponge_damp_coef_jm)<=lo(:,2)).and.all(ubound(sponge_damp_coef_jm)>=hi(:,2)), &
        'AIR5 y+ sponge coefficient bounds do not cover the requested layer')
      ycoef(:)=reshape(sponge_damp_coef_jm(lo(1,2):hi(1,2),lo(2,2):hi(2,2),lo(3,2):hi(3,2)),[counts(2)])
    endif
    call require(all(ieee_is_finite(xcoef).and.xcoef>=0.0_c_double.and.xcoef<=1.0_c_double).and. &
      all(ieee_is_finite(ycoef).and.ycoef>=0.0_c_double.and.ycoef<=1.0_c_double), &
      'AIR5 sponge weights are outside the convex range')
    call check(sponge_prepare_cpp(handle,first(:,1),last(:,1),begin,ending,xcoef,ycoef),'AIR5 packed sponge workspace')
    if(lio)write(*,'(a,2(1x,l1),a,l1)') 'ASTR_CPP_AIR5_SPONGE x+/y+=',sponge_layers,' compensation=',options%compensated
    write(*,'(a,i0,a,2(1x,i0),a,2(1x,es14.6))') 'ASTR_CPP_AIR5_SPONGE rank=',mpirank, &
      ' nodes=',counts,' max_weights=',max(0.0_c_double,maxval(xcoef)),max(0.0_c_double,maxval(ycoef))
  end subroutine

  subroutine prepare_air5_wall_heat(handle)
    type(c_ptr),intent(in) :: handle
    character(32) :: floor_value,height_value
    integer :: floor_status,height_status,status,i,j,k
    real(c_double) :: height,local_wall_y,wall_y,distance
    call get_case_option('air5_wall_temperature_floor_k',floor_value,status=floor_status)
    call get_case_option('air5_wall_temperature_floor_height_m',height_value,status=height_status)
    if(floor_status==1.and.height_status==1)return
    call require(floor_status==0.and.height_status==0,'AIR5 wall heat requires both floor and height')
    read(floor_value,*,iostat=status) wall_heat_floor
    call require(status==0.and.wall_heat_floor>0.0_c_double,'AIR5 wall heat floor must be positive')
    read(height_value,*,iostat=status) height
    call require(status==0.and.height>0.0_c_double,'AIR5 wall heat height must be positive')
    call require(wall_blowing,'AIR5 wall heat requires the active legacy_random lower wall')
    do k=0,km
      do j=0,jm
        call require(all(x(0:im,j,k,1)==x(0:im,0,0,1)).and.all(x(0:im,j,k,2)==x(0,j,0,2)), &
          'AIR5 wall heat applies to flat tensor-product x/y grids')
      enddo
    enddo
    local_wall_y=huge(wall_y)
    if(physical_low(2)==1)local_wall_y=x(0,0,0,2)
    call MPI_Allreduce(local_wall_y,wall_y,1,MPI_DOUBLE_PRECISION,MPI_MIN,options%comm,status)
    call check(status,'AIR5 wall heat wall coordinate')
    wall_heat_first=[im+1,jm+1,0];wall_heat_last=[-1,-1,km]
    do i=first(1,1),last(1,1)
      if(x(i,0,0,1)<wall_blowing_xa.or.x(i,0,0,1)>wall_blowing_xc)cycle
      wall_heat_first(1)=min(wall_heat_first(1),i);wall_heat_last(1)=i
    enddo
    do j=first(2,1),last(2,1)
      distance=x(0,j,0,2)-wall_y
      if(distance<=0.0_c_double.or.distance>height)cycle
      wall_heat_first(2)=min(wall_heat_first(2),j);wall_heat_last(2)=j
    enddo
    if(all(wall_heat_first<=wall_heat_last))call check(air5_wall_heat_prepare(handle),'AIR5 wall heat report')
    if(lio)write(*,'(a,4(1x,es24.16e3))') 'AIR5_WALL_HEAT floor_K height_m x_min_m x_max_m=', &
      wall_heat_floor,height,wall_blowing_xa,wall_blowing_xc
  end subroutine

  integer(c_int) function apply_air5_post_update(handle) result(status)
    type(c_ptr),intent(in) :: handle
    integer(c_int) :: nodes
    real(c_double) :: heat
    status=apply_air5_sponge(handle)
    if(status/=0.or.wall_heat_floor==0.0_c_double)return
    if(any(wall_heat_first>wall_heat_last))return
    status=air5_wall_heat_apply(handle,wall_heat_first,wall_heat_last,wall_heat_floor,options%preserve,nodes,heat)
    if(status/=0)return
    if(heat>0.0_c_double)write(*,'(a,4(1x,i0),1x,es25.16e3)') &
      'AIR5_WALL_HEAT rank/step/stage/nodes/heat_J=',mpirank,nstep+1,rkstep,nodes,heat
  end function

  integer(c_int) function apply_air5_sponge(handle) result(status)
    type(c_ptr),intent(in) :: handle
    integer(c_int) :: layer,axis
    status=0
    do layer=1,2
      if(.not.sponge_layers(layer))cycle
      do axis=0,2
        call check(device_exchange_axis(handle,device_q,axis,0_c_int),'AIR5 sponge q halo')
      enddo
      call check(sponge_apply_cpp(handle,layer-1_c_int),'AIR5 sponge layer')
    enddo
  end function

  subroutine reconcile_wall_velocity(velocity)
    real(c_double),intent(inout) :: velocity(0:im,0:km)
    real(c_double) :: x_send(0:km),x_recv(0:km),z_recv(0:im)
    integer :: rank,left,right,back,front,ierr
    ! Copy endpoint velocity before converting to q. Averaging two different
    ! wall momenta and energies would turn velocity variance into internal energy.
    rank=irk+isize*krk
    if(isize>1) then
      left=merge(rank-1,MPI_PROC_NULL,irk>0)
      right=merge(rank+1,MPI_PROC_NULL,irk<isize-1)
      x_send=velocity(im,:)
      call MPI_Sendrecv(x_send,km+1,MPI_DOUBLE_PRECISION,right,0,x_recv,km+1,MPI_DOUBLE_PRECISION,left,0, &
        mpi_jmin,MPI_STATUS_IGNORE,ierr)
      call check(ierr,'AIR5 random wall x endpoint exchange')
      if(left/=MPI_PROC_NULL) velocity(0,:)=x_recv
    endif
    if(ksize==1) then
      velocity(:,0)=velocity(:,km)
    else
      back=irk+isize*modulo(krk-1,ksize)
      front=irk+isize*modulo(krk+1,ksize)
      call MPI_Sendrecv(velocity(:,km),im+1,MPI_DOUBLE_PRECISION,front,1,z_recv,im+1,MPI_DOUBLE_PRECISION,back,1, &
        mpi_jmin,MPI_STATUS_IGNORE,ierr)
      call check(ierr,'AIR5 random wall z endpoint exchange')
      velocity(:,0)=z_recv
    endif
  end subroutine

  integer(c_int) function no_boundary_rhs(handle) result(status)
#ifdef ASTR_BUILD_TESTING
    use validation_io, only: rhs_validation_requested,write_scalar_validation_snapshot
#endif
    type(c_ptr),intent(in) :: handle
#ifdef ASTR_BUILD_TESTING
    real(c_double),allocatable :: ratio(:,:,:)
#endif
    status=0
#ifdef ASTR_BUILD_TESTING
    if(options%conservative_filter.and.rhs_validation_requested())then
      call snapshot_rhs(handle,'conv')
      if(.not.options%symmetric_convection)then
        allocate(ratio(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
        call check(device_state_download(handle,device_air5_diffusion_ratio,ratio,8_c_size_t*size(ratio,kind=c_size_t)), &
          'AIR5 validation convection ratio')
        call write_scalar_validation_snapshot('convection_ratio',ratio,rkstep)
      endif
    endif
#endif
  end function

#ifdef ASTR_BUILD_TESTING
  subroutine observe_conservative_filter(handle,label)
    use validation_io, only: rhs_validation_requested,write_air5_filter_validation_snapshot
    type(c_ptr),intent(in) :: handle
    character(*),intent(in) :: label
    real(c_double),allocatable :: high(:,:,:,:),carry(:,:,:,:)
    if(nstep/=0.or.rkstep/=2.or..not.options%compensated)return
    if(.not.rhs_validation_requested())return
    allocate(high(-hm:im+hm,-hm:jm+hm,-hm:km+hm,11),carry(0:im,0:jm,0:km,11))
    call check(device_state_download(handle,device_q,high,8_c_size_t*size(high,kind=c_size_t)),'AIR5 filter validation q')
    call check(device_state_download(handle,device_air5_carry,carry,8_c_size_t*size(carry,kind=c_size_t)), &
      'AIR5 filter validation carry')
    call write_air5_filter_validation_snapshot(label,rkstep,high(0:im,0:jm,0:km,:),carry)
  end subroutine

  integer(c_int) function observe_raw_convection(handle) result(status)
    use validation_io, only: rhs_validation_requested
    type(c_ptr),intent(in) :: handle
    status=0
    if(.not.options%conservative_filter.or..not.rhs_validation_requested())return
    call snapshot(handle,'pre_rhs',rkstep)
    call snapshot_rhs(handle,'conv_raw')
    if(.not.options%symmetric_convection.and.nstep==0.and.rkstep==2)call snapshot_convection_replay(handle)
  end function

  subroutine snapshot_convection_replay(handle)
    use commvar, only: ia,ja,ka
    use shock_sensor_cpp, only: shock_mask_download_cpp
    type(c_ptr),intent(in) :: handle
    real(c_double),allocatable :: primitive(:,:,:,:),save(:,:,:,:)
    integer(c_int8_t),allocatable :: mask(:,:,:)
    integer(c_size_t) :: word_bytes
    integer :: unit
    character(1024) :: prefix
    character(1200) :: name
    allocate(primitive(-hm:im+hm,-hm:jm+hm,-hm:km+hm,10),save(0:im,0:jm,0:km,11))
    word_bytes=8_c_size_t*size(jacob,kind=c_size_t)
    call check(device_state_download(handle,device_rho,primitive(:,:,:,1),word_bytes),'replay density')
    call check(device_state_download(handle,device_velocity,primitive(:,:,:,2:4),3*word_bytes),'replay velocity')
    call check(device_state_download(handle,device_pressure,primitive(:,:,:,5),word_bytes),'replay pressure')
    call check(device_state_download(handle,device_air5_species,primitive(:,:,:,6:10),5*word_bytes),'replay species')
    call check(device_state_download(handle,device_save,save,8_c_size_t*size(save,kind=c_size_t)),'replay RK origin')
    call get_environment_variable('ASTR_VALIDATION_RHS_PREFIX',prefix)
    write(name,'(a,".rk2_replay.rank",i8.8,".bin")')trim(prefix),mpirank
    open(newunit=unit,file=trim(name),access='stream',form='unformatted',status='new',action='write')
    write(unit) [ia,ja,ka],merge(1,0,[lihomo,ljhomo,lkhomo]),options%floor
    write(unit) [im,jm,km,hm],merge(1,0,options%capturing),0.25_c_double*options%dt,q,save,jacob,dxi,primitive
    if(options%capturing)then
      allocate(mask(0:im,0:jm,0:km))
      call check(shock_mask_download_cpp(handle,mask,size(mask,kind=c_size_t)),'replay shock mask')
      write(unit) mask
    endif
    close(unit)
  end subroutine

  subroutine snapshot_rhs(handle,label)
    use commarray, only: qrhs
    use validation_io, only: write_rhs_validation_snapshot
    type(c_ptr),intent(in) :: handle
    character(*),intent(in) :: label
    call check(device_state_download(handle,device_rhs,qrhs,8_c_size_t*size(qrhs,kind=c_size_t)), &
      'AIR5 validation convection RHS')
    call write_rhs_validation_snapshot(label,nstep,rkstep)
  end subroutine
#endif

  subroutine check_air5_cpp_state(handle)
    type(c_ptr),intent(in) :: handle
    integer :: local,global,ierr
    call check(air5_device_check(handle,local),'AIR5 state status')
    call MPI_Allreduce(local,global,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    call check(ierr,'AIR5 state status reduction')
    call check(global,'AIR5 admissible state')
  end subroutine

  logical function report_step()
    report_step=nstep==0
    if(feqchkpt>0)report_step=report_step.or.mod(nstep,feqchkpt)==0
  end function

  integer function env_choice(name,values,default_choice) result(choice)
    character(*),intent(in) :: name,values(:)
    integer,intent(in),optional :: default_choice
    character(64) :: value
    integer :: status,i,local(2),range(2),ierr
    call get_environment_variable(name,value,status=status)
    choice=-1
    if(status==1)then
      choice=0
      if(present(default_choice))choice=default_choice
    endif
    if(status==0)then
      do i=1,size(values)
        if(value==values(i))choice=i-1
      enddo
    endif
    local=[choice,-choice]
    call MPI_Allreduce(local,range,2,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    call check(ierr,name)
    call require(range(1)>=0.and.range(1)==-range(2),'invalid or rank-inconsistent '//name)
  end function

  subroutine snapshot(handle,label,stage)
    use validation_io, only: rhs_validation_requested,write_q_validation_snapshot
    type(c_ptr),intent(in) :: handle
    character(*),intent(in) :: label
    integer,intent(in) :: stage
    if(.not.rhs_validation_requested())return
    call check(device_state_download(handle,device_q,q,8_c_size_t*size(q,kind=c_size_t)),'AIR5 validation q')
    call write_q_validation_snapshot(label,nstep,stage)
  end subroutine

  subroutine require(ok,label)
    logical,intent(in) :: ok
    character(*),intent(in) :: label
    if(.not.ok)call check(1,label)
  end subroutine

  subroutine check(status,label)
    integer,intent(in) :: status
    character(*),intent(in) :: label
    integer :: ignored
    if(status==0)return
    write(*,'(a,i0,3a,i0)') 'ASTR_GPU_CPP AIR5 rank=',mpirank,' ',label,' status=',status
    call MPI_Abort(MPI_COMM_WORLD,abs(status),ignored)
  end subroutine
end module
