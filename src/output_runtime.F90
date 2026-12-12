module output_runtime
  use case_model_options, only: get_case_option
  use iso_fortran_env, only: int32,int64,real64,compiler_version,compiler_options
  use astr_precision, only: real_kind,c_real_kind,clock_kind,real_bytes,real_to_word,word_to_real
  use astr_precision_io, only: read_source_reals,source_real_matches,pack_logical32,unpack_logical32
  use astr_precision_mpi, only: mpi_real_type
  use iso_c_binding, only: c_int,c_char,c_null_char
  use ieee_arithmetic, only: ieee_is_finite
  use mpi
  use commvar, only: ia,ja,ka,im,jm,km,hm,ndims,numq,num_species,num_modequ, &
    nstep,time,deltat,maxstep,use_gpu,flowtype,lcomb,lavg,lcracon,limmbou,lrestart, &
    feqchkpt,feqwsequ,feqslice,feqlist,feqavg,conschm,difschm,rkscheme,lihomo,ljhomo,lkhomo, &
    lreadgrid,gridfile,ninit,diffterm,lfilter,nondimen,turbmode,recon_schem,lchardecomp
  use commarray, only: q,rho,vel,prs,tmp,x,jacob,dxi,crinod
  use parallel, only: ig0,jg0,kg0,mpirank,irk,mpisize
  use bc, only: nscbc_farfield_policy,NSCBC_FARFIELD_POLICY_COMPATIBILITY,nscbc_outlet_top_spanwise_enabled
  use bc, only: bctype,turbinf,ninflowslice,complete_inflow_cpu_file, &
    configure_wall_blowing,wall_blowing_legacy_random,wall_blowing_nmod_t, &
    explicit_profile_nscbc_corrections_enabled,nscbc_farfield_sbli_shock_enabled,profile_low_order_nscbc_enabled, &
    profile_state_boundary_enabled,low_order_y_nonreflecting_enabled,low_order_incident_enabled
  use output_input_resources, only: set_inflow_resource_root,inflow_source_path, &
    inflow_source_name,discover_inflow_sources,set_initial_resource_root,initial_source_path,initial_source_name, &
    set_wall_resource_root,wall_source_path
  use wall_blowing_random, only: legacy_random_state_size,get_legacy_random_state, &
    put_legacy_random_state,legacy_random_runtime_signature
  use output_config, only: output_options
  use compact_runtime, only: global_compact_enabled
  use cmdefne, only: case_input_path
  use run_control_runtime, only: run_is_finished,run_control_history,active_run,mean_statistics_history, &
    mean_history_available,reset_mean_statistics_history
  use run_control_config, only: run_control_options
  use adaptive_output, only: configure_adaptive,adaptive_monitor_due,observe_adaptive,feed_adaptive_signal, &
    adaptive_shared_config,adaptive_shared_state,adaptive_shared_file
  use output_config_collective, only: read_output_options_collective
  use output_archive, only: configure_archives,begin_archives,observe_archives,archive_control_file,archives_enabled
  use index_slice_archive, only: configure_index_slices,observe_index_slices
  use insitu_temporal_runtime, only: observe_temporal_products
  use insitu_catalog_render, only: observe_catalog_images
  use insitu_catalog_wall, only: observe_catalog_walls
  use insitu_catalog_m12, only: observe_catalog_m12_diagnostics
  use checkpoint_state_io
  use checkpoint_bundle
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
  use single_temperature_runtime, only: single_temperature_checkpoint_metadata,single_temperature_metadata_size
#endif
  use insitu_checkpoint_batch, only: create_batch,copy_batch_file
  use insitu_session, only: configure_output_statistics,output_statistics_file, &
    output_render_file,begin_output_insitu,complete_output_insitu,output_render_repartition_allowed, &
    restart_output_statistics
  use insitu_schedule, only: sample_schedule,configure_schedule,poll_schedule, &
    write_schedule_state,restore_schedule_state
  use statistic, only: channel_driver_state,complete_mean_statistics_file,nsamples
  use benchmark_runtime, only: benchmark_field_io_disabled,insitu_clock,report_insitu_timing
#ifdef ASTR_GPU_CPP
  use fluid_runtime, only: cpp_export_host_state,cpp_import_host_state,cpp_crashfix_supported,cpp_adaptive_energy_sum, &
    cpp_device_context
  use inflow_timeseries_cpp, only: complete_inflow_cpp_file
  use production_statistics_runtime, only: complete_compact_statistics_file,compact_statistics_host_bytes, &
    compact_statistics_requested,compact_statistics_supported, &
    initialize_compact_statistics_gpu=>initialize_compact_statistics_cpp
#ifdef ASTR_AIR5_CHEMISTRY
  use chemistry_runtime_cpp, only: air5_wall_sample_state,air5_outlet_backflow_mach
  use chemistry_mean_statistics_cpp, only: initialize_air5_mean_statistics_cpp,complete_air5_mean_statistics_cpp_file, &
    slice_air5_mean_info_cpp,air5_mean_statistics_cpp_device_bytes
  use chemistry_conservation_cpp, only: configure_air5_conservation_cpp, &
    air5_conservation_state=>air5_conservation_state_cpp,restore_air5_conservation_state=>restore_air5_conservation_state_cpp, &
    begin_air5_conservation_file=>begin_air5_conservation_file_cpp
#endif
#endif
#ifdef ASTR_AIR5_CHEMISTRY
  use commarray, only: tve,spc
  use chemistry_compensation, only: air5_carry,air5_compensated
  use chemistry_flow_runtime, only: air5_step_history,air5_history_enabled,air5_tolerance_choice, &
    air5_conservative_filter,air5_filter_identity,air5_activity_threshold,air5_activity_algorithm_version, &
    air5_chemistry_rtol,air5_chemistry_atol_factor,air5_chemistry_ev_atol_factor,air5_profile_ode, &
    air5_local_activity,air5_local_activity_version,air5_terminal_projection,air5_terminal_policy_explicit
  use chemistry_hbl_boundary, only: complete_air5_top_contract
#endif
#ifdef _CUDA
  use crashfix_gpu, only: crashfix_support_status_gpu,reconcile_crashfix_history_gpu
  use statistic_gpu, only: gpu_adaptive_energy_sum
  use checkpoint_state_gpu, only: checkpoint_perfect_gas_gpu,checkpoint_crashfix_gpu, &
    checkpoint_lean_perfect_gas_gpu,rebuild_checkpoint_primitives_gpu
  use production_statistics_gpu, only: complete_compact_statistics_file,compact_statistics_host_bytes, &
    compact_statistics_requested,compact_statistics_supported,initialize_compact_statistics_gpu
  use inflow_timeseries_gpu, only: complete_inflow_gpu_file
#ifdef ASTR_AIR5_CHEMISTRY
  use checkpoint_state_gpu, only: checkpoint_air5_gpu
  use chemistry_mean_statistics_gpu, only: initialize_air5_mean_statistics_gpu,complete_air5_mean_statistics_file, &
    air5_mean_statistics_device_bytes,slice_air5_mean_info_gpu
  use chemistry_flow_solver_gpu, only: air5_conservation_state=>air5_conservation_state_gpu, &
    restore_air5_conservation_state=>restore_air5_conservation_state_gpu, &
    begin_air5_conservation_file=>begin_air5_conservation_file_gpu,configure_air5_checkpoint_conservation_gpu
#endif
#endif
  implicit none
  private
  public :: configure_output_runtime,begin_output_runtime,completed_output_runtime,new_output_enabled
  public :: initial_output_runtime
  public :: observe_output_adaptive
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
  public :: single_temperature_restoring
#endif
  public :: bootstrap_output_resources,output_resource_path
  public :: prepare_preview_paths,configure_preview_runtime,restore_preview_runtime
  public :: refresh_output_mean_statistics,write_scheduled_device_mean_statistics
  public :: validate_output_run_control
  public :: complete_restored_output_probe
  logical,save :: enabled=.false.
  logical,save :: options_loaded=.false.
  logical,save :: statistics_active=.false.
  logical,save :: compact_statistics=.false.
  logical,save :: mean_statistics=.false.
  logical,save :: mean_path_ready=.false.,registered_mean_enabled=.false.
  logical,save :: restore_probe_pending=.false.
  logical,save :: operator_statistics_new_window=.false.
  logical,save :: profile_wall_file=.false.,profile_wall_phase_file=.false.
  logical,save :: cold_archives_pending=.false.
  integer(int64),save :: restored_mean_path=0
  logical,save :: conservation_statistics=.false.
  logical,save :: repartitioning=.false.
  logical,save :: restored_statistics_saved=.true.
  logical,save :: precision_changed=.false.
  logical,save :: read_profile_geometry_verified=.false.
  ! Bounded x/z channel repartition passed the approved frozen-field matrix.
  logical,parameter :: channel_repartition_validated=.true.
  type(output_options),save :: options
  type(checkpoint_retention),save :: ledger
  type(sample_schedule),save :: checkpoint_schedule
  integer(int64),save :: contract(8),last_step=-1
  integer(int64),save :: schedule_origin_step=0
  real(real_kind),save :: schedule_origin_time=0
  real(real_kind),save :: initial_dt_used=0
  integer,save :: inflow_count=0
  character(64),parameter :: air5_resources(4)=[character(64) :: &
    'air5_hbl_domain.dat','air5_hbl_profile.dat','air5_hbl_initial_field.dat','air5_incident_shock.dat']
  interface
    function preview_output(batch,output) bind(C,name='astr_checkpoint_preview_output') result(status)
      import c_int,c_char
      character(c_char),intent(in) :: batch(*),output(*)
      integer(c_int) :: status
    end function
    function reuse_run(root,restore,reuse) bind(C,name='astr_checkpoint_reuse_run') result(status)
      import c_int,c_char
      character(c_char),intent(in) :: root(*),restore(*)
      integer(c_int),intent(out) :: reuse
      integer(c_int) :: status
    end function
  end interface
contains
  subroutine prepare_preview_paths()
    use insitu_run_config, only: insitu_options
    use insitu_config_collective, only: read_insitu_options_collective
    type(insitu_options) :: preview
    character(1024) :: filename,message
    integer :: status
    logical :: ok
    call load_output_options()
    filename=''
    call get_environment_variable('ASTR_INSITU_CONFIG',filename,status=status)
    call check(status==0.and.len_trim(filename)>0,'preview requires an explicit in-situ configuration')
    call read_insitu_options_collective(trim(filename),MPI_COMM_WORLD,preview,ok,message)
    call check(ok,trim(message))
    call check(preview_output(trim(options%restore_directory)//c_null_char, &
      trim(preview%output_directory)//c_null_char)==0, &
      'preview requires an empty output directory and working directory outside the source run')
  end subroutine

  subroutine configure_preview_runtime()
    use insitu_session, only: configure_preview_insitu
    character(1024) :: directory
    call configure_output_runtime()
    call check(use_gpu.and. &
      ((trim(flowtype)=='tgv'.and.all([ia,ja,ka]==32).and.all(bctype==1).and.ninit==0.and.trim(conschm)=='643e').or. &
       (trim(flowtype)=='bl'.and.all([ia,ja,ka]==[450,130,96]).and.all(bctype==[11,21,41,50,1,1]).and. &
        ninit==2.and.trim(conschm)=='743e'.and.recon_schem==5.and.lchardecomp)).and. &
      .not.lreadgrid.and.nondimen.and.numq==5.and.num_species==0.and.num_modequ==0.and. &
      .not.lcomb.and..not.lavg.and.trim(difschm)=='643e', &
      'preview requires approved FP64 TGV 32^3 or frozen M12 450x130x96 state')
    call check(len_trim(options%restore_directory)>0,'preview requires an existing new-format checkpoint')
    call check(.not.options%checkpoint%enabled.and..not.options%volume%enabled.and. &
      .not.options%slices%enabled.and..not.options%adaptive%enabled,'preview forbids production output and adaptive clocks')
    call configure_preview_insitu(directory)
    call check(preview_output(trim(options%restore_directory)//c_null_char,trim(directory)//c_null_char)==0, &
      'preview requires an empty output directory and working directory outside the source run')
  end subroutine

  subroutine restore_preview_runtime()
    use iso_c_binding, only: c_int64_t
#ifdef _CUDA
    use gpu_runtime, only: gpu_prepare_preview_geometry
#elif defined(ASTR_GPU_CPP)
    use fluid_runtime, only: cpp_prepare_preview_state
#endif
    type(checkpoint_state_identity) :: identity,expected,geometry_identity
    character(8) :: magic
    integer(int64) :: saved(8),remaining,header(13)
    real(real_kind),allocatable :: buffer(:,:,:,:)
    integer :: unit,status,closed,a,b,m
    logical :: ok,matched
    real(clock_kind) :: restore_started,restore_seconds,restore_max
#ifdef ASTR_WITH_CATALYST
    interface
      integer(c_int) function preview_source_set(path,step,t,fcomm) &
          bind(C,name='astr_insitu_preview_source_set')
        import c_char,c_int,c_int64_t,c_real_kind
        character(c_char),intent(in) :: path(*)
        integer(c_int64_t),value :: step
        real(c_real_kind),value :: t
        integer(c_int),value :: fcomm
      end function
    end interface
#endif
    restore_started=MPI_Wtime()
    magic='';saved=0;matched=.false.
    call validate_checkpoint_bundle(trim(options%restore_directory),MPI_COMM_WORLD,ok)
    call check(ok,'invalid preview checkpoint bundle')
    call checkpoint_state_header(trim(options%restore_directory)//'/state.h5',header,comm=MPI_COMM_WORLD)
    call check(header(13)==2,'preview requires a full checkpoint written with exact_restart=t')
    ! Only read the control prefix. Production clocks, RNG and driver history stay untouched.
    open(newunit=unit,file=trim(options%restore_directory)//'/control.bin',status='old', &
      access='stream',form='unformatted',convert='little_endian',action='read',iostat=status)
    call check(status==0,'open preview control metadata')
    call read_control_contract(unit,magic,saved,status)
    if(status==0) read(unit,iostat=status) identity%step,identity%time,identity%dt_used,identity%dt_next
    close(unit,iostat=closed)
    call check(status==0.and.closed==0.and. &
      ((trim(flowtype)=='tgv'.and.(magic=='ASTROC04'.or.magic=='ASTROC07')).or. &
       (trim(flowtype)=='bl'.and.(magic=='ASTROC06'.or.magic=='ASTROC09'))), &
      'preview control prefix differs from the admitted source; adaptive/RNG restoration is not performed')
    call check(saved(6)==1,'preview requires a GPU checkpoint')
    call check(.not.statistics_active.or.btest(saved(8),0),'preview checkpoint lacks native statistics')
    expected=identity
    geometry_identity=checkpoint_state_identity(0_int64,0.e0_real_kind,0.e0_real_kind,1.e0_real_kind)
    call allocate_checkpoint_buffer([im,jm,km],hm,13,state_host_budget(),buffer,remaining,MPI_COMM_WORLD)
    call checkpoint_state_transfer(trim(options%restore_directory)//'/../../resources/geometry.h5',.false.,.true., &
      [ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm,buffer,geometry_identity,remaining,MPI_COMM_WORLD, &
      allow_repartition=.false.,restored_exact=matched)
    call check(matched.and.geometry_identity%step==0.and.geometry_identity%time==0.e0_real_kind.and. &
      geometry_identity%dt_used==0.e0_real_kind.and.geometry_identity%dt_next==1.e0_real_kind,'preview geometry identity mismatch')
    call check(.not.allocated(jacob).and..not.allocated(dxi),'preview geometry was already initialized')
    allocate(jacob(-hm:im+hm,-hm:jm+hm,-hm:km+hm), &
      dxi(-hm:im+hm,-hm:jm+hm,-hm:km+hm,3,3),stat=status)
    call check(status==0,'cannot allocate saved preview metrics')
    x=buffer(:,:,:,1:3)
    jacob=buffer(:,:,:,4)
    m=4
    do b=1,3
      do a=1,3
        m=m+1
        dxi(:,:,:,a,b)=buffer(:,:,:,m)
      enddo
    enddo
    deallocate(buffer)
#ifdef _CUDA
    call gpu_prepare_preview_geometry()
    call checkpoint_perfect_gas_gpu(trim(options%restore_directory)//'/state.h5',.false., &
      [ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm,identity,state_host_budget(),MPI_COMM_WORLD, &
      allow_repartition=.false.,restored_exact=matched)
#elif defined(ASTR_GPU_CPP)
    call checkpoint_perfect_gas_state(trim(options%restore_directory)//'/state.h5',.false., &
      [ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm,q,rho,vel,prs,tmp,identity,state_host_budget(),MPI_COMM_WORLD, &
      allow_repartition=.false.,restored_exact=matched)
    call cpp_prepare_preview_state()
#else
    call check(.false.,'device preview requires a CUDA build')
#endif
    call check(matched.and.identity%step==expected%step.and.identity%time==expected%time.and. &
      identity%dt_used==expected%dt_used.and.identity%dt_next==expected%dt_next,'preview flow/control clock mismatch')
    call check(identity%step<=huge(nstep),'preview step exceeds solver integer range')
    nstep=identity%step;time=identity%time;deltat=identity%dt_next
#ifdef ASTR_WITH_CATALYST
    call check(preview_source_set(trim(options%restore_directory)//c_null_char,identity%step,identity%time, &
      int(MPI_COMM_WORLD,c_int))==0,'cannot register preview source identity')
#endif
    call begin_output_insitu()
    if(statistics_active) call output_statistics_file(trim(options%restore_directory)//'/statistics.h5', &
      .false.,identity,state_host_budget(),allow_repartition=.false.)
    restore_seconds=MPI_Wtime()-restore_started
    call MPI_Allreduce(restore_seconds,restore_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,status)
    call check(status==MPI_SUCCESS,'preview restore timing consensus')
    if(mpirank==0) then
      write(*,'(a,es24.16)') 'ASTR_INSITU_PREVIEW_RESTORE seconds=',restore_max
      write(*,'(a,i0,a,es24.16,a)') 'ASTR_INSITU_PREVIEW restored_step=',nstep,' time=',time,' advances=0'
    endif
  end subroutine

  logical function dynamic_output_case()
    dynamic_output_case=trim(flowtype)=='bl'.and.trim(turbinf)=='intp'
  end function
  logical function air5_c17_output_case()
    air5_c17_output_case=.false.
#if defined(ASTR_AIR5_CHEMISTRY) && defined(ASTR_GPU_CPP)
    air5_c17_output_case=use_gpu.and.trim(flowtype)=='air5hbl'.and.lcomb.and.numq==11.and. &
      num_species==5.and.num_modequ==1.and.lreadgrid.and..not.nondimen.and.all(bctype==[11,21,41,50,1,1])
#endif
  end function

  logical function air5_output_case()
    air5_output_case=.false.
#ifdef ASTR_AIR5_CHEMISTRY
    air5_output_case=(trim(flowtype)=='air5hbl'.or.trim(flowtype)=='air5sbli').and.lcomb.and.numq==11.and. &
      num_species==5.and.num_modequ==1.and..not.lreadgrid.and. &
      all(bctype==[11,50,41,51,1,1])
    air5_output_case=air5_output_case.or.air5_c17_output_case()
#endif
  end function
  logical function air5_conservation_checkpoint()
    air5_conservation_checkpoint=.false.
#if defined(ASTR_AIR5_CHEMISTRY)
#if defined(ASTR_GPU_CPP)
    air5_conservation_checkpoint=air5_output_case().and.use_gpu.and.conservation_statistics
#elif defined(_CUDA)
    air5_conservation_checkpoint=air5_output_case().and.use_gpu
#endif
#endif
  end function
  integer function air5_resource_count() result(count)
    count=3
    if(trim(flowtype)=='air5sbli') count=4
  end function
  function air5_checkpoint_resources() result(names)
    character(64),allocatable :: names(:)
    logical :: selected(4)
    selected=[.not.air5_c17_output_case(),.true.,.false.,trim(flowtype)=='air5sbli']
    inquire(file=trim(output_resource_path('air5_hbl_initial_field.dat', &
      'datin/air5_hbl_initial_field.dat')),exist=selected(3))
    names=pack(air5_resources,selected)
  end function
  logical function new_output_enabled()
    new_output_enabled=enabled
  end function

  logical function tgv_repartition_case()
    tgv_repartition_case=trim(flowtype)=='tgv'.and.all(bctype==1).and..not.lreadgrid.and. &
      ninit==0.and..not.mean_statistics.and..not.compact_statistics.and. &
      trim(conschm)=='643e'.and.trim(difschm)=='643e'.and.lfilter.and.diffterm.and. &
      output_render_repartition_allowed()
  end function

  logical function channel_repartition_case()
    character(128) :: mode,value
    real(real_kind) :: forcing
    integer :: status,ios
    channel_repartition_case=.false.
    if(.not.channel_repartition_validated) return
    if(trim(flowtype)/='channel'.or.any(bctype/=[1,1,41,41,1,1])) return
    if(lreadgrid.or.ninit/=3.or..not.nondimen.or.any([ia,ja,ka]/=16)) return
    if(jg0/=0.or.jm/=ja.or..not.lihomo.or.ljhomo.or..not.lkhomo) return
    if(compact_statistics.or.statistics_active) return
    if(trim(conschm)/='643e'.or.trim(difschm)/='643e'.or..not.lfilter.or..not.diffterm) return
    if(.not.output_render_repartition_allowed()) return
    call get_case_option('channel_force_mode',mode,status=status)
    if(status/=0.or.trim(mode)/='fixed') return
    call get_case_option('channel_force_fixed',value,status=status)
    if(status/=0) return
    read(value,*,iostat=ios) forcing
    if(ios/=0) return
    if(.not.ieee_is_finite(forcing)) return
    channel_repartition_case=forcing==1.e-4_real_kind
  end function

  logical function registered_repartition_case()
    registered_repartition_case=tgv_repartition_case().or.channel_repartition_case().or. &
      curve_repartition_case().or.air5_repartition_case()
  end function

  logical function air5_repartition_case()
    character(64) :: value
    integer :: status,i
    character(32),parameter :: names(4)=[character(32) :: 'source_mode', &
      'convection_limiter','diffusion_limiter','top_mode']
    character(32),parameter :: expected(4)=[character(32) :: 'coupled','symmetric_species','layered','characteristic']
    air5_repartition_case=.false.
#ifdef ASTR_AIR5_CHEMISTRY
    if(.not.air5_output_case()) return
    if(ninit/=0.or.nondimen.or.any([ia,ja,ka]/=16)) return
    if(jg0/=0.or.jm/=ja.or.lihomo.or.ljhomo.or..not.lkhomo) return
    if(trim(flowtype)=='air5hbl') then
      if(ig0/=0.or.im/=ia.or.recon_schem/=5) return
    else
      if(kg0/=0.or.km/=ka.or.recon_schem/=3) return
    endif
    if(mpisize<1.or.mpisize>2.or.compact_statistics.or.statistics_active) return
    if(.not.air5_compensated.or.trim(turbmode)/='none') return
    if(trim(conschm)/='643e'.or.trim(difschm)/='643e'.or..not.lfilter.or..not.diffterm) return
    if(lchardecomp.or..not.output_render_repartition_allowed()) return
    do i=1,size(names)
      call get_case_option(trim(names(i)),value,status=status)
      if(status/=0.or.trim(value)/=trim(expected(i))) return
    enddo
    air5_repartition_case=.true.
#endif
  end function

  logical function curve_repartition_case()
    curve_repartition_case=trim(flowtype)=='bl'.and.lreadgrid.and.ninit==0.and.nondimen.and. &
      mpisize>=1.and.mpisize<=2.and. &
      all([ia,ja,ka]==16).and.all(bctype==[11,21,41,51,1,1]).and. &
      (trim(turbinf)=='prof'.or.(dynamic_output_case().and.inflow_count==12)).and. &
      jg0==0.and.jm==ja.and..not.lihomo.and..not.ljhomo.and.lkhomo.and. &
      .not.statistics_active.and. &
      trim(conschm)=='543e'.and.trim(difschm)=='643e'.and.lfilter.and.diffterm.and. &
      trim(turbmode)=='none'.and.recon_schem==3.and..not.lchardecomp.and. &
      output_render_repartition_allowed()
  end function

  function registered_repartition_axes() result(axes)
    logical :: axes(3)
    axes=[.true.,.not.channel_repartition_case(),.true.]
    if(curve_repartition_case()) axes=[.true.,.false.,.true.]
    if(air5_repartition_case()) then
      axes=[.false.,.false.,.true.]
      if(trim(flowtype)=='air5sbli') axes=[.true.,.false.,.false.]
    endif
  end function

  integer(int64) function state_host_budget() result(bytes)
    bytes=options%host_budget_bytes
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    bytes=bytes-compact_statistics_host_bytes()
#endif
  end function

  subroutine check(ok,message)
    logical,intent(in) :: ok
    character(*),intent(in) :: message
    call checkpoint_state_require(ok,MPI_COMM_WORLD,message)
  end subroutine

  function last_runtime_checkpoint() result(path)
    character(1200) :: path
    path=last_published_checkpoint(ledger)
    if(trim(path)=='none in this run'.and.len_trim(options%restore_directory)>0) path=options%restore_directory
  end function

  logical function profile_checkpoint_definition()
    profile_checkpoint_definition=trim(flowtype)=='bl'.and.ninit==2.and.nondimen.and. &
      trim(conschm)=='743e'.and.(trim(difschm)=='643e'.or.trim(difschm)=='643c').and. &
      recon_schem==5.and.lchardecomp.and.trim(turbinf)=='prof'.and. &
      (all(bctype==[11,21,41,50,1,1]).or.all(bctype==[11,22,41,52,1,1]))
  end function

  logical function extruded_profile_output_case()
    extruded_profile_output_case=.not.lreadgrid.and.(profile_checkpoint_definition().or. &
      profile_state_boundary_enabled().or.profile_low_order_nscbc_enabled().or. &
      (flowtype=='bl'.and.low_order_y_nonreflecting_enabled()))
  end function

  logical function static_read_profile_definition()
    use bc, only: wall_blowing_amplitude,profile_nscbc_outlet_enabled
    use numerical_forms, only: convection_form,viscous_form
    logical :: compact_plate,explicit_top
    compact_plate=trim(conschm)=='743e'.and.trim(difschm)=='643c'.and.recon_schem==5.and.lchardecomp.and. &
      (all(bctype==[11,21,41,50,1,1]).or.profile_nscbc_outlet_enabled())
    explicit_top=trim(conschm)=='543e'.and.trim(difschm)=='643e'.and.recon_schem==3.and..not.lchardecomp.and. &
      all(bctype==[11,21,41,52,1,1])
    static_read_profile_definition=trim(flowtype)=='bl'.and.lreadgrid.and.ninit==3.and.nondimen.and. &
      (compact_plate.or.explicit_top).and.diffterm.and.trim(turbinf)=='prof'.and. &
      convection_form=='standard'.and.viscous_form=='standard'.and. &
      .not.wall_blowing_legacy_random.and.abs(wall_blowing_amplitude)<=1.e-10_real_kind
  end function

  logical function read_profile_output_candidate()
    ! Existing rank-local RNG history and static-profile resources do not
    ! depend on a particular convection/diffusion formula. Geometry is
    ! checked below before publishing or restoring this Cartesian layout.
    read_profile_output_candidate=lreadgrid.and.(profile_checkpoint_definition().or.static_read_profile_definition().or. &
      (wall_blowing_legacy_random.and.flowtype=='bl'.and.ninit==3.and.nondimen.and.turbinf=='prof')).and. &
      (real_bytes==8.or.static_read_profile_definition()).and. &
      ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb
  end function

  logical function read_profile_output_case()
    read_profile_output_case=read_profile_output_candidate().and.read_profile_geometry_verified.and. &
      (wall_blowing_legacy_random.or.static_read_profile_definition())
  end function

  subroutine verify_read_profile_geometry()
    use insitu_boundary_layer, only: cartesian_block_axes,cartesian_axis_direction
    real(real_kind),allocatable :: axes(:),local(:),global(:)
    integer :: cells(3),intervals(3),origin(3),direction(3),n,nlocal,d,owned,lo,go,err
    integer(int64) :: bytes
    logical :: valid
    real(8) :: started
    if(read_profile_geometry_verified) return
    started=insitu_clock()
    cells=[im,jm,km];intervals=[ia,ja,ka];origin=[ig0,jg0,kg0]
    n=sum(intervals)+3;nlocal=sum(cells)+3
    bytes=(2_int64*n+nlocal)*real_bytes
    call check(bytes<=options%host_budget_bytes,'read-profile Cartesian proof exceeds host budget')
    allocate(axes(nlocal),local(n),global(n),stat=err)
    call check(err==0,'read-profile Cartesian axis allocation')
    ! The reader already populated host coordinates; no device array is downloaded.
    call cartesian_block_axes(x,cells,hm,axes,valid)
    call check(valid,'read-profile checkpoint requires finite axis-separable Cartesian coordinates')
    local=0;lo=0;go=0
    do d=1,3
      if(all(pack(origin,[d/=1,d/=2,d/=3])==0)) then
        owned=cells(d)
        if(origin(d)+cells(d)==intervals(d)) owned=owned+1
        local(go+origin(d)+1:go+origin(d)+owned)=axes(lo+1:lo+owned)
      endif
      lo=lo+cells(d)+1;go=go+intervals(d)+1
    enddo
    call MPI_Allreduce(local,global,n,mpi_real_type,MPI_SUM,MPI_COMM_WORLD,err)
    call check(err==MPI_SUCCESS,'read-profile Cartesian axis reduction')
    valid=.true.;lo=0;go=0
    do d=1,3
      direction(d)=cartesian_axis_direction(global(go+1:go+intervals(d)+1))
      valid=valid.and.direction(d)==1
      valid=valid.and.all(axes(lo+1:lo+cells(d)+1)==global(go+origin(d)+1:go+origin(d)+cells(d)+1))
      lo=lo+cells(d)+1;go=go+intervals(d)+1
    enddo
    call check(valid,'read-profile checkpoint requires increasing Cartesian axes agreeing at MPI shared nodes')
    read_profile_geometry_verified=.true.
    write(*,'(a,i0,a,3(i0,1x),a,i0,a)') 'ASTR_OUTPUT_PROFILE_GRID rank=',mpirank, &
      ' cartesian=T axis_directions=',direction,' temporary_host_bytes=',bytes,' geometry_d2h_bytes=0'
    call report_insitu_timing('checkpoint_profile_cartesian_proof',started,nstep)
  end subroutine

  logical function joint_sbli_output_case()
    use bc, only: nscbc_inviscid_incident_enabled
    joint_sbli_output_case=.false.
    if(trim(flowtype)/='bl') return
    joint_sbli_output_case=explicit_profile_nscbc_corrections_enabled().and. &
      nscbc_farfield_sbli_shock_enabled().and.(diffterm.or.nscbc_inviscid_incident_enabled()).and..not.lfilter
  end function

  function profile_grid_resource_name() result(name)
    character(128) :: name
    name='grid.h5'
    if(extruded_profile_output_case()) name='grid.2d'
  end function

  function profile_grid_resource_source() result(path)
    character(1200) :: path
    path=gridfile
    if(extruded_profile_output_case()) path='datin/grid.2d'
  end function

  logical function new_form_physical_boundary_case()
    use numerical_forms, only: convection_form,viscous_form,simple_physical_boundary_axis,ldc_boundary_layout,x_open_boundary_layout
    new_form_physical_boundary_case=(convection_form=='keep'.or.viscous_form=='me6_opti').and. &
      (simple_physical_boundary_axis(bctype)>0.or.x_open_boundary_layout(bctype).or.profile_state_boundary_enabled().or. &
      (flowtype=='ldcavity'.and.ldc_boundary_layout(bctype)).or.low_order_y_nonreflecting_enabled())
  end function

  logical function open_shock_nscbc_output_case()
    ! Static targets and a derived outlet plane require no new restart state.
    open_shock_nscbc_output_case=use_gpu.and.trim(flowtype)=='openshock'.and. &
      all(bctype==[12,22,1,1,1,1]).and..not.lreadgrid.and.ninit==0.and.nondimen.and. &
      .not.lavg.and..not.lfilter.and..not.diffterm.and..not.lchardecomp.and. &
      trim(conschm)=='543e'.and.trim(difschm)=='643e'.and.recon_schem==3
  end function

  logical function standalone_grid_resource_case()
    standalone_grid_resource_case=lreadgrid.and.trim(flowtype)/='bl'.and. &
      (trim(flowtype)=='tgv'.or.trim(flowtype)=='channel'.or.new_form_physical_boundary_case())
    standalone_grid_resource_case=standalone_grid_resource_case.or.air5_c17_output_case()
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    if(lcomb) standalone_grid_resource_case=lreadgrid
#endif
  end function

#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
  logical function single_temperature_restoring()
    single_temperature_restoring=lcomb.and.len_trim(options%restore_directory)>0
  end function
#endif

  subroutine validate_output_capability(statistics_requested,crashfix,ok,message)
    use boundary_high_order, only: high_order_adiabatic_wall_enabled,high_order_wall_enabled,high_order_boundary_enabled
    use bc, only: profile_nscbc_outlet_enabled,nscbc_farfield_incoming_only_enabled
    logical,intent(in) :: statistics_requested,crashfix
    logical,intent(out) :: ok
    character(*),intent(out) :: message
    logical :: supported_case,joint_mean,initial_family
#ifdef ASTR_BUILD_TESTING
    character(16) :: validation_mode
    integer :: validation_status
#endif
    ok=.false.;message='checkpoint restore requires a host buffer budget'
    if(len_trim(options%restore_directory)>0.and.options%host_budget_bytes<=0) return
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    if(lcomb) then
      message='fixed single-temperature adaptive field output is not available'
      if(options%adaptive%enabled) return
      message='fixed single-temperature restart uses exact_restart=f'
      if(options%exact_restart) return
      ok=.true.;message=''
      return
    endif
#endif
    if(options%volume%enabled.or.options%slices%enabled) then
      message='field archives require a registered three-dimensional field layout'
      if(ndims/=3.or..not.((numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb).or.air5_output_case())) return
    endif
    ! Exact continuation has a stricter contract than ordinary solver execution.
    if(.not.options%checkpoint%enabled.and.len_trim(options%restore_directory)==0) then
      ok=.true.;message=''
      return
    endif
    initial_family=ndims==3.and.nondimen.and..not.lreadgrid.and.ninit==0.and..not.statistics_requested.and. &
      ((all(bctype==1).and.lihomo.and.ljhomo.and.lkhomo.and. &
        (flowtype=='hit'.or.flowtype=='2dvort').and.conschm=='643e'.and.difschm=='643e').or. &
       (flowtype=='sod'.and.all(bctype==[50,50,1,1,1,1]).and..not.lihomo.and.ljhomo.and.lkhomo.and. &
        conschm=='543e'.and.difschm=='643e'.and.recon_schem==3.and..not.lchardecomp.and. &
        .not.lfilter.and..not.diffterm))
    ! AIR5 retains its complete chemical state in both restart modes.
    supported_case=initial_family.or.(trim(flowtype)=='tgv'.and.(all(bctype==1).or.high_order_wall_enabled)).or. &
      (trim(flowtype)=='tgv'.and.lreadgrid.and. &
      (all([ia,ja,ka]==32).or.all([ia,ja,ka]==64).or.all([ia,ja,ka]==128).or.all([ia,ja,ka]==256)).and. &
      all(bctype==[1,1,41,41,1,1]).and.trim(conschm)=='643e'.and.trim(difschm)=='643e').or. &
      (trim(flowtype)=='channel'.and.(all(bctype==[1,1,41,41,1,1]).or. &
        (high_order_adiabatic_wall_enabled.and.(all(bctype==[1,1,42,42,1,1]).or. &
          all(bctype==[1,1,421,421,1,1]))))).or. &
      (trim(flowtype)=='bl'.and.lreadgrid.and.(trim(turbinf)=='prof'.or.trim(turbinf)=='intp').and. &
      all(bctype==[11,21,41,51,1,1])).or.extruded_profile_output_case().or.read_profile_output_case().or. &
      (joint_sbli_output_case().and.lreadgrid).or.(profile_low_order_nscbc_enabled().and.lreadgrid).or. &
      new_form_physical_boundary_case().or.open_shock_nscbc_output_case()
#ifdef ASTR_BUILD_TESTING
    ! This bounded RK probe has no output/restart contract to publish.
    call get_environment_variable('ASTR_VALIDATION_NSCBC_RK',validation_mode,status=validation_status)
    if(validation_status==0.and.trim(validation_mode)=='1') then
      supported_case=trim(flowtype)=='openshock'.and.use_gpu.and. &
        all([ia,ja,ka]==[64,8,8]).and.all(bctype==[12,22,1,1,1,1]).and. &
        .not.lreadgrid.and.ninit==0.and.nondimen.and..not.lavg.and. &
        .not.lfilter.and..not.diffterm.and..not.lchardecomp.and. &
        trim(conschm)=='543e'.and.trim(difschm)=='643e'.and.recon_schem==3.and. &
        maxstep==5.and.deltat==1.e-5_real_kind.and. &
        .not.options%checkpoint%enabled.and..not.options%volume%enabled.and..not.options%slices%enabled.and. &
        .not.options%adaptive%enabled.and.len_trim(options%restore_directory)==0
    endif
#endif
    supported_case=supported_case.and.numq==5.and.num_species==0.and.num_modequ==0.and. &
      .not.lcomb.and.(.not.statistics_requested.or..not.use_gpu.or.trim(flowtype)=='bl')
    message='new output requires a registered TGV/HIT/vortex/Sod, wall, profile/dynamic plate or AIR5 RK3 configuration'
    if(.not.(supported_case.or.air5_output_case()).or.limmbou.or.lrestart.or.trim(rkscheme)/='rk3') return
    message='checkpoint crashfix supports only non-reacting five-variable flow'
    if(crashfix.and..not.(numq==5.and.num_species==0.and..not.lcomb)) return
    if((extruded_profile_output_case().or.read_profile_output_case().or.profile_low_order_nscbc_enabled()).and.bctype(2)==22) then
      joint_mean=profile_low_order_nscbc_enabled().or.(profile_nscbc_outlet_enabled().and. &
        conschm=='743e'.and.difschm=='643c'.and.nscbc_farfield_incoming_only_enabled().and. &
        .not.nscbc_farfield_sbli_shock_enabled()).or.(high_order_boundary_enabled.and.diffterm)
      message='joint NSCBC checkpoint: unsupported mean-statistics configuration or adaptive output'
      if(options%adaptive%enabled.or.(statistics_requested.and..not.joint_mean)) return
    endif
    message='new output initialization dimension must be 0:3'
    if(ninit<0.or.ninit>3) return
    if(air5_output_case()) then
      message='AIR5 external initialization is not registered'
      if(ninit/=0) return
      message='AIR5 mean statistics require viscous gradients'
      if(statistics_requested.and..not.diffterm) return
    endif
    ok=.true.;message=''
  end subroutine

  subroutine load_output_options()
    character(1024) :: config
    character(256) :: message
    integer :: status,length,flag,minflag,maxflag,ierr
    logical :: ok
    if(options_loaded) return
    options_loaded=.true.
    config=''
    call get_environment_variable('ASTR_OUTPUT_CONFIG',config,length=length,status=status)
    flag=0
    if (status==0.and.length>0) flag=1
    call MPI_Allreduce(flag,minflag,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS,'output configuration override reduce')
    call MPI_Allreduce(flag,maxflag,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.minflag==maxflag.and.(status==0.or.status==1), &
      'inconsistent or truncated output configuration override')
    if(maxflag==0) config='datin/input.output'
    enabled=.true.
    call read_output_options_collective(trim(config),options,MPI_COMM_WORLD,ok,message)
    call check(ok,'cannot load required output configuration '//trim(config)//': '//trim(message))
    call check(.not.lrestart,'legacy checkpoint restart is disabled; use lrestart=f and output restore_directory')
    if(mpirank==0) write(*,'(2a)') 'ASTR_OUTPUT_CONFIG_FILE ',trim(config)
  end subroutine

  function output_resource_path(name,fallback) result(path)
    character(*),intent(in) :: name,fallback
    character(1200) :: path
    path=fallback
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    if(single_temperature_restoring().and.name=='grid.h5') then
      path=trim(options%restore_directory)//'/../../resources/'//name
      return
    endif
#endif
    if(enabled.and.(trim(flowtype)=='bl'.or.trim(flowtype)=='hit'.or.trim(flowtype)=='air5hbl'.or.trim(flowtype)=='air5sbli'.or. &
      (trim(flowtype)=='tgv'.and.lreadgrid).or.new_form_physical_boundary_case()).and. &
      len_trim(options%restore_directory)>0) &
      path=trim(options%restore_directory)//'/../../resources/'//name
  end function

  subroutine bootstrap_output_resources()
    integer :: ierr
#if defined(ASTR_AIR5_CHEMISTRY) && defined(ASTR_GPU_CPP)
    character(32) :: wall_mode
#endif
    call load_output_options()
    if(.not.enabled) return
    if(len_trim(options%restore_directory)>0) then
      if(extruded_profile_output_case().or.read_profile_output_candidate().or. &
        profile_state_boundary_enabled().or.profile_low_order_nscbc_enabled().or.air5_c17_output_case().or. &
        (flowtype=='bl'.and.low_order_y_nonreflecting_enabled())) &
        call set_wall_resource_root(trim(options%restore_directory)//'/../../resources')
    endif
    if(trim(flowtype)=='bl'.and.(bctype(3)==41.or.bctype(3)==421)) call configure_wall_blowing()
#if defined(ASTR_AIR5_CHEMISTRY) && defined(ASTR_GPU_CPP)
    if(use_gpu.and.lcomb.and.flowtype=='air5hbl') then
      call get_case_option('wall_blowing_mode',wall_mode,status=ierr)
      if(ierr==0.and.trim(wall_mode)=='legacy_random') call configure_wall_blowing(air5_wall=.true.)
    endif
#endif
    if(profile_state_boundary_enabled().or.profile_low_order_nscbc_enabled().or. &
      (flowtype=='bl'.and.low_order_y_nonreflecting_enabled())) then
      if(mpirank==0) inquire(file=trim(wall_source_path('datin/wallbs.dat')),exist=profile_wall_file)
      call MPI_Bcast(profile_wall_file,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS,'wall resource inventory broadcast')
      profile_wall_phase_file=profile_wall_file.and..not.wall_blowing_legacy_random.and.wall_blowing_nmod_t>0
    endif
    if((extruded_profile_output_case().or.read_profile_output_candidate()).and.len_trim(options%restore_directory)>0.and. &
      .not.static_read_profile_definition().and. &
      .not.profile_state_boundary_enabled().and..not.profile_low_order_nscbc_enabled().and. &
      .not.low_order_y_nonreflecting_enabled()) &
      call check(wall_blowing_legacy_random,'extruded profile restart requires legacy_random checkpoint')
    if(wall_blowing_legacy_random.and.(options%checkpoint%enabled.or.len_trim(options%restore_directory)>0)) then
      call check(extruded_profile_output_case().or.read_profile_output_candidate().or. &
        profile_state_boundary_enabled().or.profile_low_order_nscbc_enabled().or.air5_c17_output_case().or. &
        (flowtype=='bl'.and.low_order_y_nonreflecting_enabled()), &
        'random wall checkpoint requires an extruded or Cartesian read-profile candidate')
      call check(.not.options%adaptive%enabled, 'random wall checkpoint adaptive scheduling is not admitted')
    endif
    if(ninit>=1.and.ninit<=3) then
      if(len_trim(options%restore_directory)>0) &
        call set_initial_resource_root(trim(options%restore_directory)//'/../../resources')
    endif
    if(dynamic_output_case()) call bootstrap_inflow_resources()
  end subroutine

  subroutine bootstrap_inflow_resources()
    character(1400) :: path,root
    character(8) :: magic
    integer :: ierr,unit,err,closed
    logical :: ok,restoring
    restoring=len_trim(options%restore_directory)>0
    root='inflow'
    if(restoring) root=trim(options%restore_directory)//'/../../resources'
    ok=.true.
    if(mpirank==0) then
      if(restoring) then
        path=trim(root)//'/inflow_index.bin'
        open(newunit=unit,file=trim(path),status='old',access='stream',form='unformatted', &
          convert='little_endian',action='read',iostat=err)
        ok=err==0
        if(ok) then
          read(unit,iostat=err) magic,inflow_count
          close(unit,iostat=closed)
          ok=err==0.and.closed==0.and.(magic=='ASTRIF01'.or.magic=='ASTRIF02')
        endif
      else
        call discover_inflow_sources(trim(root),inflow_count,ok)
      endif
    endif
    call check(ok,'dynamic inflow requires a frozen contiguous regular-file sequence from 00000')
    call MPI_Bcast(inflow_count,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.inflow_count>=4.and.inflow_count<=100000,'dynamic inflow source count')
    ! Resource names coexist while a new checkpoint is published.
    call check(288_int64*(int(inflow_count,int64)+6)+131072_int64<=options%host_budget_bytes, &
      'dynamic inflow resource metadata budget')
    if(restoring) call set_inflow_resource_root(trim(root),inflow_count)
  end subroutine

  subroutine configure_output_runtime()
    character(128) :: value
    character(256) :: capability_error
    integer :: status
    logical :: ok,read_conservation,valid_conservation
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
    logical :: root_conservation
    integer :: ierr
#endif
    call load_output_options()
    if(.not.enabled) return
    if(benchmark_field_io_disabled()) then
      options%checkpoint%enabled=.false.
      options%volume%enabled=.false.
      options%slices%enabled=.false.
      if(mpirank==0) write(*,'(a)') 'ASTR_OUTPUT no-field-I/O overrides checkpoint, volume and slices'
    endif
    if(read_profile_output_candidate().and.(wall_blowing_legacy_random.or.static_read_profile_definition()).and. &
      (options%checkpoint%enabled.or.len_trim(options%restore_directory)>0)) &
      call verify_read_profile_geometry()
    call validate_output_capability(lavg,lcracon,ok,capability_error)
    call check(ok,trim(capability_error))
    read_conservation=air5_output_case()
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
    read_conservation=read_conservation.or.(use_gpu.and.lcomb)
#endif
    if(read_conservation) then
      value=''
      valid_conservation=.true.
      call get_environment_variable('ASTR_AIR5_C4_CONSERVATION',value,status=status)
      call check(status==0.or.status==1,'AIR5 conservation option is truncated')
      select case(trim(value))
      case('1','t','T','true','TRUE','yes','YES','on','ON')
        conservation_statistics=.true.
      case('','0','f','F','false','FALSE','no','NO','off','OFF')
        conservation_statistics=.false.
      case default
        valid_conservation=.false.
      end select
      call check(valid_conservation,'invalid AIR5 conservation diagnostic option')
      call check(.not.conservation_statistics.or.use_gpu,'AIR5 conservation diagnostic is GPU-only')
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
      root_conservation=conservation_statistics
      call MPI_Bcast(root_conservation,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.(root_conservation.eqv.conservation_statistics), &
        'AIR5 conservation diagnostic option differs between ranks')
#endif
    endif
    call configure_adaptive(options%adaptive,0_int64,0.e0_real_kind,ok)
    call check(ok,'invalid adaptive monitor configuration')
    if(options%adaptive%enabled) call check(trim(flowtype)=='tgv'.and.all(bctype==1).and. &
      .not.lreadgrid.and.numq==5.and.num_species==0.and..not.lcomb.and.nondimen.and. &
      (all([ia,ja,ka]==16).or.all([ia,ja,ka]==32)), &
      'adaptive output currently admits only registered 16/32-cubed periodic Cartesian nonreacting TGV')
    call configure_output_statistics(statistics_active)
    compact_statistics=use_gpu.and.lavg.and.trim(flowtype)=='bl'
    mean_statistics=lavg.and.(.not.use_gpu.or.air5_output_case())
    call check(.not.(statistics_active.and.mean_statistics),'formal and CPU legacy statistics need separate transactions')
    call configure_archives(options)
    call configure_index_slices(trim(options%directory),trim(options%product_catalog),options%product_poll_steps, &
      len_trim(options%restore_directory)>0,benchmark_field_io_disabled())
  end subroutine

  subroutine validate_output_run_control(candidate,ok,message)
    type(run_control_options),intent(in) :: candidate
    logical,intent(out) :: ok
    character(*),intent(out) :: message
    logical :: requested_mean
    ok=.true.;message=''
#ifdef ASTR_GPU_CPP
    if(use_gpu.and.candidate%crashfix.and..not.cpp_crashfix_supported()) then
      ok=.false.;message='C++ crashfix needs five-variable central643e/KEEP643c/MP7-LD743e; mixed supports FP64 viscous_flux only'
      return
    endif
#endif
    if(candidate%crashfix) then
      ok=numq==5.and.num_species==0.and..not.lcomb
      if(.not.ok) then
        message='checkpoint crashfix supports only non-reacting five-variable flow'
        return
      endif
#ifdef _CUDA
      if(use_gpu) then
        select case(crashfix_support_status_gpu())
        case(1)
          ok=.false.;message='GPU crashfix supports only non-reacting five-variable flow'
        case(2)
          ok=.false.;message='GPU crashfix admits central 643e, KEEP 643c or MP7-LD 743e convection'
        end select
        if(.not.ok) return
      endif
#endif
    endif
    if(candidate%statistics%enabled.neqv.active_run%statistics%enabled) then
      call validate_output_capability(candidate%statistics%enabled,candidate%crashfix,ok,message)
      if(.not.ok) return
    endif
    if(.not.candidate%statistics%enabled) return
    requested_mean=.not.use_gpu.or.air5_output_case()
    if(statistics_active.and.requested_mean) then
      ok=.false.;message='formal and CPU legacy statistics need separate transactions'
      return
    endif
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    if(use_gpu.and..not.requested_mean) then
      ok=compact_statistics_supported()
      if(.not.ok) message='legacy statistics unavailable for this case/backend'
    endif
#endif
  end subroutine

  subroutine refresh_output_mean_statistics()
#if (defined(_CUDA) || defined(ASTR_GPU_CPP)) && defined(ASTR_AIR5_CHEMISTRY)
    logical :: allocated_mean,covered
    integer(int64) :: count
    real(real64) :: window(2)
#endif
    lavg=active_run%statistics%enabled
    if(mean_path_ready.and.(registered_mean_enabled.eqv.lavg)) return
    compact_statistics=.false.
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    compact_statistics=compact_statistics_requested()
    if(compact_statistics) call initialize_compact_statistics_gpu()
#endif
    mean_statistics=lavg.and.(.not.use_gpu.or.air5_output_case())
    call check(.not.(statistics_active.and.mean_statistics),'formal and CPU legacy statistics need separate transactions')
    call check(lavg.eqv.(compact_statistics.or.mean_statistics),'legacy statistics unavailable for this case/backend')
#if (defined(_CUDA) || defined(ASTR_GPU_CPP)) && defined(ASTR_AIR5_CHEMISTRY)
    if(use_gpu.and.mean_statistics) then
#ifdef ASTR_GPU_CPP
      call slice_air5_mean_info_cpp(allocated_mean,covered,count,window)
      if(.not.allocated_mean) call initialize_air5_mean_statistics_cpp(cpp_device_context(),options%device_budget_bytes)
#else
      call slice_air5_mean_info_gpu(allocated_mean,covered,count,window)
      if(.not.allocated_mean) call initialize_air5_mean_statistics_gpu(options%device_budget_bytes)
#endif
    endif
#endif
    contract(8)=merge(1_int64,0_int64,statistics_active)+merge(2_int64,0_int64,compact_statistics)+ &
      merge(4_int64,0_int64,mean_statistics)
    if(.not.options%checkpoint_statistics) contract(8)=ibset(contract(8),3)
    contract(8)=ibset(contract(8),4) ! Complete-step loop counter uses int64.
    registered_mean_enabled=lavg
    mean_path_ready=.true.
  end subroutine

  subroutine write_scheduled_device_mean_statistics(dt_used)
    real(real_kind),intent(in) :: dt_used
    type(checkpoint_state_identity) :: identity
    character(128) :: path
    identity=checkpoint_state_identity(int(nstep,int64),time,dt_used,deltat)
    write(path,'(A,I0.12,A)') 'outdat/statistics.step',nstep,'.h5'
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    if(compact_statistics) then
      call complete_compact_statistics_file(trim(path),.true.,identity,state_host_budget(), &
        allow_repartition=curve_repartition_case())
      return
    endif
#endif
    if(mean_statistics) call mean_statistics_file(trim(path),.true.,identity,state_host_budget())
  end subroutine

  subroutine begin_output_runtime(counter,rkfirst_pending)
    integer(int64),intent(inout) :: counter
    logical,intent(inout) :: rkfirst_pending
    character(1024) :: path,source
    character(256) :: value,root_probe
    integer :: status,ierr,i,source_bytes
    integer(int64) :: state_header(13)
    logical :: ok
    type(checkpoint_state_identity) :: identity
    integer(c_int) :: reuse,status_reuse
    if (.not.enabled) return
    call refresh_output_mean_statistics()
    call begin_output_insitu()
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
    if(use_gpu.and.lcomb) call configure_air5_conservation_cpp(cpp_device_context(),conservation_statistics, &
      options%device_budget_bytes-air5_mean_statistics_cpp_device_bytes())
#elif defined(_CUDA) && defined(ASTR_AIR5_CHEMISTRY)
    if(use_gpu.and.air5_output_case()) then
      call configure_air5_checkpoint_conservation_gpu( &
        options%device_budget_bytes-air5_mean_statistics_device_bytes(),ok)
      call check(ok,'AIR5 conservation diagnostic device budget/allocation')
    endif
#endif
    source=case_input_path
    contract=0
    ! Separate revisions for post-shared geometry/top halos and critical history.
    if(.not.lcomb.and.numq==5) contract(7)=ibset(ibset(contract(7),3),4)
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
    ! The complete AIR5 file layout is shared, but exact trajectories are backend-local.
    if(use_gpu.and.air5_output_case()) contract(7)=ibset(contract(7),6)
#endif
    contract(1:6)=[int(feqchkpt,int64),int(feqwsequ,int64),int(feqslice,int64), &
      int(feqlist,int64),int(feqavg,int64),int(merge(1,0,use_gpu),int64)]
    contract(8)=merge(1_int64,0_int64,statistics_active)+merge(2_int64,0_int64,compact_statistics)+ &
      merge(4_int64,0_int64,mean_statistics)
    if(.not.options%checkpoint_statistics) contract(8)=ibset(contract(8),3)
    contract(8)=ibset(contract(8),4)
    ! Only exact checkpoint consumers require the validated FP64/sync contract.
    if(options%checkpoint%enabled.or.len_trim(options%restore_directory)>0) then
    do i=1,3
      value=''
      select case(i)
      case(1)
        call get_case_option('gpu_precision_mode',value,status=status)
#ifdef ASTR_REAL32
        call check(status==1.or.trim(value)==''.or.trim(value)=='fp64'.or.trim(value)=='mixed_workspace', &
          'invalid legacy GPU precision selection for native FP32 restart')
#else
#ifdef ASTR_GPU_CPP
        if(use_gpu.and.trim(value)=='mixed_workspace') then
          call get_case_option('gpu_mixed_candidate',value,status=status)
          call check(status==0.and.trim(value)=='viscous_flux', &
            'C++ mixed restart currently supports the viscous_flux candidate')
          ! Bit 2 identifies FP32 stored viscous flux, not the FP64 state type.
          contract(7)=ibset(contract(7),2)
        else
          call check(status==1.or.trim(value)==''.or.trim(value)=='fp64','new restart requires FP64')
        endif
#else
        call check(status==1.or.trim(value)==''.or.trim(value)=='fp64','new restart requires FP64')
#endif
#endif
      case(2)
        call get_environment_variable('ASTR_GPU_SYNC_MODE',value,status=status)
#ifdef ASTR_GPU_CPP
        if(use_gpu) then
          call check(status==1.or.trim(value)==''.or.trim(value)=='explicit'.or.trim(value)=='dependency', &
            'C++ restart sync mode must be dependency or explicit')
        else
#endif
        call check(status==1.or.trim(value)==''.or.trim(value)=='explicit','new restart first gate requires explicit sync')
#ifdef ASTR_GPU_CPP
        endif
#endif
      case(3)
        call get_environment_variable('ASTR_GPU_FILTER_WORKSPACE',value,status=status)
        contract(7)=ior(contract(7),merge(1_int64,0_int64,trim(value)=='full'))
        value=''
        call get_case_option('gpu_mp_positivity',value,status=status)
        if(trim(value)=='flux') then
          ! Bit5 identifies the roundoff-interior budget; bit1 remains the mode.
          contract(7)=ibset(ibset(contract(7),1),5)
        endif
        if(global_compact_enabled()) contract(7)=ibclr(contract(7),0)
      end select
    enddo
    endif
    if(options%checkpoint%enabled) then
      call configure_schedule(checkpoint_schedule,trim(options%checkpoint%mode), &
        options%checkpoint%interval_steps,options%checkpoint%interval_time, &
        schedule_origin_step,schedule_origin_time,options%checkpoint%initial_frame,.false.,ok)
      call check(ok,'invalid checkpoint schedule')
    endif
    if (len_trim(options%restore_directory)>0) then
      path=trim(options%restore_directory)
      call validate_checkpoint_bundle(trim(path),MPI_COMM_WORLD,ok)
      call check(ok,'invalid new checkpoint bundle')
      call checkpoint_state_header(trim(path)//'/state.h5',state_header,comm=MPI_COMM_WORLD,producer_bytes=source_bytes)
      precision_changed=source_bytes/=real_bytes
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(lcomb) call check(.not.precision_changed,'fixed single-temperature restart requires FP64')
#endif
      call check(.not.air5_output_case().or..not.precision_changed, &
        'AIR5 complete-state restart requires the same numerical precision')
      call check(.not.options%exact_restart.or..not.precision_changed, &
        'exact restore numerical precision mismatch; select exact_restart=f')
      call control_file(trim(path)//'/control.bin',.false.,counter,rkfirst_pending,identity,source_bytes)
      lcracon=active_run%crashfix
      call refresh_output_mean_statistics()
      call archive_control_file(trim(path)//'/archives.bin',.false.,identity,source_bytes)
      call output_render_file(trim(path)//'/insitu_control.bin',.false.,identity,state_host_budget(), &
        options%restart_output=='override',source_bytes)
#ifdef ASTR_AIR5_CHEMISTRY
      if(air5_output_case()) call air5_contract_file(trim(path)//'/air5_config.bin',.false.)
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
      if(air5_conservation_checkpoint()) call conservation_file(trim(path)//'/air5_conservation.bin',.false.,identity)
#endif
#endif
      call flow_file(trim(path)//'/state.h5',.false.,identity)
      value=''
      call get_environment_variable('ASTR_CHECKPOINT_TEST_RESTORE_PROBE',value,status=status)
      call check(status==0.or.status==1,'restore probe option is truncated')
      root_probe=value
      call MPI_Bcast(root_probe,len(root_probe),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.value==root_probe,'restore probe option differs between ranks')
      if(len_trim(value)>0) then
        call check(trim(value)=='1','restore probe option must be 1')
        ! The normal restart capability and state-format checks already govern this read/write pair.
        ! Test-only reserialization of the actual host/device state before any RK stage.
        call flow_file('outdat/restore_probe.h5',.true.,identity)
        restore_probe_pending=.true.
      endif
      if(dynamic_output_case()) call inflow_file(trim(path)//'/inflow.h5',.false.,identity)
      call check(identity%step<=huge(nstep),'restored step exceeds solver integer range')
      if(options%checkpoint_statistics.and.restored_statistics_saved.and..not.precision_changed.and. &
        mean_history_available.and.restored_mean_path==iand(contract(8),6_int64).and. &
        .not.operator_statistics_new_window.and. &
        (options%exact_restart.or..not.air5_output_case())) then
      if(statistics_active) call output_statistics_file(trim(path)//'/statistics.h5',.false., &
        identity,state_host_budget(),allow_repartition=repartitioning)
      if(mean_statistics) call mean_statistics_file(trim(path)//'/statistics.h5',.false., &
        identity,state_host_budget())
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
      if(compact_statistics) call complete_compact_statistics_file(trim(path)//'/statistics.h5',.false., &
        identity,state_host_budget(),allow_repartition=curve_repartition_case())
#endif
      else
        nsamples=0
        call reset_mean_statistics_history()
        call restart_output_statistics(identity%step,identity%time,source_bytes,state_header(10))
      endif
      if(operator_statistics_new_window.and.mpirank==0) write(*,'(a,i0,a,es24.16)') &
        'ASTR_KEEP_RESTART statistics_new_segment_step=',identity%step,' time=',identity%time
      if(air5_output_case().and..not.options%exact_restart.and.mpirank==0) write(*,'(a)') &
        'ASTR_AIR5_RESTART non-exact; complete chemical state retained; timestep and statistics start new histories'
      if(precision_changed.and.mpirank==0) write(*,'(a,i0,a,i0,a,i0,a,es24.16)') &
        'ASTR_OUTPUT_PRECISION_SWITCH source_bits=',8*source_bytes,' target_bits=',8*real_bytes, &
        ' non-exact; statistics_new_segment_step=',identity%step,' time=',identity%time
      nstep=identity%step
      time=identity%time
      deltat=identity%dt_next
      initial_dt_used=identity%dt_used
    endif
    identity=checkpoint_state_identity(int(nstep,int64),time,initial_dt_used,deltat)
    if(archives_enabled().or.options%checkpoint%enabled) then
      status_reuse=0; reuse=0
      if(mpirank==0) status_reuse=reuse_run(trim(options%directory)//c_null_char, &
        trim(options%restore_directory)//c_null_char,reuse)
      call MPI_Bcast(reuse,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.status_reuse==0,'existing output root requires its own validated restore source')
    endif
    if(archives_enabled()) then
      if(len_trim(options%restore_directory)==0) then
        ! Cold automatic runs obtain their first real dt after this preparation.
        cold_archives_pending=.true.
      elseif(precision_changed) then
        call begin_archives(identity,reuse==1,source_bytes,state_header(10))
      else
        call begin_archives(identity,reuse==1)
      endif
    endif
#if (defined(_CUDA) || defined(ASTR_GPU_CPP)) && defined(ASTR_AIR5_CHEMISTRY)
    if(conservation_statistics) then
      if(air5_output_case()) then
        write(value,'("air5_conservation_from_step",i0.12,".dat")') identity%step
        call begin_air5_conservation_file(trim(options%directory)//'/'//trim(value),ok)
      else
        call begin_air5_conservation_file('air5_c4_conservation.dat',ok)
      endif
      call check(ok,'cannot create exclusive AIR5 conservation diagnostic segment')
    endif
#endif
    if (.not.options%checkpoint%enabled) return
    if(reuse==1) return
    ! The caller prepares the output root; exclusive subdirectories prevent reuse.
    call create_batch(trim(options%directory)//'/resources',MPI_COMM_WORLD,ok)
    call check(ok,'cannot create new run resources directory')
    call create_batch(trim(options%directory)//'/checkpoints',MPI_COMM_WORLD,ok)
    call check(ok,'cannot create new run checkpoints directory')
    if(options%exact_restart.or.air5_output_case()) &
      call write_geometry_resource(trim(options%directory)//'/resources/geometry.h5')
    if (mpirank==0) call copy_batch_file(trim(source),trim(options%directory)//'/resources/input.txt',ok)
    call check(ok,'cannot freeze primary input resource')
    if(standalone_grid_resource_case()) &
      call freeze_static_resource('grid.h5',trim(gridfile))
    if(trim(flowtype)=='bl') then
      call freeze_static_resource(trim(profile_grid_resource_name()),trim(profile_grid_resource_source()))
      call freeze_static_resource('inlet.prof','datin/inlet.prof')
      if(wall_blowing_legacy_random.or.profile_wall_file) &
        call freeze_static_resource('wallbs.dat','datin/wallbs.dat')
      if(profile_wall_phase_file) call freeze_static_resource('wallbs_phase.dat','datin/wallbs_phase.dat')
      if(dynamic_output_case()) call freeze_inflow_resources()
    endif
    if(air5_c17_output_case().and.wall_blowing_legacy_random) &
      call freeze_static_resource('wallbs.dat',trim(wall_source_path('datin/wallbs.dat')))
    if(air5_output_case()) then
      block
        character(64),allocatable :: names(:)
        names=air5_checkpoint_resources()
        do i=1,size(names)
          call freeze_static_resource(trim(names(i)),'datin/'//trim(names(i)))
        enddo
      end block
    endif
    if(ninit>=1.and.ninit<=3) then
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(.not.lcomb) call freeze_static_resource(initial_source_name(ninit),trim(initial_source_path(ninit)))
#else
      call freeze_static_resource(initial_source_name(ninit),trim(initial_source_path(ninit)))
#endif
    endif
    if(flowtype=='hit'.and.ninit==0) &
      call freeze_static_resource('velocity.h5',trim(output_resource_path('velocity.h5','datin/velocity.h5')))
  end subroutine

  subroutine mean_statistics_file(path,writing,identity,budget)
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    type(checkpoint_state_identity),intent(inout) :: identity
    integer(int64),intent(in) :: budget
#if defined(ASTR_GPU_CPP) && defined(ASTR_AIR5_CHEMISTRY)
    if(use_gpu.and.air5_output_case()) then
      call complete_air5_mean_statistics_cpp_file(path,writing,identity,budget,allow_repartition=air5_repartition_case(), &
        repartition_axes=registered_repartition_axes())
      return
    endif
#endif
#if defined(_CUDA) && defined(ASTR_AIR5_CHEMISTRY)
    if(use_gpu.and.air5_output_case()) then
      call complete_air5_mean_statistics_file(path,writing,identity,budget,allow_repartition=air5_repartition_case(), &
        repartition_axes=registered_repartition_axes())
      return
    endif
#endif
    call complete_mean_statistics_file(path,writing,identity,budget, &
      allow_repartition=channel_repartition_case().or.curve_repartition_case().or.air5_repartition_case(), &
      repartition_axes=registered_repartition_axes())
  end subroutine

  subroutine freeze_inflow_resources()
    integer :: i,found,unit,err,closed
    logical :: ok
    character(1400) :: root,path
    root='inflow'
    if(len_trim(options%restore_directory)>0) root=trim(options%restore_directory)//'/../../resources'
    do i=1,inflow_count
      path=inflow_source_path(i-1)
      call freeze_static_resource(inflow_source_name(i-1),trim(path))
    enddo
    ok=.true.
    if(mpirank==0) then
      call discover_inflow_sources(trim(root),found,ok)
      ok=ok.and.found==inflow_count
      if(ok) then
        path=trim(options%directory)//'/resources/inflow_index.bin'
        open(newunit=unit,file=trim(path),status='new',access='stream',form='unformatted', &
          convert='little_endian',action='write',iostat=err)
        ok=err==0
        if(ok) then
          write(unit,iostat=err) 'ASTRIF02',inflow_count
          close(unit,iostat=closed)
          ok=err==0.and.closed==0
        endif
      endif
    endif
    call check(ok,'cannot freeze dynamic inflow sequence')
    call set_inflow_resource_root(trim(options%directory)//'/resources',inflow_count)
  end subroutine

  subroutine inflow_file(path,writing,identity)
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    type(checkpoint_state_identity),intent(inout) :: identity
    type(checkpoint_state_identity) :: expected
    expected=identity
#ifdef ASTR_GPU_CPP
    if(use_gpu) then
      call complete_inflow_cpp_file(path,writing,identity,state_host_budget(), &
        allow_repartition=curve_repartition_case())
    else
#endif
#ifdef _CUDA
    if(use_gpu) then
      call complete_inflow_gpu_file(path,writing,identity,state_host_budget(), &
        allow_repartition=curve_repartition_case())
    else
#endif
      call complete_inflow_cpu_file(path,writing,identity,state_host_budget(), &
        allow_repartition=curve_repartition_case())
#ifdef _CUDA
    endif
#endif
#ifdef ASTR_GPU_CPP
    endif
#endif
    call check(irk/=0.or.ninflowslice<inflow_count,'dynamic inflow cache cursor outside frozen sources')
    call check(identity%step==expected%step.and.identity%time==expected%time.and. &
      identity%dt_used==expected%dt_used.and.identity%dt_next==expected%dt_next,'inflow/control clock mismatch')
  end subroutine

  subroutine complete_restored_output_probe(counter,pending)
    integer(int64),intent(inout) :: counter
    logical,intent(inout) :: pending
    type(checkpoint_state_identity) :: identity
    if(.not.restore_probe_pending) return
    identity=checkpoint_state_identity(nstep,time,initial_dt_used,deltat)
    call control_file('outdat/restore_control_probe.bin',.true.,counter,pending,identity)
    if(statistics_active) call output_statistics_file('outdat/restore_statistics_probe.h5',.true., &
      identity,state_host_budget())
    if(mean_statistics) call mean_statistics_file('outdat/restore_statistics_probe.h5',.true., &
      identity,state_host_budget())
#if (defined(_CUDA) || defined(ASTR_GPU_CPP)) && defined(ASTR_AIR5_CHEMISTRY)
    if(conservation_statistics) call conservation_file('outdat/restore_conservation_probe.bin',.true.,identity)
#endif
    restore_probe_pending=.false.
  end subroutine

  subroutine freeze_static_resource(name,fallback)
    character(*),intent(in) :: name,fallback
    character(1200) :: path
    logical :: ok
    path=output_resource_path(name,fallback)
    ok=.true.
    if(mpirank==0) then
      call copy_batch_file(trim(path),trim(options%directory)//'/resources/'//name,ok)
    endif
    call check(ok,'cannot copy static resource '//name)
  end subroutine

  subroutine initial_output_runtime(counter,pending)
    integer(int64),intent(inout) :: counter
    logical,intent(inout) :: pending
    type(checkpoint_state_identity) :: identity
    if(.not.enabled) return
    if(cold_archives_pending) then
      identity=checkpoint_state_identity(int(nstep,int64),time,initial_dt_used,deltat)
      call begin_archives(identity,.false.)
      cold_archives_pending=.false.
    endif
    call completed_output_runtime(initial_dt_used,counter,pending,initial=.true.)
  end subroutine

  subroutine flow_file(path,writing,identity)
    use fludyna, only: updatefvar
    use parallel, only: qswap,reconcile_crashfix_history
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    type(checkpoint_state_identity),intent(inout) :: identity
    type(checkpoint_state_identity) :: expected
    real(real_kind),allocatable :: buffer(:,:,:,:)
    integer(int64) :: header(13),remaining,write_buffer_bytes
    logical :: matched,lean
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    integer(int64) :: metadata(single_temperature_metadata_size),manifest(single_temperature_metadata_size)
    if(lcomb) then
      expected=identity
      call single_temperature_checkpoint_metadata(manifest)
      metadata=manifest
      if(.not.writing) then
        call checkpoint_state_header(path,header,comm=MPI_COMM_WORLD)
        call check(header(13)==checkpoint_single_temperature_role,'fixed single-temperature checkpoint state role')
        call checkpoint_state_header(path,header,metadata=metadata,comm=MPI_COMM_WORLD)
        call check(all(metadata(single_temperature_metadata_size-3:single_temperature_metadata_size-2)== &
          manifest(single_temperature_metadata_size-3:single_temperature_metadata_size-2)), &
          'fixed single-temperature ODE tolerances do not match')
        call check(metadata(single_temperature_metadata_size-1)==manifest(single_temperature_metadata_size-1), &
          'fixed single-temperature local activity threshold does not match')
        call check(metadata(single_temperature_metadata_size)==manifest(single_temperature_metadata_size), &
          'fixed single-temperature Soret setting does not match')
        call check(all(metadata==manifest), &
          'fixed single-temperature mechanism, executable, grid or boundary targets do not match')
      else
        call cpp_export_host_state(.false.)
      endif
      call allocate_checkpoint_buffer([im,jm,km],0,numq,state_host_budget(),buffer,remaining,MPI_COMM_WORLD)
      if(writing) buffer=q(0:im,0:jm,0:km,:)
      write_buffer_bytes=merge(options%buffer_bytes,0_int64,writing)
      call checkpoint_state_transfer(path,writing,.false.,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],0, &
        buffer,identity,remaining,MPI_COMM_WORLD,role=checkpoint_single_temperature_role,metadata=metadata, &
        restored_exact=matched,physical_only=.true.,write_buffer_bytes=write_buffer_bytes)
      if(.not.writing) then
        call check(matched,'fixed single temperature requires the saved MPI topology')
        call check(identity%step==expected%step.and.identity%time==expected%time.and. &
          identity%dt_used==expected%dt_used.and.identity%dt_next==expected%dt_next,'flow/control clock mismatch')
        q=0._real_kind
        q(0:im,0:jm,0:km,:)=buffer
        call cpp_import_host_state()
      endif
      return
    endif
#endif
    expected=identity
    lean=.not.options%exact_restart
    write_buffer_bytes=merge(options%buffer_bytes,0_int64,writing)
    if(.not.writing) then
      call checkpoint_state_header(path,header,comm=MPI_COMM_WORLD)
      if(options%exact_restart) call check(header(13)/=11, &
        'exact_restart=t cannot restore a non-exact checkpoint')
      lean=header(13)==11
    endif
#ifdef ASTR_GPU_CPP
    if(use_gpu.and.writing) call cpp_export_host_state(.not.lean)
#endif
#ifdef ASTR_AIR5_CHEMISTRY
    if(air5_output_case()) then
#ifdef _CUDA
      if(use_gpu) then
        call checkpoint_air5_gpu(path,writing,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm, &
          identity,state_host_budget(),MPI_COMM_WORLD,allow_repartition=air5_repartition_case(),restored_exact=matched, &
          refresh_halos=refresh_checkpoint_halos,repartition_axes=registered_repartition_axes(), &
          write_buffer_bytes=write_buffer_bytes)
      else
#endif
        call checkpoint_air5_state(path,writing,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm, &
          q,air5_carry,air5_compensated,rho,vel,prs,tmp,tve,spc,identity,state_host_budget(),MPI_COMM_WORLD, &
          allow_repartition=air5_repartition_case(),restored_exact=matched,refresh_halos=refresh_checkpoint_halos, &
          repartition_axes=registered_repartition_axes(),step_history=air5_step_history,write_buffer_bytes=write_buffer_bytes)
#ifdef _CUDA
      endif
#endif
    else
#endif
#ifdef _CUDA
    if (use_gpu) then
      if(lean) then
      call checkpoint_lean_perfect_gas_gpu(path,writing,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km], &
        identity,state_host_budget(),options%device_budget_bytes,MPI_COMM_WORLD, &
        registered_repartition_case(),matched,registered_repartition_axes(),write_buffer_bytes=write_buffer_bytes)
      else
      call checkpoint_perfect_gas_gpu(path,writing,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm, &
        identity,state_host_budget(),MPI_COMM_WORLD,allow_repartition=registered_repartition_case(),restored_exact=matched, &
        refresh_halos=refresh_checkpoint_halos,repartition_axes=registered_repartition_axes(),exact=options%exact_restart, &
        write_buffer_bytes=write_buffer_bytes)
      if(.not.writing.and..not.options%exact_restart) call rebuild_checkpoint_primitives_gpu()
      endif
      call checkpoint_crashfix_gpu(path,writing,state_host_budget(),options%device_budget_bytes,MPI_COMM_WORLD,matched, &
        allow_inexact=.not.options%exact_restart)
      if(.not.writing) then
        block
          use commarray_gpu, only: crinod_d
          if(allocated(crinod_d)) call reconcile_crashfix_history_gpu()
        end block
      endif
    else
#endif
      if(lean) then
        call allocate_checkpoint_buffer([im,jm,km],0,5,state_host_budget(),buffer,remaining,MPI_COMM_WORLD)
        buffer=0.e0_real_kind
        if(writing) buffer=q(0:im,0:jm,0:km,:)
        call checkpoint_state_transfer(path,writing,.false.,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],0, &
          buffer,identity,remaining,MPI_COMM_WORLD,role=11,allow_repartition=registered_repartition_case(), &
          restored_exact=matched,repartition_axes=registered_repartition_axes(),physical_only=.true., &
          write_buffer_bytes=write_buffer_bytes)
        if(.not.writing) then
          q=0.e0_real_kind
          q(0:im,0:jm,0:km,:)=buffer
        endif
        deallocate(buffer)
      else
        call checkpoint_perfect_gas_state(path,writing,[ia,ja,ka]+1,[ig0,jg0,kg0],[im,jm,km],hm, &
        q,rho,vel,prs,tmp,identity,state_host_budget(),MPI_COMM_WORLD, &
        allow_repartition=registered_repartition_case(),restored_exact=matched,refresh_halos=refresh_checkpoint_halos, &
        repartition_axes=registered_repartition_axes(),exact=options%exact_restart,write_buffer_bytes=write_buffer_bytes)
      endif
      if(.not.writing.and..not.options%exact_restart) then
        call updatefvar()
        call qswap()
      endif
      call checkpoint_crashfix_state(path,writing,crinod,lcracon,state_host_budget(),MPI_COMM_WORLD,matched, &
        allow_inexact=.not.options%exact_restart)
      if(.not.writing.and..not.lcomb.and.numq==5) call reconcile_crashfix_history(crinod)
#ifdef _CUDA
    endif
#endif
#ifdef ASTR_AIR5_CHEMISTRY
    endif
#endif
    if (.not.writing) then
#ifdef ASTR_GPU_CPP
      if(use_gpu) call cpp_import_host_state()
#endif
      repartitioning=.not.matched
      call check(identity%step==expected%step.and.identity%time==expected%time.and. &
        identity%dt_used==expected%dt_used.and.identity%dt_next==expected%dt_next,'flow/control clock mismatch')
      if(repartitioning.and.mpirank==0) write(*,'(3a)') 'ASTR_OUTPUT_REPARTITION ',trim(flowtype), &
        ' physical-node restore; communication halos rebuilt'
    endif
  end subroutine

#ifdef ASTR_AIR5_CHEMISTRY
  subroutine canonical_air5_modes(values)
    character(128),intent(inout) :: values(10)
    character(128),parameter :: defaults(10)=[character(128) :: &
      'coupled','full_state','full_state','off','prescribed','', &
      'off','baseline','off','off']
    integer :: i
    do i=1,10
      values(i)=trim(adjustl(values(i)))
      if(len_trim(values(i))==0) values(i)=defaults(i)
    enddo
    ! The parsed relaxation rate is compared bitwise in the separate top contract.
    values(6)='inactive'
    if(values(5)=='characteristic') values(6)='top-contract'
    select case(trim(values(10)))
    case('1','t','T','true','TRUE','yes','YES','on','ON')
      values(10)='on'
    case('0','f','F','false','FALSE','no','NO','off','OFF')
      values(10)='off'
    end select
  end subroutine

  subroutine air5_contract_file(path,writing)
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    character(40),parameter :: names(10)=[character(40) :: &
      'source_mode','convection_limiter','diffusion_limiter', &
      'compensation','top_mode','top_tau', &
      'ASTR_AIR5_PRIMITIVE_REUSE','ASTR_AIR5_CHEMISTRY_REDUCTIONS', &
      'ASTR_AIR5_FILTER_VALIDATION','ASTR_AIR5_C4_CONSERVATION']
    character(128) :: values(10),root_values(10),saved_values(10)
    character(128) :: source_evaluation,root_source_evaluation,saved_source_evaluation
    character(8) :: magic,expected_magic,filter_magic
    real(real_kind) :: top(40)
    integer(int64) :: bits(40),root_bits(40),saved_bits(40),legacy_crc(4)
    integer(int64) :: integration_control(2),saved_integration_control(2)
    integer(int64) :: filter_control(5),saved_filter_control(5)
    integer(int64) :: saved_activity_version,saved_local_version
    integer(int64) :: terminal_policy,saved_terminal_policy
    real(real64) :: saved_activity_threshold,ode(3),saved_ode(3),saved_local_activity(2),backflow_mach,saved_backflow_mach
    logical :: filter_seen,activity_seen,ode_seen,ode_override,local_seen,terminal_seen,write_terminal
    integer :: i,status,unit,err,closed,ierr,count
    count=air5_resource_count()
    terminal_policy=merge(1_int64,0_int64,air5_terminal_projection)
    write_terminal=.false.
    backflow_mach=0.0_real64
#ifdef ASTR_GPU_CPP
    write_terminal=use_gpu
    if(use_gpu) backflow_mach=air5_outlet_backflow_mach
#endif
    expected_magic='ASTRA503'
    if(count==4) expected_magic='ASTRA504'
    do i=1,10
      values(i)=''
      if(i<=6) then
        call get_case_option(trim(names(i)),values(i),status=status)
      else
        call get_environment_variable(trim(names(i)),values(i),status=status)
      endif
      call check(status==0.or.status==1,'AIR5 configuration is truncated')
    enddo
    call canonical_air5_modes(values)
    source_evaluation=''
    call get_case_option('source_evaluation',source_evaluation,status=status)
    call check(status==0.or.status==1,'AIR5 source evaluation is truncated')
    source_evaluation=trim(adjustl(source_evaluation))
    if(len_trim(source_evaluation)==0) source_evaluation='joint'
    call check(source_evaluation=='joint'.or.source_evaluation=='source-only','invalid AIR5 source evaluation')
    call check(use_gpu.or.source_evaluation=='joint','AIR5 source-only evaluation is GPU-only')
    integration_control=[int(air5_tolerance_choice,int64),merge(1_int64,0_int64,air5_history_enabled)]
    ode=[air5_chemistry_rtol,air5_chemistry_atol_factor,air5_chemistry_ev_atol_factor]
    ode_override=any(ode/=air5_profile_ode)
    filter_control=0
    if(air5_conservative_filter) filter_control=int(air5_filter_identity,int64)
    call complete_air5_top_contract(top)
    bits=real_to_word(top)
    root_values=values; root_bits=bits
    call MPI_Bcast(root_values,1280,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.all(root_values==values),'AIR5 runtime modes differ between ranks')
    root_source_evaluation=source_evaluation
    call MPI_Bcast(root_source_evaluation,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.root_source_evaluation==source_evaluation, &
      'AIR5 source evaluation differs between ranks')
    call MPI_Bcast(root_bits,40,MPI_INTEGER8,0,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.all(root_bits==bits),'AIR5 top contract differs between ranks')
    err=0; closed=0
    if(writing) then
      if(mpirank==0) then
        open(newunit=unit,file=path,status='new',access='stream',form='unformatted', &
          convert='little_endian',action='write',iostat=err)
        if(err==0) then
          write(unit,iostat=err) expected_magic,values,bits,source_evaluation
          if(err==0.and.(any(integration_control/=0).or.air5_conservative_filter.or. &
            air5_activity_threshold>0.0_real64.or.ode_override.or.air5_local_activity(1)>0.0_real64.or.write_terminal)) &
            write(unit,iostat=err) integration_control
          if(err==0.and.air5_conservative_filter) write(unit,iostat=err) 'ASTRF001',filter_control
          if(err==0.and.air5_activity_threshold>0.0_real64) write(unit,iostat=err) &
            'ASTRACT1',int(air5_activity_algorithm_version,int64),air5_activity_threshold
          if(err==0.and.ode_override) write(unit,iostat=err) 'ASTROTOL',ode
          if(err==0.and.air5_local_activity(1)>0.0_real64) write(unit,iostat=err) &
            'ASTRACT2',int(air5_local_activity_version,int64),air5_local_activity
          if(err==0.and.write_terminal) write(unit,iostat=err) 'ASTRPOS1',terminal_policy
          if(err==0.and.backflow_mach>1.0_real64) write(unit,iostat=err) 'ASTRBKF1',backflow_mach
          close(unit,iostat=closed)
        endif
      endif
      call check(err==0.and.closed==0,'write AIR5 configuration')
    else
      open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
        convert='little_endian',action='read',iostat=err)
      call check(err==0,'open AIR5 configuration')
      read(unit,iostat=err) magic,saved_values,saved_bits
      if(err==0.and.(magic=='ASTRA501'.or.magic=='ASTRA502')) read(unit,iostat=err) legacy_crc(:count)
      call check(err==0,'AIR5 configuration size/tail')
      ! Batches predating the appended field used the joint evaluator exclusively.
      saved_source_evaluation='joint'
      if(.not.checkpoint_stream_at_end(unit)) read(unit,iostat=err) saved_source_evaluation
      call check(err==0,'AIR5 configuration size/tail')
      ! No numeric extension means baseline tolerance with history disabled.
      saved_integration_control=0
      if(.not.checkpoint_stream_at_end(unit)) read(unit,iostat=err) saved_integration_control
      call check(err==0,'AIR5 configuration size/tail')
      saved_filter_control=0
      saved_activity_version=air5_activity_algorithm_version
      saved_activity_threshold=0.0_real64
      saved_ode=air5_profile_ode
      saved_local_version=air5_local_activity_version
      saved_local_activity=0.0_real64
      saved_terminal_policy=0_int64;terminal_seen=.false.
      saved_backflow_mach=0.0_real64
      filter_seen=.false.; activity_seen=.false.; ode_seen=.false.; local_seen=.false.
      do while(.not.checkpoint_stream_at_end(unit))
        read(unit,iostat=err) filter_magic
        call check(err==0,'AIR5 configuration size/tail')
        select case(filter_magic)
        case('ASTRF001')
          call check(.not.filter_seen,'duplicate AIR5 filter control')
          read(unit,iostat=err) saved_filter_control
          call check(err==0,'AIR5 filter control version/size')
          call check(all(saved_filter_control==int(air5_filter_identity,int64)),'AIR5 filter control contract mismatch')
          filter_seen=.true.
        case('ASTRACT1')
          call check(.not.activity_seen,'duplicate AIR5 activity control')
          read(unit,iostat=err) saved_activity_version,saved_activity_threshold
          call check(err==0,'AIR5 activity control version/size')
          activity_seen=.true.
        case('ASTROTOL')
          call check(.not.ode_seen,'duplicate AIR5 ODE tolerances')
          read(unit,iostat=err) saved_ode
          call check(err==0,'AIR5 ODE tolerance control size')
          ode_seen=.true.
        case('ASTRACT2')
          call check(.not.local_seen,'duplicate AIR5 local activity control')
          read(unit,iostat=err) saved_local_version,saved_local_activity
          call check(err==0,'AIR5 local activity control size')
          local_seen=.true.
        case('ASTRPOS1')
          call check(.not.terminal_seen,'duplicate AIR5 ROS-2 terminal policy')
          read(unit,iostat=err) saved_terminal_policy
          call check(err==0,'AIR5 ROS-2 terminal policy size')
          terminal_seen=.true.
        case('ASTRBKF1')
          call check(saved_backflow_mach==0.0_real64,'duplicate AIR5 outlet backflow reference')
          read(unit,iostat=err) saved_backflow_mach
          call check(err==0,'AIR5 outlet backflow reference size')
        case default
          call check(.false.,'AIR5 configuration unknown numerical tail')
        end select
      enddo
      call check(err==0.and.checkpoint_stream_at_end(unit),'AIR5 configuration size/tail')
      close(unit,iostat=closed)
      call check(err==0.and.closed==0,'read AIR5 configuration')
      call canonical_air5_modes(saved_values)
      call check(saved_source_evaluation==source_evaluation,'AIR5 source evaluation contract mismatch')
      if(write_terminal.and.options%exact_restart.and..not.terminal_seen) &
        call check(air5_terminal_policy_explicit.and.terminal_policy==0_int64, &
          'exact AIR5 checkpoint without a terminal policy requires explicit ros2_terminal_policy=reject-only')
      call check(saved_terminal_policy==terminal_policy,'AIR5 ROS-2 terminal policy contract mismatch')
      call check(saved_backflow_mach==backflow_mach,'AIR5 outlet backflow Mach contract mismatch')
      call check(all(saved_integration_control==integration_control),'AIR5 integration control contract mismatch')
      call check(all(saved_ode==ode),'AIR5 ODE tolerances do not match')
      call check(all(saved_filter_control==filter_control),'AIR5 filter control contract mismatch')
      call check(saved_activity_version==air5_activity_algorithm_version,'AIR5 activity algorithm version mismatch')
      call check(ieee_is_finite(saved_activity_threshold),'AIR5 activity threshold is nonfinite')
      call check(saved_activity_threshold==air5_activity_threshold,'AIR5 activity control contract mismatch')
      call check(saved_local_version==air5_local_activity_version.and.all(saved_local_activity==air5_local_activity), &
        'AIR5 local activity control contract mismatch')
      call check((magic==expected_magic.or.(count==3.and.magic=='ASTRA501').or. &
        (count==4.and.magic=='ASTRA502')).and.all(saved_values==values).and.all(saved_bits==bits), &
        'AIR5 source/limiter/compensation/top contract mismatch')
    endif
  end subroutine

#if defined(_CUDA) || defined(ASTR_GPU_CPP)
  subroutine conservation_file(path,writing,identity)
    use ieee_arithmetic, only: ieee_is_finite
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    type(checkpoint_state_identity),intent(in) :: identity
    integer(int64) :: metadata(5),root_metadata(5),bits(11),root_bits(11),step,file_bytes
    real(real_kind) :: baseline(11),clock(3)
    character(8) :: magic
    integer :: unit,err,closed,ierr
    call check(state_host_budget()>=512,'AIR5 conservation scalar state budget')
    call air5_conservation_state(metadata,baseline)
    call check(metadata(1)==merge(1_int64,0_int64,conservation_statistics), &
      'AIR5 conservation activation differs from output configuration')
    if(writing) then
      root_metadata=metadata; bits=real_to_word(baseline); root_bits=bits
      call MPI_Bcast(root_metadata,5,MPI_INTEGER8,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.all(metadata==root_metadata),'AIR5 conservation history differs between ranks')
      call MPI_Bcast(root_bits,11,MPI_INTEGER8,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.all(bits==root_bits),'AIR5 conservation baseline differs between ranks')
    else
      open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
        convert='little_endian',action='read',iostat=err)
      call check(err==0,'missing AIR5 conservation state')
      inquire(unit=unit,size=file_bytes,iostat=err)
      call check(err==0.and.file_bytes==168,'AIR5 conservation state size')
      read(unit,iostat=err) magic,step,clock,metadata,baseline
      call check(err==0.and.magic=='ASTRA5C1'.and.step==identity%step.and. &
        all(clock==[identity%time,identity%dt_used,identity%dt_next]),'AIR5 conservation state clock/version')
      call check(checkpoint_stream_at_end(unit),'AIR5 conservation state tail')
      close(unit,iostat=closed)
      call check(closed==0,'AIR5 conservation state close')
    endif
    call check(metadata(1)==merge(1_int64,0_int64,conservation_statistics).and. &
      metadata(2)>=0.and.metadata(2)<=metadata(1).and.all(ieee_is_finite(baseline)), &
      'AIR5 conservation activation/nonfinite baseline')
    if(metadata(2)==1) then
      call check(metadata(3)>=0.and.metadata(3)<identity%step.and.metadata(4)==identity%step.and. &
        metadata(5)==metadata(4)-metadata(3),'AIR5 conservation sample identity')
    else
      call check(all(metadata(3:)==0).and.all(baseline==0).and. &
        (.not.conservation_statistics.or.identity%step==0),'AIR5 conservation empty history')
    endif
    if(writing) then
      err=0; closed=0
      if(mpirank==0) then
        open(newunit=unit,file=path,status='new',access='stream',form='unformatted', &
          convert='little_endian',action='write',iostat=err)
        if(err==0) then
          write(unit,iostat=err) 'ASTRA5C1',identity%step,[identity%time,identity%dt_used,identity%dt_next],metadata,baseline
          close(unit,iostat=closed)
        endif
      endif
      call check(err==0.and.closed==0,'write AIR5 conservation state')
    else
      call restore_air5_conservation_state(metadata,baseline)
    endif
  end subroutine
#endif
#endif

  subroutine write_geometry_resource(path)
    character(*),intent(in) :: path
    real(real_kind),allocatable :: buffer(:,:,:,:)
    integer(int64) :: remaining
    integer :: a,b,m
    type(checkpoint_state_identity) :: identity
    identity=checkpoint_state_identity(0_int64,0.0_real_kind,0.0_real_kind,1.0_real_kind)
    call allocate_checkpoint_buffer([im,jm,km],hm,13,state_host_budget(),buffer,remaining,MPI_COMM_WORLD)
    do m=1,3
      call pack_geometry_field(buffer(:,:,:,m),x(:,:,:,m),.false.)
    enddo
    call pack_geometry_field(buffer(:,:,:,4),jacob,.true.)
    m=4
    do b=1,3
      do a=1,3
        m=m+1
        call pack_geometry_field(buffer(:,:,:,m),dxi(:,:,:,a,b),.true.)
      enddo
    enddo
    call checkpoint_state_transfer(path,.true.,.true.,[ia,ja,ka]+1,[ig0,jg0,kg0], &
      [im,jm,km],hm,buffer,identity,remaining,MPI_COMM_WORLD, &
      allow_repartition=registered_repartition_case(), &
      repartition_axes=registered_repartition_axes())
  end subroutine

  subroutine refresh_checkpoint_halos(buffer,cells,halo,budget,comm)
    use parallel, only: dataswap
    real(real_kind),contiguous,intent(inout) :: buffer(:,:,:,:)
    integer,intent(in) :: cells(3),halo,comm
    integer(int64),intent(in) :: budget
    integer(int64) :: face,ncomp
    call checkpoint_state_require(comm==MPI_COMM_WORLD.and.all(cells==[im,jm,km]).and.halo==hm.and. &
      registered_repartition_case().and.minval(cells)>=halo,comm,'repartition halo needs registered solver layout')
    ncomp=size(buffer,4,kind=int64)
    face=max(int(cells(1)+1,int64)*(cells(2)+1),int(cells(1)+1,int64)*(cells(3)+1), &
      int(cells(2)+1,int64)*(cells(3)+1))
    ! Four MPI face arrays plus conservative room for two assignment temporaries.
    call checkpoint_state_require(face<=budget/real_bytes/6/max(1,halo)/ncomp,comm,'repartition halo scratch budget')
    call dataswap(buffer)
  end subroutine

  subroutine geometry_defined_bounds(metric,lo,hi)
    logical,intent(in) :: metric
    integer,intent(out) :: lo(3),hi(3)
    lo=1
    hi=[im,jm,km]+2*hm+1
    if(.not.metric) return
    ! dataswap does not define metric halos outside a nonperiodic physical face.
    where(.not.[lihomo,ljhomo,lkhomo].and.[ig0,jg0,kg0]==0) lo=hm+1
    where(.not.[lihomo,ljhomo,lkhomo].and.[ig0,jg0,kg0]+[im,jm,km]==[ia,ja,ka]) hi=[im,jm,km]+hm+1
  end subroutine

  subroutine pack_geometry_field(saved,actual,metric)
    real(real_kind),intent(out) :: saved(:,:,:)
    real(real_kind),intent(in) :: actual(:,:,:)
    logical,intent(in) :: metric
    integer :: h,lo(3),hi(3)
    h=hm+1
    call geometry_defined_bounds(metric,lo,hi)
    saved=0.e0_real_kind
    saved(lo(1):hi(1),h:h+jm,h:h+km)=actual(lo(1):hi(1),h:h+jm,h:h+km)
    saved(h:h+im,lo(2):hi(2),h:h+km)=actual(h:h+im,lo(2):hi(2),h:h+km)
    saved(h:h+im,h:h+jm,lo(3):hi(3))=actual(h:h+im,h:h+jm,lo(3):hi(3))
  end subroutine

  subroutine read_control_contract(unit,magic,saved,status)
    integer,intent(in) :: unit
    character(8),intent(out) :: magic
    integer(int64),intent(out) :: saved(8)
    integer,intent(out) :: status
    integer(int64) :: legacy(14)
    read(unit,iostat=status) magic
    if(status/=0) return
    select case(magic)
    case('ASTROC04','ASTROC05','ASTROC06')
      ! Existing production batches carry obsolete fingerprints around these fields.
      read(unit,iostat=status) legacy
      if(status==0) saved=legacy(5:12)
    case('ASTROC07','ASTROC08','ASTROC09')
      read(unit,iostat=status) saved
    case default
      status=1
    end select
  end subroutine

  subroutine control_file(path,writing,counter,pending,identity,source_bytes)
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    integer(int64),intent(inout) :: counter
    logical,intent(inout) :: pending
    type(checkpoint_state_identity),intent(inout) :: identity
    integer,optional,intent(in) :: source_bytes
    integer(int64) :: saved(8),interval,saved_last,origin_step,saved_counter
    real(real_kind) :: dt_interval,origin_time,schedule_period
    integer :: unit,err,closed,legacy_counter,status,ierr
    logical :: saved_pending,saved_initial,ok,same_schedule,backflow_outlet
    integer(int32) :: wire_pending,wire_initial
    real(real_kind) :: driver(6),root_driver(6),outlet_reference(6)
    character(128) :: driver_config(3),saved_driver_config(3),root_config(3)
    type(sample_schedule) :: restored_schedule
    character(8) :: magic
    character(16) :: mode
    integer,allocatable :: wall_state(:,:),local_wall_state(:)
    integer(int64) :: rng_signature(8),saved_signature(8),saved_wall_crc
    integer :: packet_size,saved_packet,saved_ranks,rng_end
    character(16384) :: rng_compiler,rng_options,saved_compiler,saved_options
    character(8) :: wall_magic,expected_magic,wall_wire
    logical :: c17_wall
    magic='ASTROC07'
    if(options%adaptive%enabled) magic='ASTROC08'
    if(wall_blowing_legacy_random) magic='ASTROC09'
    expected_magic=magic
    c17_wall=air5_c17_output_case().and.wall_blowing_legacy_random
    wall_wire=merge('ASTRWR03','ASTRWR02',c17_wall)
    if(wall_blowing_legacy_random) then
      rng_end=legacy_random_state_size()+6
      packet_size=rng_end
      if(c17_wall) packet_size=packet_size+legacy_random_state_size()
      call check(packet_size>7.and.packet_size<=4096,'random wall RNG packet size')
      call check(4_int64*packet_size*(int(mpisize,int64)+1)+65536<=options%host_budget_bytes, &
        'random wall RNG metadata budget')
      allocate(wall_state(packet_size,mpisize),local_wall_state(packet_size),stat=err)
      call check(err==0,'random wall RNG metadata allocation')
      local_wall_state(:6)=[ig0,jg0,kg0,im,jm,km]
      call get_legacy_random_state(local_wall_state(7:rng_end))
      call legacy_random_runtime_signature(rng_signature)
      call check(len(compiler_version())<=len(rng_compiler).and.len(compiler_options())<=len(rng_options), &
        'random wall compiler identity length')
      rng_compiler=compiler_version(); rng_options=compiler_options()
      if(writing) then
#if defined(ASTR_AIR5_CHEMISTRY) && defined(ASTR_GPU_CPP)
        if(c17_wall) call air5_wall_sample_state(cpp_device_context(),local_wall_state(rng_end+1:),.true.)
#endif
        call MPI_Gather(local_wall_state,packet_size,MPI_INTEGER,wall_state,packet_size,MPI_INTEGER, &
          0,MPI_COMM_WORLD,ierr)
        call check(ierr==MPI_SUCCESS,'random wall RNG state gather')
      endif
    endif
    driver=0
    driver_config=''
    if(flowtype=='ldcavity'.and.new_form_physical_boundary_case()) then
      block
        use bc, only: twall
        driver_config(1)='ldc-lid-u1t1-top-corners-v1'
        write(driver_config(2),'(3(Z16.16))') real_to_word(twall(1:3))
      end block
    endif
    block
      use boundary_high_order, only: high_order_wall_enabled,high_order_wall_axis,high_order_adiabatic_wall_enabled
      if(trim(flowtype)=='tgv'.and.high_order_wall_enabled) then
        if(high_order_adiabatic_wall_enabled) then
          write(driver_config(3),'(a,i0,a)') 'cartesian-axis',high_order_wall_axis,'-adiabatic-p6t7-v1'
        else
          write(driver_config(3),'(a,i0,a)') 'cartesian-axis',high_order_wall_axis,'-isothermal-h7-v1'
        endif
        if(lfilter) driver_config(3)=trim(driver_config(3))//'-f6loc1'
      endif
    end block
    if(trim(flowtype)=='channel') then
      call get_case_option('channel_force_mode',driver_config(1),status=status)
      call check(status==0.or.status==1,'channel force mode is truncated')
      call get_case_option('channel_force_fixed',driver_config(2),status=status)
      call check(status==0.or.status==1,'channel fixed force is truncated')
      block
        use boundary_high_order, only: high_order_wall_enabled,high_order_adiabatic_wall_enabled,high_order_slip_wall_enabled
        if(high_order_wall_enabled) driver_config(3)='channel-wall-h7-v1'
        if(high_order_adiabatic_wall_enabled) driver_config(3)='channel-adiabatic-p6t7-v1'
        if(high_order_slip_wall_enabled) driver_config(3)='channel-slip-p6t7-v1'
        if(high_order_wall_enabled.and.lfilter) driver_config(3)=trim(driver_config(3))//'-f6loc1'
      end block
      driver_config(3)=trim(driver_config(3))//'-localwork-v1'
      if(writing) then
        call channel_driver_state(driver,.true.,ok)
        call check(ok,'invalid channel driver state')
        root_driver=driver
        call MPI_Bcast(root_driver,6,mpi_real_type,0,MPI_COMM_WORLD,ierr)
        call check(ierr==MPI_SUCCESS,'channel driver state broadcast')
        call check(all(real_to_word(root_driver)==real_to_word(driver)), &
          'channel driver state differs between ranks')
      endif
    endif
    if(trim(flowtype)=='bl') then
      call get_case_option('profile_inflow_mode',driver_config(3),status=status)
      call check(status==0.or.status==1,'profile inflow mode is truncated')
    endif
    if(new_form_physical_boundary_case().and.bctype(1)==11.and.all(bctype(3:6)==1)) then
      block
        use bc, only: profile_inflow_mach_pressure_enabled
        if(profile_inflow_mach_pressure_enabled()) then
          driver_config(3)=trim(driver_config(3))//'/x11-mach-pressure-v1'
        else
          driver_config(3)=trim(driver_config(3))//'/x11-complete-state-v1'
        endif
      end block
    endif
    if((new_form_physical_boundary_case().or.open_shock_nscbc_output_case()).and. &
      bctype(1)==12.and.all(bctype(3:6)==1)) &
      driver_config(3)=trim(driver_config(3))//'/x12-stage-v1'
    backflow_outlet=numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and. &
      bctype(2)==22.and.trim(flowtype)/='channel'
    if(backflow_outlet) then
      block
        use commvar, only: roinf,uinf,vinf,winf,pinf,gamma,xmin,xmax
        use bc, only: pout
        ! These slots otherwise hold only channel driver history. No new sidecar.
        outlet_reference=[roinf*pout,roinf*pout*uinf,roinf*pout*vinf,roinf*pout*winf, &
          pinf*pout/(gamma-1.e0_real_kind)+0.5e0_real_kind*roinf*pout*(uinf*uinf+vinf*vinf+winf*winf),xmax-xmin]
      end block
      driver_config(1)='bc22-backflow-v1'
      if(nscbc_outlet_top_spanwise_enabled()) &
        driver_config(1)=trim(driver_config(1))//'/yz-d2-v1'
      if(profile_low_order_nscbc_enabled()) driver_config(1)=trim(driver_config(1))//'/wall-z0-v1'
      driver=outlet_reference
      root_driver=driver
      call MPI_Bcast(root_driver,6,mpi_real_type,0,MPI_COMM_WORLD,ierr)
      call check(ierr==MPI_SUCCESS.and.all(real_to_word(root_driver)==real_to_word(driver)), &
        'bc22 reference differs between ranks')
    endif
    if(numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and. &
       bctype(4)==52.and.nscbc_farfield_sbli_shock_enabled()) then
      block
        use boundary_high_order, only: high_order_boundary_enabled
#ifdef ASTR_BUILD_TESTING
        use boundary_high_order, only: h1_internal_candidate,h1_near_candidate,h1_blend_candidate,h1_stage_budget_candidate, &
          h1_outlet_filter_candidate,h1_inlet_limited_candidate,h1_inlet_compatible_candidate,h1_compression_sensor_candidate, &
          h1_metric_eps_candidate
#endif
        use bc, only: nscbc_farfield_target_state,nscbc_farfield_shock_x,nscbc_farfield_shock_angle, &
          nscbc_farfield_grcbc_enabled
        use commvar, only: diffterm
        real(real_kind) :: target(7)
        call nscbc_farfield_target_state(target(1),target(2),target(3),target(4),target(5))
        target(6:7)=[nscbc_farfield_shock_x,nscbc_farfield_shock_angle]
        ! Exact target bits fit the existing driver string; no additional sidecar.
        if(high_order_boundary_enabled) then
          write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1',real_to_word(target)
#ifdef ASTR_BUILD_TESTING
          if(h1_metric_eps_candidate) then
            if(diffterm) then
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1mv',real_to_word(target)
            else
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1mc',real_to_word(target)
            endif
          elseif(h1_compression_sensor_candidate) then
            if(diffterm) then
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1sv',real_to_word(target)
            else
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1sc',real_to_word(target)
            endif
          elseif(h1_inlet_compatible_candidate) then
            if(diffterm) then
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1cv',real_to_word(target)
            else
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1cc',real_to_word(target)
            endif
          elseif(h1_inlet_limited_candidate) then
            if(diffterm) then
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1iv',real_to_word(target)
            else
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1ic',real_to_word(target)
            endif
          elseif(h1_outlet_filter_candidate) then
            if(diffterm) then
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1pv',real_to_word(target)
            else
              write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1pc',real_to_word(target)
            endif
          elseif(h1_stage_budget_candidate) then
            write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1p',real_to_word(target)
          elseif(h1_blend_candidate) then
            write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1w',real_to_word(target)
          elseif(h1_internal_candidate.and.h1_near_candidate) then
            write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1c',real_to_word(target)
          elseif(h1_internal_candidate) then
            write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1i',real_to_word(target)
          elseif(h1_near_candidate) then
            write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-h1n',real_to_word(target)
          endif
#endif
        elseif(nscbc_farfield_grcbc_enabled()) then
          write(driver_config(2),'(a,7(z16.16))') 'sbli-grcbc-v3',real_to_word(target)
        else
          write(driver_config(2),'(a,7(z16.16))') 'sbli-top-v1',real_to_word(target)
        endif
      end block
    endif
    if(numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and. &
       bctype(4)==52.and.nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_COMPATIBILITY) &
      driver_config(2)='bc52-compat-grazing-v2'
    if(numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and.bctype(4)==52) then
      block
        use bc, only: NSCBC_FARFIELD_POLICY_TARGET_RELAXATION,NSCBC_FARFIELD_POLICY_NONREFLECTING, &
          nscbc_farfield_target_state,nscbc_farfield_sbli_shock_enabled
        real(real_kind) :: target(5)
        select case(nscbc_farfield_policy)
        case(NSCBC_FARFIELD_POLICY_TARGET_RELAXATION)
          if(.not.nscbc_farfield_sbli_shock_enabled()) then
            call nscbc_farfield_target_state(target(1),target(2),target(3),target(4),target(5))
            write(driver_config(2),'(a,5(z16.16))') 'bc52-incoming-grazing-v2',real_to_word(target)
          endif
        case(NSCBC_FARFIELD_POLICY_NONREFLECTING)
          if(profile_low_order_nscbc_enabled()) driver_config(2)='keep-top-nr-corner-conv-v1'
          if(low_order_y_nonreflecting_enabled()) driver_config(2)='y52-nr-geom-source-v1'
        end select
      end block
    endif
    if(air5_c17_output_case()) then
      block
        use bc, only: twall,pout
        use sponge_layer, only: spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km
        use commvar, only: spg_def
        driver_config(1)='air5-read-grid-bc21-50-v1'
        write(driver_config(2),'(2z16.16)') real_to_word([twall(3),pout])
        write(driver_config(3),'(a,6(1x,i0))') trim(spg_def),spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km
      end block
    endif
    root_config=driver_config
    call MPI_Bcast(root_config,384,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.all(root_config==driver_config),'boundary/driver configuration differs between ranks')
    ! Small control metadata is read by all ranks; no field data is gathered.
    if (writing) then
      err=0
      closed=0
      if (mpirank==0) then
        open(newunit=unit,file=path,status='new',access='stream',form='unformatted', &
          convert='little_endian',action='write',iostat=err)
        if (err==0) then
          write(unit,iostat=err) magic,contract,identity%step,identity%time,identity%dt_used,identity%dt_next, &
            counter,pack_logical32(pending),last_step,options%checkpoint%mode,options%checkpoint%interval_steps, &
            options%checkpoint%interval_time,pack_logical32(options%checkpoint%initial_frame),schedule_origin_step,schedule_origin_time, &
            driver_config,driver
          if(err==0) then
            call write_schedule_state(unit,checkpoint_schedule,'checkpoint',identity%step,identity%time,ok)
            if(.not.ok) err=1
          endif
          if(err==0.and.magic=='ASTROC08') then
            call adaptive_shared_file(unit,.true.,identity%step,identity%time,.false.,ok)
            if(.not.ok) err=1
          endif
          if(err==0.and.magic=='ASTROC09') write(unit,iostat=err) wall_wire,mpisize,packet_size, &
            rng_compiler,rng_options,rng_signature,wall_state
          if(err==0) call run_control_history(unit,.true.,options%exact_restart,identity%step,err)
          if(err==0) call mean_statistics_history(unit,.true.,options%exact_restart,identity%step,identity%time,err)
          if(err==0) call compact_control_file(unit,.true.,err)
          close(unit,iostat=closed)
        endif
      endif
      call check(err==0.and.closed==0,'write control metadata')
    else
      open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
        convert='little_endian',action='read',iostat=err)
      call check(err==0,'open control metadata')
      call read_control_contract(unit,magic,saved,err)
      call check(err==0,'read control contract')
      read(unit,iostat=err) identity%step
      if(err==0) call read_source_reals(unit,identity%time,source_bytes,err)
      if(err==0) call read_source_reals(unit,identity%dt_used,source_bytes,err)
      if(err==0) call read_source_reals(unit,identity%dt_next,source_bytes,err)
      if(err==0) then
        if(btest(saved(8),4)) then
          read(unit,iostat=err) saved_counter
        else
          read(unit,iostat=err) legacy_counter
          saved_counter=int(legacy_counter,int64)
        endif
      endif
      if(err==0) read(unit,iostat=err) wire_pending,saved_last,mode,interval
      if(err==0) saved_pending=unpack_logical32(wire_pending)
      if(err==0) call read_source_reals(unit,dt_interval,source_bytes,err)
      if(err==0) read(unit,iostat=err) wire_initial,origin_step
      if(err==0) saved_initial=unpack_logical32(wire_initial)
      if(err==0) call read_source_reals(unit,origin_time,source_bytes,err)
      if(err==0) read(unit,iostat=err) saved_driver_config
      if(err==0) call read_source_reals(unit,driver,source_bytes,err)
      call check(err==0,'read control metadata')
      restored_statistics_saved=.not.btest(saved(8),3)
      saved(8)=ibclr(saved(8),3)
      restored_mean_path=iand(saved(8),6_int64)
      if(global_compact_enabled()) saved(7)=ibclr(saved(7),0)
      ! Non-exact continuation uses freshly initialized geometry and the current
      ! boundary/MP algorithms; unlike exact restore it does not inherit revisions.
      if(.not.options%exact_restart.and..not.lcomb.and.numq==5) &
        saved(7)=ior(iand(saved(7),not(56_int64)),iand(contract(7),56_int64))
      if(.not.options%exact_restart.and..not.lcomb.and.numq==5.and.saved(6)/=contract(6)) then
        if(mpirank==0) write(*,'(a,2(1x,i0))') &
          'ASTR_OUTPUT non-exact backend switch source/target GPU flags:',saved(6),contract(6)
        saved(6)=contract(6)
      endif
      ! Slots 1:5 describe retired controller cadences, not numerical identity.
      call check(all(saved(6:7)==contract(6:7)).and.(btest(saved(8),0).eqv.btest(contract(8),0)), &
        'numerical/controller contract mismatch')
      call check((magic=='ASTROC06'.or.magic=='ASTROC09').eqv.(expected_magic=='ASTROC09'), &
        'random wall checkpoint RNG mode/version mismatch')
      if(.not.options%exact_restart.and.numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and. &
         bctype(4)==52.and.nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_COMPATIBILITY) then
        if((saved_driver_config(2)==''.or.saved_driver_config(2)=='bc52-compat-incoming-v1').and. &
           driver_config(2)=='bc52-compat-grazing-v2') then
          if(mpirank==0) write(*,'(a)') 'ASTR_OUTPUT non-exact bc52 compatibility identity migration'
          saved_driver_config(2)=driver_config(2)
        endif
      endif
      if(backflow_outlet.and..not.options%exact_restart) then
        call check(all(saved_driver_config(2:)==driver_config(2:)),'boundary/driver configuration mismatch')
        if(mpirank==0.and.(saved_driver_config(1)/=driver_config(1).or. &
           any(real_to_word(driver)/=real_to_word(outlet_reference)))) write(*,'(a)') &
          'ASTR_OUTPUT non-exact bc22 restart uses current constant reference and backflow algorithm'
      else
        call check(all(saved_driver_config==driver_config),'boundary/driver configuration mismatch')
        if(backflow_outlet) call check(all(real_to_word(driver)==real_to_word(outlet_reference)), &
          'exact bc22 reference mismatch; select exact_restart=f for a changed background')
      endif
      if(trim(flowtype)=='channel') then
        call channel_driver_state(driver,.false.,ok)
        call check(ok,'invalid restored channel driver state')
      endif
      same_schedule=mode==options%checkpoint%mode.and.interval==options%checkpoint%interval_steps.and. &
        source_real_matches(dt_interval,options%checkpoint%interval_time,source_bytes).and. &
        (saved_initial.eqv.options%checkpoint%initial_frame)
      schedule_period=dt_interval
      if(precision_changed.and.same_schedule) schedule_period=options%checkpoint%interval_time
      call configure_schedule(restored_schedule,trim(mode),interval,schedule_period, &
        origin_step,origin_time,saved_initial,.false.,ok)
      call check(ok,'invalid saved checkpoint schedule')
      call restore_schedule_state(unit,restored_schedule,'checkpoint',identity%step,identity%time,ok,source_bytes)
      call check(ok,'checkpoint schedule history')
      if(magic=='ASTROC05'.or.magic=='ASTROC08') then
        call adaptive_shared_file(unit,.false.,identity%step,identity%time,options%restart_output=='override',ok,source_bytes)
      else
        call check(.not.options%adaptive%enabled.or.options%restart_output=='override', &
          'adaptive monitoring enabled without explicit override')
        call configure_adaptive(options%adaptive,identity%step,identity%time,ok)
      endif
      call check(ok,'adaptive monitor/control metadata')
      if(magic=='ASTROC06'.or.magic=='ASTROC09') then
        read(unit,iostat=err) wall_magic,saved_ranks,saved_packet
        call check(err==0,'missing random wall RNG metadata')
        if(wall_magic=='ASTRWR01') read(unit,iostat=err) saved_wall_crc
        if(err==0) read(unit,iostat=err) saved_compiler,saved_options,saved_signature
        call check(err==0,'read random wall RNG metadata')
        call check((wall_magic==wall_wire.or.(.not.c17_wall.and.wall_magic=='ASTRWR01')).and. &
          saved_ranks==mpisize.and.saved_packet==packet_size, &
          'random wall RNG format/rank count mismatch')
        call check(saved_compiler==rng_compiler,'random wall compiler/runtime mismatch')
        if(.not.precision_changed) then
          call check(all(saved_signature==rng_signature),'random wall runtime signature mismatch')
          if(options%exact_restart) call check(saved_options==rng_options,'random wall compiler/runtime mismatch')
          if(.not.options%exact_restart.and.saved_options/=rng_options.and.mpirank==0) write(*,'(a)') &
            'ASTR_WALL_RNG non-exact restart: compiler options differ; runtime signature matched'
        endif
        read(unit,iostat=err) wall_state
        call check(err==0,'missing random wall RNG rank state')
        call check(all(wall_state(:6,mpirank+1)==local_wall_state(:6)), 'random wall topology mismatch')
        call put_legacy_random_state(wall_state(7:rng_end,mpirank+1),ok)
        call check(ok,'invalid random wall RNG rank state')
#if defined(ASTR_AIR5_CHEMISTRY) && defined(ASTR_GPU_CPP)
        if(c17_wall) call air5_wall_sample_state(cpp_device_context(),wall_state(rng_end+1:,mpirank+1),.false.)
#endif
        if(precision_changed.and.mpirank==0) write(*,'(a)') &
          'ASTR_WALL_RNG non-exact precision switch: intrinsic seed restored; subsequent draws use target kind'
      endif
      call run_control_history(unit,.false.,options%exact_restart,identity%step,err,source_bytes)
      call check(err==0,'missing or invalid timestep history; older batches require exact_restart=f')
      call mean_statistics_history(unit,.false.,options%exact_restart,identity%step,identity%time,err,source_bytes)
      call check(err==0,'missing or invalid statistics schedule; older batches require exact_restart=f')
      call compact_control_file(unit,.false.,err,source_bytes)
      call check(err==0.and.ok.and.checkpoint_stream_at_end(unit),'adaptive monitor/control metadata tail')
      close(unit,iostat=closed)
      call check(ok.and.closed==0,'read checkpoint schedule state')
      counter=saved_counter
      pending=saved_pending
      last_step=saved_last
      if (options%restart_output=='saved') &
        call check(same_schedule,'saved output schedule differs; select explicit override')
      if(same_schedule) then
        checkpoint_schedule=restored_schedule
        schedule_origin_step=origin_step
        schedule_origin_time=origin_time
      else
        schedule_origin_step=identity%step
        schedule_origin_time=identity%time
        if(options%checkpoint%enabled) then
          call configure_schedule(checkpoint_schedule,trim(options%checkpoint%mode), &
            options%checkpoint%interval_steps,options%checkpoint%interval_time, &
            schedule_origin_step,schedule_origin_time,options%checkpoint%initial_frame,.false.,ok)
          call check(ok,'invalid overridden checkpoint schedule')
        endif
      endif
    endif
  end subroutine

  subroutine compact_control_file(unit,writing,status,source_bytes)
    use keep_sbp63_runtime, only: keep_sbp63_enabled,keep_w1_enabled
#ifdef ASTR_GPU_CPP
    use compact_flow_cpp, only: cpp_keep_pruned_mask
#endif
#ifdef ASTR_BUILD_TESTING
    use keep_sbp63_runtime, only: keep_sbp63_mms_enabled
#endif
    use commvar, only: alfa_filter,bfacmpld,shkcrt
    use numerical_forms, only: convection_form,viscous_form,filter_scheme,filter_scope,effective_filter_scheme
    integer,intent(in) :: unit
    logical,intent(in) :: writing
    integer,intent(out) :: status
    integer,optional,intent(in) :: source_bytes
    character(8) :: tag
    character(64) :: operator_id,saved_id
    character(4) :: schemes(2),saved_schemes(2)
    integer(int64) :: settings(17),saved_settings(17)
    real(real_kind) :: parameters(3),saved_parameters(3)
    logical :: active,present,matched,source_keep,source_me6
    active=global_compact_enabled().or.convection_form=='keep'.or.viscous_form=='me6_opti'.or. &
      (lfilter.and.len_trim(filter_scheme)>0).or.(conschm=='543e'.and.any(recon_schem==[1,2]))
    operator_id='astr-global-compact-v1'
    if(.not.global_compact_enabled()) operator_id='astr-standard-v1'
    if(convection_form=='keep') operator_id='astr-original-keep6-v1'
    if(convection_form=='keep'.and.conschm=='643c') operator_id='astr-original-keep6c-v1'
    if(convection_form=='keep') then
      if(conschm=='643c') then
        if(all(bctype==1)) then
          operator_id=trim(operator_id)//'/g1a'
        else
          operator_id=trim(operator_id)//'/gw'
        endif
      else
        operator_id=trim(operator_id)//'/g1'
      endif
    endif
    if(convection_form=='keep'.and.any(bctype/=1)) then
      if(keep_sbp63_enabled) then
        if(keep_w1_enabled) then
          operator_id=trim(operator_id)//'/s63pair-v1'
        else
          operator_id=trim(operator_id)//'/s63sat-v1'
        endif
      elseif(profile_low_order_nscbc_enabled()) then
        if(conschm=='643e') operator_id=trim(operator_id)//'/o24'
        if(conschm=='643c') operator_id=trim(operator_id)//'/o34'
      else
        if(conschm=='643e') operator_id=trim(operator_id)//'/w24'
        if(conschm=='643c') operator_id=trim(operator_id)//'/w34'
      endif
    endif
    if(low_order_incident_enabled()) operator_id=trim(operator_id)//'/inc1'
    if(viscous_form=='me6_opti') then
      if(all(bctype==1)) then
        operator_id=trim(operator_id)//'/me6opti-g2-v2'
      else
        operator_id=trim(operator_id)//'/me6opti-g2w4-v1'
      endif
      if(convection_form/='keep'.and.difschm=='643c') operator_id=trim(operator_id)//'/gc1'
      if(convection_form=='standard'.and.conschm=='543e'.and.all(bctype==1).and. &
        .not.lchardecomp.and.(recon_schem==1.or.recon_schem==3)) &
        operator_id=trim(operator_id)//'/mp5v1'
    endif
#ifdef ASTR_BUILD_TESTING
    if(keep_sbp63_mms_enabled) operator_id=trim(operator_id)//'/mms-v1'
#endif
    if(active) operator_id=trim(operator_id)//'/filter-'//trim(effective_filter_scheme(conschm,difschm,lfilter))
    schemes=[conschm,difschm]
    settings=[1_int64,int(hm,int64),int(ndims,int64),int(numq,int64),int(recon_schem,int64), &
      int(merge(1,0,diffterm),int64),int(merge(1,0,lfilter),int64), &
      int(merge(1,0,lchardecomp),int64),int(merge(1,0,lihomo),int64), &
      int(merge(1,0,ljhomo),int64),int(merge(1,0,lkhomo),int64),int(bctype,int64)]
    ! Mixed KEEP schemes now refresh all physical primitive caches after filtering.
    if(convection_form=='keep'.and.lfilter.and.conschm(4:4)/=difschm(4:4)) settings(1)=2_int64
    ! Keep the existing xyz identity; bits 8 and 9 identify the first directional versions.
    if(lfilter.and.filter_scope=='y') settings(1)=ibset(settings(1),8)
    if(lfilter.and.filter_scope=='y-wall5') settings(1)=ibset(settings(1),9)
#ifdef ASTR_GPU_CPP
    ! Identify the effective device tables without growing the fixed-width record.
    if(use_gpu.and.cpp_keep_pruned_mask/=0) then
      settings(1)=ior(settings(1),shiftl(int(cpp_keep_pruned_mask,int64),16))
      settings(1)=ibset(settings(1),25)
    endif
#endif
    parameters=0.e0_real_kind
    if(lfilter) parameters(1)=alfa_filter
    if(recon_schem==5) parameters(2)=bfacmpld
    if(lchardecomp) parameters(3)=shkcrt
    status=0
    if(writing) then
      if(active) write(unit,iostat=status) 'ASTRCM01',operator_id,schemes,settings,parameters
      return
    endif
    ! Old new-format batches have no tail; only non-exact compact migration is allowed.
    operator_statistics_new_window=.false.
    source_keep=.false.
    source_me6=.false.
    present=.not.checkpoint_stream_at_end(unit)
    matched=.false.
    if(present) then
      read(unit,iostat=status) tag
      if(status/=0.or.tag/='ASTRCM01') then
        status=1
        return
      endif
      read(unit,iostat=status) saved_id,saved_schemes,saved_settings
      if(status==0) call read_source_reals(unit,saved_parameters,source_bytes,status)
      call check(status==0,'invalid compact operator identity record')
      source_keep=index(saved_id,'astr-original-keep6')==1
      source_me6=index(saved_id,'/me6opti-')>0
      matched=active.and.saved_id==operator_id.and.all(saved_schemes==schemes).and. &
        all(saved_settings==settings).and.all(saved_parameters==parameters)
    endif
    operator_statistics_new_window=.not.options%exact_restart.and..not.air5_output_case().and. &
      .not.matched.and.(convection_form=='keep'.or.source_keep.or.viscous_form=='me6_opti'.or.source_me6)
    if(.not.active.and..not.present) return
    if(options%exact_restart) then
      call check(present,'compact operator identity missing; select exact_restart=f for migration')
      call check(matched,'compact operator identity mismatch; select exact_restart=f for migration')
      if(mpirank==0) write(*,'(A)') 'ASTR_COMPACT_RESTART exact operator identity matched'
    else
      if(mpirank==0) then
        if(.not.present) then
          write(*,'(A)') 'ASTR_COMPACT_RESTART non-exact; source operator identity unknown; derived state rebuilt'
        else if(.not.matched) then
          write(*,'(A)') 'ASTR_COMPACT_RESTART non-exact; operator identity changed; derived state rebuilt'
        else
          write(*,'(A)') 'ASTR_COMPACT_RESTART non-exact; operator identity matched; derived state rebuilt'
        endif
      endif
    endif
  end subroutine

  subroutine observe_output_adaptive(step,t)
    use commvar, only: roinf,uinf
    use benchmark_runtime, only: insitu_clock,report_insitu_timing
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    logical :: due,ok
    real(real_kind) :: local,global,value,density,reference
    real(clock_kind) :: start,phase_started
    integer :: i,j,k,ierr
    if(.not.adaptive_shared_config%enabled) return
    if(adaptive_shared_state%last_step==int(step,int64).and.adaptive_shared_state%last_time==t) return
    start=MPI_Wtime()
    phase_started=insitu_clock()
    call observe_adaptive(int(step,int64),t,ok)
    call check(ok,'invalid adaptive complete-step/window clock')
    call adaptive_monitor_due(int(step,int64),t,due,ok)
    call check(ok,'invalid adaptive monitoring clock')
    call report_insitu_timing('adaptive_event_clock',phase_started,step)
    if(.not.due) return
    phase_started=insitu_clock()
    local=0; ok=.true.
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    if(use_gpu) then
#ifdef ASTR_GPU_CPP
      call cpp_adaptive_energy_sum(local,ok)
#else
      call gpu_adaptive_energy_sum(local,ok)
#endif
    else
#endif
      do k=0,km-1
      do j=0,jm-1
      do i=0,im-1
        density=q(i,j,k,1)
        if(.not.ieee_is_finite(density).or.density<=0) then
          ok=.false.; cycle
        endif
        value=(q(i,j,k,2)**2+q(i,j,k,3)**2+q(i,j,k,4)**2)/density
        if(.not.ieee_is_finite(value).or.value<0) then
          ok=.false.; cycle
        endif
        local=local+value
      enddo
      enddo
      enddo
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    endif
#endif
    call check(ok.and.ieee_is_finite(local),'invalid adaptive kinetic energy node or local sum')
    call MPI_Allreduce(local,global,1,mpi_real_type,MPI_SUM,MPI_COMM_WORLD,ierr)
    call check(ierr==MPI_SUCCESS.and.ieee_is_finite(global),'adaptive kinetic energy reduction')
    reference=roinf*uinf
    call check(ieee_is_finite(reference).and.reference>0,'adaptive reference density/velocity product')
    reference=reference*uinf
    call check(ieee_is_finite(reference).and.reference>0,'adaptive reference density/velocity square')
    value=0.5e0_real_kind*(global/(real(ia,real_kind)*real(ja,real_kind)*real(ka,real_kind)))/reference
    call check(ieee_is_finite(value),'nonfinite normalized adaptive kinetic energy')
    call report_insitu_timing('adaptive_monitor',phase_started,step)
    phase_started=insitu_clock()
    call feed_adaptive_signal(value,t,ok)
    call check(ok,'adaptive finite difference, scale or event hold overflow')
    call report_insitu_timing('adaptive_event_update',phase_started,step)
    if(mpirank==0) write(*,'(a,i0,a,es24.16,a,es24.16,a,8(es24.16,1x),a,8(l1,1x),a,8(i0,1x),a,es16.8)') &
      'ASTR_AP_MONITOR step=',step,' time=',t,' kinetic_energy=',value,' rates=',adaptive_shared_state%r, &
      ' active=',adaptive_shared_state%active,' windows=',adaptive_shared_state%window_phase, &
      ' wall_seconds=',MPI_Wtime()-start
  end subroutine

  subroutine completed_output_runtime(dt_used,counter,pending,initial)
    real(real_kind),intent(in) :: dt_used
    integer(int64),intent(inout) :: counter
    logical,intent(inout) :: pending
    logical,optional,intent(in) :: initial
    logical :: due,ok,scheduled
    integer(int64) :: crossed
    character(64) :: name
    character(1200) :: path
    character(128),allocatable :: resources(:)
    character(128) :: files(9)
    integer :: file_count,resource_count,i,err
    type(checkpoint_state_identity) :: identity
    if (.not.enabled) return
    call refresh_output_mean_statistics()
    identity=checkpoint_state_identity(int(nstep,int64),time,dt_used,deltat)
    call observe_output_adaptive(nstep,time)
    call complete_output_insitu(nstep,time,run_is_finished(int(nstep,int64),time))
    if(archives_enabled()) call observe_archives(identity,run_is_finished(int(nstep,int64),time))
    call observe_index_slices(identity)
    call observe_catalog_m12_diagnostics(identity)
    call observe_temporal_products(identity)
    call observe_catalog_walls(identity)
    call observe_catalog_images(identity)
    if (.not.options%checkpoint%enabled) return
    due=run_is_finished(int(nstep,int64),time)
    if (present(initial)) due=due.or.(initial.and.options%checkpoint%initial_frame.and.last_step==-1)
    call poll_schedule(checkpoint_schedule,int(nstep,int64),time,.false.,scheduled,crossed,ok)
    call check(ok,'invalid checkpoint schedule clock or unrepresentable time targets')
    due=due.or.scheduled
    if (.not.due.or.last_step==int(nstep,int64)) return
    write(name,'("step",i0.12)') nstep
    path=trim(options%directory)//'/checkpoints/'//trim(name)//'.tmp'
    call checkpoint_state_context(trim(options%directory)//'/checkpoints/'//trim(name),last_runtime_checkpoint())
    if(options%prune_before_write) then
      call prune_checkpoint_before_write(trim(options%directory)//'/checkpoints',ledger,MPI_COMM_WORLD,ok)
      call check(ok,'cannot retire oldest checkpoint before write')
    endif
    call create_batch(trim(path),MPI_COMM_WORLD,ok)
    call check(ok,'cannot create checkpoint candidate')
    identity=checkpoint_state_identity(int(nstep,int64),time,dt_used,deltat)
    call flow_file(trim(path)//'/state.h5',.true.,identity)
    if(dynamic_output_case()) call inflow_file(trim(path)//'/inflow.h5',.true.,identity)
    if(options%checkpoint_statistics) then
    if(statistics_active) call output_statistics_file(trim(path)//'/statistics.h5',.true., &
      identity,state_host_budget())
    if(mean_statistics) call mean_statistics_file(trim(path)//'/statistics.h5',.true., &
      identity,state_host_budget())
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    if(compact_statistics) call complete_compact_statistics_file(trim(path)//'/statistics.h5',.true., &
      identity,state_host_budget(),allow_repartition=curve_repartition_case())
#endif
    endif
    last_step=nstep
    call control_file(trim(path)//'/control.bin',.true.,counter,pending,identity)
    call archive_control_file(trim(path)//'/archives.bin',.true.,identity)
    call output_render_file(trim(path)//'/insitu_control.bin',.true.,identity,state_host_budget(),.false.)
    resource_count=2
    if(standalone_grid_resource_case()) resource_count=3
    if(trim(flowtype)=='bl') resource_count=4
    if(dynamic_output_case()) resource_count=5+inflow_count
    if(air5_output_case()) resource_count=2+size(air5_checkpoint_resources())+merge(1,0,standalone_grid_resource_case())
    if(ninit>=1.and.ninit<=3) then
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(.not.lcomb) resource_count=resource_count+1
#else
      resource_count=resource_count+1
#endif
    endif
    if(flowtype=='hit'.and.ninit==0) resource_count=resource_count+1
    if(wall_blowing_legacy_random.or.profile_wall_file) resource_count=resource_count+1
    if(profile_wall_phase_file) resource_count=resource_count+1
    allocate(resources(resource_count),stat=err)
    call check(err==0,'checkpoint resource-name allocation')
    resources(1:2)=[character(128) :: 'geometry.h5','input.txt']
    if(standalone_grid_resource_case()) resources(3)='grid.h5'
    if(trim(flowtype)=='bl') then
      resources(3)=profile_grid_resource_name()
      resources(4)='inlet.prof'
    endif
    if(dynamic_output_case()) then
      resources(5)='inflow_index.bin'
      do i=1,inflow_count
        resources(5+i)=inflow_source_name(i-1)
      enddo
    endif
    if(air5_output_case()) then
#ifdef ASTR_AIR5_CHEMISTRY
      call air5_contract_file(trim(path)//'/air5_config.bin',.true.)
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
      if(air5_conservation_checkpoint()) call conservation_file(trim(path)//'/air5_conservation.bin',.true.,identity)
#endif
#endif
      i=3+merge(1,0,standalone_grid_resource_case())
      resources(i:i+size(air5_checkpoint_resources())-1)=air5_checkpoint_resources()
    endif
    i=resource_count
    if(flowtype=='hit'.and.ninit==0) then
      resources(i)='velocity.h5'
      i=i-1
    endif
    if(profile_wall_phase_file) then
      resources(i)='wallbs_phase.dat'
      i=i-1
    endif
    if(wall_blowing_legacy_random.or.profile_wall_file) then
      resources(i)='wallbs.dat'
      i=i-1
    endif
    if(ninit>=1.and.ninit<=3) then
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(.not.lcomb) resources(i)=initial_source_name(ninit)
#else
      resources(i)=initial_source_name(ninit)
#endif
    endif
    if(.not.options%exact_restart.and..not.air5_output_case()) resources=pack(resources,resources/='geometry.h5')
    resource_count=size(resources)
    call write_checkpoint_resource_refs(trim(path),resources(:resource_count),MPI_COMM_WORLD,ok)
    call check(ok,'cannot record checkpoint resources')
    files=''
    files(1:4)=[character(128) :: 'state.h5','control.bin','RESOURCES','archives.bin']
    file_count=4
    file_count=file_count+1
    files(file_count)='insitu_control.bin'
    if(options%checkpoint_statistics.and.(statistics_active.or.compact_statistics.or.mean_statistics)) then
      file_count=file_count+1
      files(file_count)='statistics.h5'
    endif
    if(air5_output_case()) then
      file_count=file_count+1
      files(file_count)='air5_config.bin'
      if(air5_conservation_checkpoint()) then
        file_count=file_count+1
        files(file_count)='air5_conservation.bin'
      endif
    endif
    if(dynamic_output_case()) then
      file_count=file_count+1
      files(file_count)='inflow.h5'
    endif
    call seal_checkpoint_bundle(trim(path),files(:file_count),MPI_COMM_WORLD,ok)
    call check(ok,'cannot seal checkpoint')
    call publish_retained_checkpoint(trim(options%directory)//'/checkpoints',trim(name),options%keep, &
      ledger,MPI_COMM_WORLD,ok)
    call checkpoint_state_context(trim(options%directory)//'/checkpoints/'//trim(name),last_runtime_checkpoint())
    call check(ok,'cannot publish/retain checkpoint')
    call checkpoint_state_context('','')
    if (mpirank==0) write(*,'(a,i0,a,es24.16)') 'ASTR_OUTPUT complete_step=',nstep,' time=',time
  end subroutine
end module
