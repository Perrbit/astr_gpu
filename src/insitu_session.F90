module insitu_session
  use astr_precision_io, only: read_source_reals
  use mpi
  use benchmark_runtime, only: insitu_clock,report_insitu_timing
  use iso_fortran_env, only: int32,int64,real64
  use astr_precision, only: real_kind,c_real_kind,clock_kind,real_bytes,real_to_word,word_to_real
  use insitu_schedule, only: sample_schedule,configure_schedule,poll_schedule,write_schedule_state,restore_schedule_state, &
    resume_schedule
  use insitu_checkpoint_batch
  use insitu_velocity_statistics
  use insitu_wall_statistics, only: accumulate_wall_statistics,wall_statistics_file, &
    finish_wall_statistics,wall_statistics_host_bytes,wall_statistics_render_values,wall_statistics_render_clock
  use insitu_air5_statistics, only: accumulate_air5_statistics,air5_statistics_file, &
    finish_air5_statistics,air5_statistics_host_bytes
  use insitu_resource_budget, only: resource_budget,configure_budget,reserve_bytes,checked_bytes
  use insitu_spatial_statistics, only: spatial_mean
  use insitu_fields, only: capture_sample,canonicalize_sample,derive_sample,complete_periodic_endpoints
  use insitu_fields, only: insitu_owned_counts,insitu_node_weights,complete_owned_endpoints,capture_channel_statistics
  use insitu_fields, only: insitu_volume_weights,release_insitu_geometry
  use insitu_fields, only: nonreacting_wall_candidate
  use insitu_run_config, only: insitu_options
  use insitu_catalog, only: catalog_watch_state_file
  use insitu_selected_runtime, only: configure_selected_runtime,release_selected_runtime,selected_runtime_file
  use insitu_product_schedule, only: configure_product_schedules,poll_product_schedules,product_schedules_active, &
    product_scene_due,product_state_file,product_results_complete,product_failures_present
  use insitu_config_collective, only: read_insitu_options_collective
  use iso_c_binding, only: c_int,c_char,c_null_char,c_int64_t
#ifdef ASTR_GPU_CPP
  use insitu_statistics_cpp, only: configure_statistics_device_budget=>configure_statistics_cpp_budget, &
    accumulate_statistics_gpu=>accumulate_statistics_cpp,spatial_statistics_gpu=>spatial_statistics_cpp, &
    pack_statistics_gpu_state=>pack_statistics_cpp_state,unpack_statistics_gpu_state=>unpack_statistics_cpp_state, &
    download_statistics_gpu_output=>download_statistics_cpp_output,release_statistics_gpu=>release_statistics_cpp, &
    statistics_transfer_counts=>statistics_cpp_transfer_counts
#endif
#ifdef _CUDA
  use insitu_m12_gpu, only: begin_m12_completed_gpu,sample_m12_completed_gpu,m12_diagnostic_layout_supported, &
    finish_m12_completed_gpu
#endif
  use ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: sample_insitu_step,finish_insitu,begin_insitu
  public :: save_insitu_pair,prepare_insitu_pair
  public :: capture_insitu_cpu_checkpoint,restore_insitu_cpu_checkpoint
  public :: configure_output_statistics,output_statistics_file,restart_output_statistics
  public :: output_render_file,begin_output_insitu,complete_output_insitu
  public :: output_render_repartition_allowed
  public :: configure_preview_insitu,render_preview_insitu
  public :: slice_velocity_statistics_info,slice_velocity_statistics_value
  public :: catalog_render_options,begin_catalog_renderer
  public :: catalog_product_options,catalog_wall_statistics_info
  logical,save :: output_statistics_restored=.false.
  logical,save :: native_output=.false.,output_render_restored=.false.,output_render_finalized=.false.
  logical,save :: output_saved_rendering=.false.
  logical,save :: resource_observer_started=.false.
  logical,save :: output_render_initial=.false.
  integer(int64),save :: output_render_step=0
  real(real_kind),save :: output_render_time=0.e0_real_kind
  integer(int64),save :: render_origin_step=0,render_signature(4)=0
  real(real_kind),save :: render_origin_time=0.e0_real_kind
  real(real_kind),allocatable,save :: cpu_checkpoint_q(:,:,:,:)
  logical,save :: configured=.false.,enabled=.false.
  logical,save :: session_checked=.false.,formal=.false.
  integer(int64),save :: native_flow_downloads=0
  type(insitu_options),save :: options
  real(real_kind),allocatable,save :: final_statistics(:,:,:,:)
  real(real_kind),save :: final_statistics_meta(10)=0.e0_real_kind
  character(1024),save :: prefix=''
  type(sample_schedule),save :: render_schedule
  logical,save :: render_configured=.false.
  logical,save :: native_bridge_configured=.false.
  logical,save :: render_final=.false.
  real(real_kind),allocatable,save :: last_xyz(:,:,:,:),last_fields(:,:,:,:),last_derived(:,:,:,:)
  integer(int64),save :: last_step=-1
  real(real_kind),save :: last_time=0.e0_real_kind
  type(velocity_statistics),allocatable,save :: point_statistics(:,:,:)
  type(velocity_statistics),save :: regional_statistics
  logical,save :: statistics_configured=.false.,statistics_enabled=.false.
  logical,save :: oracle_io=.true.
  real(real_kind),save :: statistics_window(2)=0.e0_real_kind
  integer(int64),save :: statistics_host_limit=0
  integer(int64),save :: statistics_step=-1,restore_step=-1
  real(real_kind),save :: statistics_time=0.e0_real_kind,restore_time=0.e0_real_kind
  integer(int64),save :: statistics_segment_step=0,statistics_parent_time=0
  real(real_kind),save :: statistics_segment_time=0.e0_real_kind
  integer,save :: statistics_parent_bytes=real_bytes
  logical,save :: statistics_segment_known=.true.
  character(64),parameter :: statistics_geometry_code=ASTR_STATISTICS_GEOMETRY_ID
  character(1024),save :: restore_batch=''
#if defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_RESOURCE_OBSERVER)
  interface
    integer(c_int) function resource_begin(comm,host,device,reserve,shared_fixture,output) &
        bind(C,name='astr_insitu_resource_begin')
      import c_int,c_int64_t,c_char
      integer(c_int),value :: comm,shared_fixture
      integer(c_int64_t),value :: host,device,reserve
      character(c_char),intent(in) :: output(*)
    end function
    integer(c_int) function resource_finish() bind(C,name='astr_insitu_resource_finish')
      import c_int
    end function
    integer(c_int) function resource_check(stage) bind(C,name='astr_insitu_resource_check')
      import c_int,c_char
      character(c_char),intent(in) :: stage(*)
    end function
  end interface
#endif
#ifdef ASTR_WITH_CATALYST
  interface
    integer(c_int) function m12_color_state(restoring,mask,ranges) bind(C,name='astr_insitu_m12_color_state')
      import c_int,c_int64_t,c_real_kind
      integer(c_int),value :: restoring
      integer(c_int64_t),intent(inout) :: mask
      real(c_real_kind),intent(inout) :: ranges(6)
    end function
    integer(c_int) function mesh_pipeline_available(pipeline) bind(C,name='astr_insitu_mesh_pipeline_available')
      import c_int,c_char
      character(c_char),intent(in) :: pipeline(*)
    end function
    integer(c_int) function mesh_configure(output,comm) bind(C,name='astr_insitu_mesh_configure')
      import c_int,c_char
      character(c_char),intent(in) :: output(*)
      integer(c_int),value :: comm
    end function
    integer(c_int) function mesh_finish() bind(C,name='astr_insitu_mesh_finish')
      import c_int
    end function
    integer(c_int) function mesh_probe(backend,script,comm,nx,ny,nz,step,t,xyz,f,d,has_mean,means) &
        bind(C,name='astr_insitu_mesh_probe')
      import c_int,c_int64_t,c_real_kind,c_char
      character(c_char),intent(in) :: backend(*),script(*)
      integer(c_int64_t),value :: step
      integer(c_int),value :: comm,nx,ny,nz,has_mean
      real(c_real_kind),value :: t
      real(c_real_kind),intent(in) :: xyz(*),f(*),d(*),means(*)
    end function
    integer(c_int) function mesh_selected(backend,script,comm,nx,ny,nz,step,t,xyz,f,d,profile) &
        bind(C,name='astr_insitu_mesh_selected')
      import c_int,c_int64_t,c_real_kind,c_char
      character(c_char),intent(in) :: backend(*),script(*)
      integer(c_int64_t),value :: step
      integer(c_int),value :: comm,nx,ny,nz,profile
      real(c_real_kind),value :: t
      real(c_real_kind),intent(in) :: xyz(*),f(*),d(*)
    end function
    integer(c_int) function mesh_wall_statistics(backend,script,comm,nx,ny,nz,step,t,xyz,f,statistics,profile) &
        bind(C,name='astr_insitu_mesh_wall_statistics')
      import c_int,c_int64_t,c_real_kind,c_char
      character(c_char),intent(in) :: backend(*),script(*)
      integer(c_int64_t),value :: step
      integer(c_int),value :: comm,nx,ny,nz,profile
      real(c_real_kind),value :: t
      real(c_real_kind),intent(in) :: xyz(*),f(*),statistics(*)
    end function
  end interface
#endif
contains
  subroutine catalog_product_options(candidate,available)
    type(insitu_options),intent(out) :: candidate
    logical,intent(out) :: available
    candidate=options
    available=native_output.and.formal.and.enabled
  end subroutine

  subroutine catalog_wall_statistics_info(step,time,active,ready,window,duration,count)
    use insitu_wall_statistics, only: wall_statistics_catalog_info
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: time
    logical,intent(out) :: active,ready
    real(real_kind),intent(out) :: window(2),duration
    integer(int64),intent(out) :: count
    active=native_output.and.formal.and.enabled.and.statistics_enabled.and. &
      (options%products=='channel_walls'.or.options%products=='air5_walls')
    call wall_statistics_catalog_info(step,time,ready,duration,window,count)
    ready=active.and.ready
  end subroutine

  subroutine catalog_render_options(candidate,available)
    type(insitu_options),intent(out) :: candidate
    logical,intent(out) :: available
    candidate=options
    available=native_output.and.formal.and.enabled.and.options%render
  end subroutine

  subroutine begin_catalog_renderer(ok,message)
    logical,intent(out) :: ok
    character(*),intent(out) :: message
    integer :: status
    ok=.false.;message='Catalyst renderer is not built'
#ifdef ASTR_WITH_CATALYST
    if(.not.native_bridge_configured) then
      status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
      if(status/=0) then
        message='cannot configure the runtime renderer';return
      endif
      native_bridge_configured=.true.
    endif
    ok=.true.;message=''
#endif
  end subroutine

  subroutine slice_velocity_statistics_info(active,covered,window,duration)
    logical,intent(out) :: active,covered
    real(real_kind),intent(out) :: window(2),duration
    active=formal.and.enabled.and.statistics_enabled.and.options%products/='air5_walls'.and. &
      options%products/='m12_diagnostics'
    covered=allocated(point_statistics);window=statistics_window;duration=0
    if(covered) duration=velocity_statistics_duration(point_statistics(0,0,0))
    covered=covered.and.duration>0
  end subroutine

  real(real_kind) function slice_velocity_statistics_value(i,j,k,field,favre) result(value)
    integer,intent(in) :: i,j,k,field
    logical,intent(in) :: favre
    value=velocity_statistics_mean_value(point_statistics(i,j,k),field,favre)
  end function

  subroutine configure_preview_insitu(directory)
    character(*),intent(out) :: directory
    call require_sample(formal.and.enabled.and.options%render.and.options%processing_backend=='device'.and. &
      options%rendering_pipeline/='compatible'.and.options%products=='streamlines', &
      'preview requires an enabled strict device streamline product')
    call require_sample(options%product_count==0.and.len_trim(options%batch_prefix)==0.and. &
      len_trim(options%restore_batch)==0,'preview cannot use production product clocks or legacy pairs')
    call require_sample(statistics_enabled.eqv.options%mean_streamline_render, &
      'preview statistics must be selected explicitly with mean_streamline_render')
    directory=options%output_directory
  end subroutine

  subroutine render_preview_insitu(step,t)
    use commvar, only: flowtype
#if defined(ASTR_GPU_CPP) && defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_DEVICE_PRODUCTS)
    use insitu_preview_cpp, only: render_preview_device_cpp
#endif
#if defined(_CUDA) && defined(ASTR_WITH_CATALYST)
    use insitu_products_gpu, only: render_device_sample_gpu
#ifdef ASTR_BUILD_TESTING
    use insitu_products_gpu, only: begin_preview_state_check,end_preview_state_check
#endif
#endif
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    integer :: status
    character(1024) :: directory
    character(16) :: isolation
    call configure_preview_insitu(directory)
    call require_sample(.not.product_schedules_active().and..not.render_configured, &
      'preview must not consume production rendering clocks')
#if defined(_CUDA) && defined(ASTR_WITH_CATALYST)
    status=mesh_configure(trim(directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
    call require_sample(status==0,'cannot configure preview device renderer')
    native_bridge_configured=.true.
    call read_consistent_env('ASTR_INSITU_TEST_PREVIEW_ISOLATION',isolation)
    call require_sample(isolation==''.or.isolation=='1','preview isolation oracle expects 1 or unset')
#ifdef ASTR_BUILD_TESTING
    if(isolation=='1') call begin_preview_state_check(options%device_budget_bytes,options%device_reserve_bytes)
#else
    call require_sample(isolation=='','preview isolation oracle requires BUILD_TESTING')
#endif
    call render_device_sample_gpu(trim(options%postprocess_transport),trim(options%rendering_pipeline), &
      trim(options%implementation_path),trim(options%pipeline_file),trim(options%products),step,t, &
      statistics_window,statistics_enabled,options%host_budget_bytes,options%device_budget_bytes, &
      options%device_reserve_bytes,options%mean_streamline_render,trim(options%streamline_seeds), &
      require_covered_means=options%mean_streamline_render,preview_flatplate=trim(flowtype)=='bl')
#ifdef ASTR_BUILD_TESTING
    if(isolation=='1') call end_preview_state_check()
#endif
#elif defined(ASTR_GPU_CPP) && defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_DEVICE_PRODUCTS)
    status=mesh_configure(trim(directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
    call require_sample(status==0,'cannot configure C++ preview device renderer')
    native_bridge_configured=.true.
    call read_consistent_env('ASTR_INSITU_TEST_PREVIEW_ISOLATION',isolation)
    call require_sample(isolation==''.or.isolation=='1','preview isolation oracle expects 1 or unset')
#ifndef ASTR_BUILD_TESTING
    call require_sample(isolation=='','preview isolation oracle requires BUILD_TESTING')
#endif
    call render_preview_device_cpp(options,step,t,isolation=='1')
#else
    call require_sample(.false.,'preview requires CUDA and Catalyst; no host fallback')
#endif
    call finish_insitu(read_only=.true.)
  end subroutine

  integer function selected_product_profile() result(profile)
    profile=0
    select case(options%products)
    case('q_surface')
      profile=1
    case('streamlines')
      profile=2
    case('q_streamlines')
      profile=3
    case('velocity_slice')
      profile=4
    case('channel_walls')
      profile=5
    case('air5_walls')
      profile=6
    case('sbli_diagnostics')
      profile=7
    case('sbli_2d')
      profile=8
    end select
  end function

  logical function output_render_repartition_allowed()
    output_render_repartition_allowed=.not.output_saved_rendering.and..not.(formal.and.enabled.and.options%render)
  end function

  subroutine configure_output_statistics(active)
    use adaptive_output, only: validate_adaptive_binding,adaptive_shared_config
    logical,intent(out) :: active
    logical :: ok
    integer :: i
    call configure_session()
    active=formal.and.enabled.and.statistics_enabled
    if(formal.and.enabled) then
      call require_sample(len_trim(options%restore_batch)==0.and.len_trim(options%batch_prefix)==0, &
        'new checkpoint cannot be combined with legacy in situ pairs')
      do i=1,options%product_count
        call validate_adaptive_binding(options%product_adaptive(i),options%product_modes(i), &
          options%product_steps(i),options%product_times(i),adaptive_shared_config,ok)
        call require_sample(ok,'unknown/invalid adaptive in-situ event/window association')
      enddo
    endif
  end subroutine

  subroutine begin_output_insitu()
    integer :: status
    if(.not.native_output.or..not.formal.or..not.enabled.or..not.options%render) return
#if defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_RESOURCE_OBSERVER)
    if(resource_observer_started) return
    status=resource_begin(int(MPI_COMM_WORLD,c_int), &
      int(options%host_budget_bytes,c_int64_t),int(options%device_budget_bytes,c_int64_t), &
      int(options%device_reserve_bytes,c_int64_t),shared_device_fixture(), &
      trim(options%output_directory)//c_null_char)
    call require_sample(status==0,'cannot initialize native resource observer')
    resource_observer_started=.true.
#endif
  end subroutine

  integer(c_int) function shared_device_fixture() result(allow)
    use commvar, only: ia,ja,ka,flowtype,lreadgrid,numq,num_species
    use parallel, only: mpisize,isize,jsize,ksize
    integer(int64) :: device_limit,host_limit
    allow=0_c_int
    device_limit=2147483648_int64; host_limit=4294967296_int64
    if(options%products=='m12_diagnostics') then
      device_limit=12884901888_int64; host_limit=17179869184_int64
    endif
    if((((options%products=='boundary_layer'.or.options%products=='m12_diagnostics').and. &
       all([ia,ja,ka]==[64,32,24])).or.options%products=='sbli_diagnostics'.or. &
       options%products=='sbli_2d').and.mpisize==4.and. &
       options%processing_backend=='device'.and.options%rendering_pipeline=='standard-device'.and. &
       options%postprocess_transport=='pinned'.and.options%device_budget_bytes<=device_limit.and. &
       options%host_budget_bytes<=host_limit.and.options%device_reserve_bytes>=1073741824_int64) allow=1_c_int
    if(options%products=='catalog_stats'.and.numq==5.and.num_species==0.and.mpisize==4.and. &
       options%processing_backend=='device'.and.options%rendering_pipeline=='standard-device'.and. &
       options%postprocess_transport=='pinned') allow=1_c_int
    if(trim(flowtype)=='tgv'.and..not.lreadgrid.and.numq==5.and.num_species==0.and. &
       all([ia,ja,ka]==32).and.mpisize==4.and.all([isize,jsize,ksize]==[2,2,1]).and. &
       options%processing_backend=='device'.and.options%rendering_pipeline=='standard-device'.and. &
       options%postprocess_transport=='pinned') allow=1_c_int
  end function

  subroutine output_render_file(path,writing,identity,budget,override,source_bytes)
    use checkpoint_state_io, only: checkpoint_state_identity
    use checkpoint_bundle, only: checkpoint_stream_at_end
    use parallel, only: mpirank
    character(*),intent(in) :: path
    logical,intent(in) :: writing,override
    integer,optional,intent(in) :: source_bytes
    type(checkpoint_state_identity),intent(in) :: identity
    integer(int64),intent(in) :: budget
    integer(int64) :: flags(3),saved_flags(3),signature(4),transport_signature(4),step,interval,origin_step
    integer(int64) :: payload_start,payload_end,payload_bytes,position
    integer(c_int64_t) :: color_mask
    real(c_real_kind) :: color_ranges(6)
    real(real_kind) :: clock(3),period,origin_time,saved_plane(6)
    character(8) :: magic
    character(8) :: envelope
    character(8) :: color_magic
    character(16) :: mode,saved_processing,saved_transport,saved_pipeline,saved_slice
    type(sample_schedule) :: restored
    logical :: rendering,same,transport_only,ok,products_same,plane_same,product_format
    integer :: unit,status,closed
    call require_sample(native_output,'native render provider needs new output')
    rendering=formal.and.enabled.and.options%render
    flags=0; signature=0; mode=''; interval=0; period=0; origin_step=0; origin_time=0
    magic='ASTRIR01'; saved_processing='host'; saved_transport=''; saved_pipeline='compatible'
    saved_slice='index'; saved_plane=0.e0_real_kind
    color_mask=0; color_ranges=0.e0_real_kind; color_magic='ASTRMC01'
    call require_sample(budget>=512,'native render scalar state budget')
    if(rendering) then
      call require_sample(budget>=1024,'native render control state budget')
      flags=[1_int64,merge(1_int64,0_int64,options%initial_frame),merge(1_int64,0_int64,options%final_frame)]
      mode=options%schedule_mode; interval=options%step_interval; period=options%time_interval
      signature=render_signature
      origin_step=render_origin_step; origin_time=render_origin_time
      call configure_render_schedule()
      magic='ASTRIR03'
      if(options%product_count>0) then
        call require_sample(budget>=512+int(options%product_count,int64)*2048,'native product control state budget')
        magic='ASTRIR04'
      endif
      if(options%slice_definition=='plane') magic='ASTRIR05'
      if(options%products=='m12_diagnostics') magic='ASTRIR06'
    endif
    if(writing) then
      status=0; closed=0
      if(mpirank==0) then
        open(newunit=unit,file=path,status='new',access='stream',form='unformatted', &
          convert='little_endian',action='write',iostat=status)
        if(status==0) then
          write(unit,iostat=status) 'ASTRIR07',0_int64
          if(status==0) inquire(unit=unit,pos=payload_start,iostat=status)
          if(status==0) write(unit,iostat=status) magic,identity%step,[identity%time,identity%dt_used,identity%dt_next], &
            flags,mode,interval,period,origin_step,origin_time,signature
          if(status==0.and.(magic=='ASTRIR03'.or.magic=='ASTRIR04'.or.magic=='ASTRIR05'.or.magic=='ASTRIR06')) &
            write(unit,iostat=status) &
            options%processing_backend,options%postprocess_transport,options%rendering_pipeline
          if(status==0.and.magic=='ASTRIR05') write(unit,iostat=status) &
            options%slice_definition,options%slice_origin,options%slice_normal
          if(status==0.and.rendering) then
            if(magic=='ASTRIR04'.or.magic=='ASTRIR06') then
              call product_state_file(unit,.true.,identity%step,identity%time,products_same,ok)
            else
              call write_schedule_state(unit,render_schedule,'native-render',identity%step,identity%time,ok)
            endif
            if(.not.ok) status=1
          endif
          if(status==0.and.magic=='ASTRIR06') then
#ifdef ASTR_WITH_CATALYST
            if(m12_color_state(0_c_int,color_mask,color_ranges)/=1) status=1
#else
            status=1
#endif
            if(status==0) write(unit,iostat=status) color_magic,color_mask,color_ranges
          endif
          if(status==0.and.rendering.and.options%product_count==0.and.magic/='ASTRIR06'.and. &
            product_failures_present()) then
            call product_state_file(unit,.true.,identity%step,identity%time,products_same,ok)
            if(.not.ok) status=1
          endif
          if(status==0) inquire(unit=unit,pos=payload_end,iostat=status)
          if(status==0) then
            call catalog_watch_state_file(unit,.true.,identity%step,real(identity%time,real64),MPI_COMM_WORLD,ok)
            if(.not.ok) status=1
          endif
          if(status==0) write(unit,pos=9,iostat=status) payload_end-payload_start
          close(unit,iostat=closed)
        endif
      endif
      call require_sample(status==0.and.closed==0,'cannot write native render control')
      return
    endif
    open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
      convert='little_endian',action='read',iostat=status)
    call require_sample(status==0,'missing native render control')
    read(unit,iostat=status) envelope,payload_bytes
    call require_sample(status==0.and.envelope=='ASTRIR07'.and.payload_bytes>0, &
      'native control requires the dynamic-product checkpoint format ASTRIR07')
    inquire(unit=unit,pos=payload_start,size=position,iostat=status)
    call require_sample(status==0.and.payload_bytes<=position-payload_start+1,'invalid native control section length')
    payload_end=payload_start+payload_bytes
    read(unit,iostat=status) magic,step
    if(status==0) call read_source_reals(unit,clock,source_bytes,status)
    if(status==0) read(unit,iostat=status) saved_flags,mode,interval
    if(status==0) call read_source_reals(unit,period,source_bytes,status)
    if(status==0) read(unit,iostat=status) origin_step
    if(status==0) call read_source_reals(unit,origin_time,source_bytes,status)
    if(status==0) read(unit,iostat=status) signature
    call require_sample(status==0,'cannot read native render control')
    call require_sample((magic=='ASTRIR01'.or.magic=='ASTRIR02'.or.magic=='ASTRIR03'.or.magic=='ASTRIR04'.or. &
      magic=='ASTRIR05'.or.magic=='ASTRIR06').and. &
      step==identity%step.and. &
      all(clock==[identity%time,identity%dt_used,identity%dt_next]),'native render clock/version mismatch')
    call require_sample(all(saved_flags>=0).and.all(saved_flags<=1),'invalid native render flags')
    if(magic=='ASTRIR02'.or.magic=='ASTRIR03'.or.magic=='ASTRIR04'.or.magic=='ASTRIR05'.or.magic=='ASTRIR06') then
      read(unit,iostat=status) saved_processing,saved_transport
      call require_sample(status==0,'cannot read device render identity')
      call require_sample(saved_flags(1)==1.and. &
        ((saved_processing=='device'.and.(saved_transport=='pinned'.or.saved_transport=='device-aware')).or. &
         ((magic=='ASTRIR03'.or.magic=='ASTRIR04').and.saved_processing=='host'.and.saved_transport=='')), &
        'invalid device render identity')
      if(magic=='ASTRIR03'.or.magic=='ASTRIR04'.or.magic=='ASTRIR05'.or.magic=='ASTRIR06') then
        read(unit,iostat=status) saved_pipeline
        call require_sample(status==0,'cannot read rendering pipeline identity')
        call require_sample(saved_pipeline=='compatible'.or. &
          (saved_processing=='device'.and.(saved_pipeline=='standard-device'.or.saved_pipeline=='direct-device')), &
          'invalid rendering pipeline identity')
      endif
    endif
    if(magic=='ASTRIR05') then
      read(unit,iostat=status) saved_slice
      if(status==0) call read_source_reals(unit,saved_plane,source_bytes,status)
      call require_sample(status==0,'cannot read physical plane identity')
      call require_sample(saved_slice=='plane'.and.all(ieee_is_finite(saved_plane)).and. &
        saved_processing=='device'.and.saved_pipeline/='compatible', 'invalid physical plane identity')
      call require_sample(abs(sum(saved_plane(4:6)**2)-1.e0_real_kind)<=8.e0_real_kind*epsilon(1.e0_real_kind).and. &
        saved_plane(3+maxloc(abs(saved_plane(4:6)),dim=1))>0.e0_real_kind,'invalid canonical plane normal')
    endif
    plane_same=saved_slice==options%slice_definition
    if(plane_same.and.saved_slice=='plane') plane_same= &
      all(saved_plane==[options%slice_origin,options%slice_normal])
    output_saved_rendering=saved_flags(1)==1
    call require_sample(ieee_is_finite(period).and.ieee_is_finite(origin_time),'nonfinite native render configuration')
    products_same=options%product_count==0
    product_format=magic=='ASTRIR04'.or.magic=='ASTRIR06'
    if(product_format) then
      if(rendering) then
        call configure_render_schedule()
      else
        call configure_product_schedules(options,0_int64,0.e0_real_kind,ok)
        call require_sample(ok,'cannot initialize disabled product configuration')
      endif
      call product_state_file(unit,.false.,identity%step,identity%time,products_same,ok,override,source_bytes)
      call require_sample(ok,'invalid native product schedule history')
    else if(saved_flags(1)==1) then
      call configure_schedule(restored,trim(mode),interval,period,origin_step,origin_time, &
        saved_flags(2)==1,saved_flags(3)==1,ok)
      call require_sample(ok,'invalid saved native render configuration')
      call restore_schedule_state(unit,restored,'native-render',identity%step,identity%time,ok,source_bytes)
      call require_sample(ok,'invalid native render schedule history')
    else
      call require_sample(all(saved_flags==0).and.mode==''.and.interval==0.and.period==0.and. &
        origin_step==0.and.origin_time==0.and.all(signature==0),'invalid empty native render state')
    endif
    if(magic=='ASTRIR06') then
      read(unit,iostat=status) color_magic,color_mask
      if(status==0) call read_source_reals(unit,color_ranges,source_bytes,status)
      call require_sample(status==0.and.color_magic=='ASTRMC01'.and.color_mask>=0.and.color_mask<=7.and. &
        all(ieee_is_finite(color_ranges)),'invalid M12 frozen color state')
    endif
    inquire(unit=unit,pos=position,iostat=status)
    call require_sample(status==0,'native render section position')
    if(.not.product_format.and.position<payload_end) then
      call product_state_file(unit,.false.,identity%step,identity%time,products_same,ok,override,source_bytes)
      call require_sample(ok,'invalid disabled legacy product history')
    endif
    inquire(unit=unit,pos=position,iostat=status)
    call require_sample(status==0.and.position==payload_end,'native render section tail')
    call catalog_watch_state_file(unit,.false.,identity%step,real(identity%time,real64),MPI_COMM_WORLD,ok)
    call require_sample(ok.and.checkpoint_stream_at_end(unit),'native dynamic-product control tail')
    close(unit,iostat=closed)
    call require_sample(closed==0,'cannot close native render control')
    same=all(saved_flags==flags).and.products_same.and.plane_same
    if(rendering.and.output_saved_rendering) call require_sample(saved_pipeline==options%rendering_pipeline, &
      'rendering pipeline restart mismatch; cross-pipeline restore is unsupported')
    if(rendering) same=same.and.mode==options%schedule_mode.and.interval==options%step_interval.and. &
      period==options%time_interval.and.all(signature==render_signature).and. &
      saved_processing==options%processing_backend.and.saved_pipeline==options%rendering_pipeline
    transport_only=.false.
    if(rendering.and.saved_processing=='device'.and.options%processing_backend=='device') then
      transport_signature=signature
      transport_signature(3)=ieor(ieor(signature(3),postprocess_transport_marker(saved_transport)), &
        postprocess_transport_marker(options%postprocess_transport))
      transport_only=all(saved_flags==flags).and.products_same.and.plane_same.and.mode==options%schedule_mode.and. &
        interval==options%step_interval.and.period==options%time_interval.and. &
        all(transport_signature==render_signature).and.saved_transport/=options%postprocess_transport.and. &
        saved_pipeline==options%rendering_pipeline
    endif
    call require_sample(same.or.override,'native render configuration differs; select explicit override')
    if(rendering.and.options%products=='m12_diagnostics') then
      call require_sample(magic=='ASTRIR06'.or.override, &
        'M12 checkpoint has no frozen color state; select explicit override to recalibrate')
      if(magic/='ASTRIR06'.or.override.or..not.(same.or.transport_only)) then
        color_mask=0; color_ranges=0.e0_real_kind
        if(mpirank==0) write(*,*) 'ASTR_INSITU_M12_COLOR_STATE explicit override: recalibrating display ranges'
      endif
#ifdef ASTR_WITH_CATALYST
      call require_sample(m12_color_state(1_c_int,color_mask,color_ranges)==1,'cannot restore M12 frozen color state')
#else
      call require_sample(.false.,'M12 display restoration requires Catalyst')
#endif
    endif
    if(rendering) then
      if(same.or.(override.and.transport_only)) then
        if(.not.product_format) then
          render_schedule=restored
          call resume_schedule(render_schedule,ok)
          call require_sample(ok,'cannot resume native render schedule')
        endif
        render_origin_step=origin_step; render_origin_time=origin_time
      else
        render_origin_step=identity%step; render_origin_time=identity%time
        if(.not.product_format.or.options%product_count==0) then
          render_configured=.false.
          call configure_render_schedule()
        endif
        output_render_initial=options%initial_frame
      endif
    endif
    output_render_step=identity%step; output_render_time=identity%time
    output_render_restored=.true.
  end subroutine

  integer(int64) function postprocess_transport_marker(mode) result(marker)
    character(*),intent(in) :: mode
    marker=0
    if(mode=='pinned') marker=int(z'50494E4E45444643',int64)
    if(mode=='device-aware') marker=int(z'4445564157415245',int64)
  end function

  subroutine complete_output_insitu(step,t,final)
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    logical,intent(in) :: final
    if(.not.native_output.or..not.formal.or..not.enabled.or..not.options%render.or..not.final) return
    if(output_render_finalized) return
    call render_native_if_due(step,t,.true.)
    output_render_finalized=.true.
  end subroutine

  subroutine output_statistics_file(path,writing,identity,budget,allow_repartition)
    use commvar, only: ia,ja,ka,im,jm,km,use_gpu,nondimen,lihomo,ljhomo,lkhomo,lreadgrid,ninit,flowtype
    use parallel, only: ig0,jg0,kg0
    use checkpoint_state_io, only: checkpoint_state_identity,checkpoint_state_transfer,allocate_checkpoint_buffer
#ifdef _CUDA
    use insitu_statistics_gpu, only: pack_statistics_gpu_state,unpack_statistics_gpu_state
#endif
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    logical,optional,intent(in) :: allow_repartition
    type(checkpoint_state_identity),intent(in) :: identity
    integer(int64),intent(in) :: budget
    type(checkpoint_state_identity) :: stored
    type(velocity_statistics) :: region
    integer(int64) :: metadata(38),remaining,segment(21)
    real(real_kind),allocatable :: values(:,:,:,:),native_values(:,:,:,:)
    real(real_kind) :: regional_values(34)
    character(64) :: geometry_code
    logical :: ok,all_ok,native,permit
    integer :: i,j,k,status,role,extent(3),grid_source
    call require_sample(formal.and.enabled.and.statistics_enabled,'statistics provider is not active')
    if(options%products=='catalog_stats') then
      call selected_runtime_file(path,writing,identity,budget,allow_repartition)
      statistics_step=identity%step;statistics_time=identity%time
      if(.not.writing) output_statistics_restored=.true.
      return
    endif
    permit=.false.
    if(present(allow_repartition)) permit=allow_repartition
    if(options%products=='air5_walls') then
      call require_sample(.not.permit,'wall scalar statistics repartition is not supported')
      call wall_statistics_file(path,writing,identity,budget,statistics_window, &
        options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes,.true., &
        options%air5_volume_statistics,options%wall_separation,options%postprocess_transport)
      if(options%air5_volume_statistics) call air5_statistics_file(path,writing,identity,budget,statistics_window, &
        options%air5_volume_reduction)
      statistics_step=identity%step; statistics_time=identity%time
      if(.not.writing) output_statistics_restored=.true.
      return
    endif
    if(options%products=='channel_walls') &
      call require_sample(.not.permit,'wall scalar statistics repartition is not supported')
    native=native_device_statistics()
    extent=insitu_owned_counts()
    role=3
    if(native) role=4
    call admit_statistics_host()
    ! Reserve room for a possible compiler packing temporary of the same size.
    call require_sample(budget>=2_int64*real_bytes*int(im+1,int64)*(jm+1)*(km+1)*34+4096, &
      'statistics checkpoint host buffer budget')
    call allocate_checkpoint_buffer([im,jm,km],0,34,budget,values,remaining,MPI_COMM_WORLD)
    metadata=0
    segment=0
    values=0.e0_real_kind
    if(writing) then
      call require_sample(statistics_step==identity%step.and.statistics_time==identity%time, &
        'statistics and completed flow identities differ')
      call pack_velocity_state(regional_statistics,regional_values,ok)
      call require_sample(ok,'cannot pack regional statistics')
      metadata(1:4)=[1_int64,int(merge(1,0,native),int64),identity%step,real_to_word(identity%time)]
      metadata(5:38)=real_to_word(regional_values)
      grid_source=0
      if(lreadgrid) grid_source=1
      if(trim(flowtype)=='bl'.and.ninit==2) grid_source=2
      segment(1:13)=[1_int64,int(merge(1,0,statistics_segment_known),int64),statistics_segment_step, &
        real_to_word(statistics_segment_time),real_to_word(statistics_window(1)),real_to_word(statistics_window(2)), &
        int(statistics_parent_bytes,int64),statistics_parent_time, &
        int(merge(1,0,lihomo)+merge(2,0,ljhomo)+merge(4,0,lkhomo),int64), &
        int(merge(0,1,nondimen),int64),1_int64,1_int64,int(grid_source,int64)]
      geometry_code=statistics_geometry_code
      do i=1,8
        read(geometry_code(8*i-7:8*i),'(z8)') segment(13+i)
      enddo
      values=0.e0_real_kind
      if(native) then
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
        allocate(native_values(extent(1),extent(2),extent(3),34),stat=status)
        call require_sample(status==0,'cannot allocate contiguous native statistics download')
        call pack_statistics_gpu_state(native_values,ok)
        call require_sample(ok,'cannot pack native point statistics')
        values(1:extent(1),1:extent(2),1:extent(3),:)=native_values
        deallocate(native_values)
#endif
      else
        call require_sample(allocated(point_statistics),'point statistics not initialized')
        all_ok=.true.
        do k=0,km
          do j=0,jm
            do i=0,im
              call pack_velocity_state(point_statistics(i,j,k),values(i+1,j+1,k+1,:),ok)
              all_ok=all_ok.and.ok
            enddo
          enddo
        enddo
        call require_sample(all_ok,'cannot pack point statistics')
      endif
    endif
    stored=identity
    call checkpoint_state_transfer(path,writing,.true.,[ia,ja,ka]+1,[ig0,jg0,kg0], &
      [im,jm,km],0,values,stored,remaining,MPI_COMM_WORLD,role=role,metadata=metadata,allow_repartition=permit, &
      statistics_segment=segment)
    if(writing) then
      if(options%products=='channel_walls') call wall_statistics_file(path,.true.,identity,budget,statistics_window, &
        options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes,.false., &
        device_transport=options%postprocess_transport)
      return
    endif
    call require_sample(stored%step==identity%step.and.stored%time==identity%time.and. &
      stored%dt_used==identity%dt_used.and.stored%dt_next==identity%dt_next,'statistics file clock mismatch')
    call require_sample(all(metadata(1:4)==[1_int64,int(merge(1,0,native),int64), &
      identity%step,real_to_word(identity%time)]),'statistics metadata identity mismatch')
    statistics_segment_known=.false.
    call require_sample(segment(1)==0.or.segment(1)==1,'unsupported velocity statistics segment version')
    if(segment(1)==1) then
      call require_sample(segment(2)==0.or.segment(2)==1,'invalid velocity statistics segment origin flag')
      statistics_segment_known=segment(2)==1
      statistics_segment_step=segment(3)
      statistics_segment_time=word_to_real(segment(4))
      statistics_parent_bytes=int(segment(7))
      statistics_parent_time=segment(8)
      call require_sample(statistics_segment_step>=0.and.statistics_segment_step<=identity%step.and. &
        ieee_is_finite(statistics_segment_time).and.statistics_segment_time>=0.e0_real_kind.and. &
        statistics_segment_time<=identity%time.and. &
        (statistics_parent_bytes==4.or.statistics_parent_bytes==8),'invalid velocity statistics segment clock')
    endif
    regional_values=word_to_real(metadata(5:38))
    call unpack_velocity_state(regional_values,region,identity%time,statistics_window(1),statistics_window(2),ok)
    call require_sample(ok,'cannot restore regional statistics')
    if(native) then
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
      allocate(native_values(extent(1),extent(2),extent(3),34),stat=status)
      call require_sample(status==0,'cannot allocate contiguous native statistics restore')
      native_values=values(1:extent(1),1:extent(2),1:extent(3),:)
      call unpack_statistics_gpu_state(native_values,identity%time,statistics_window,ok)
      call require_sample(ok,'cannot restore native point statistics')
      deallocate(native_values)
#endif
    else
      call require_sample(.not.allocated(point_statistics),'point statistics already initialized before restore')
      allocate(point_statistics(0:im,0:jm,0:km),stat=status)
      call require_sample(status==0,'cannot allocate restored point statistics')
      all_ok=.true.
      do k=0,km
        do j=0,jm
          do i=0,im
            call unpack_velocity_state(values(i+1,j+1,k+1,:),point_statistics(i,j,k), &
              identity%time,statistics_window(1),statistics_window(2),ok)
            all_ok=all_ok.and.ok
          enddo
        enddo
      enddo
      call require_sample(all_ok,'cannot restore point statistics')
    endif
    regional_statistics=region
    statistics_step=identity%step
    statistics_time=identity%time
    output_statistics_restored=.true.
    if(options%products=='channel_walls') call wall_statistics_file(path,.false.,identity,budget,statistics_window, &
      options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes,.false., &
      device_transport=options%postprocess_transport)
  end subroutine

  logical function native_device_statistics()
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    use commvar, only: use_gpu
    native_device_statistics=formal.and.enabled.and.statistics_enabled.and.use_gpu.and. &
      options%products/='air5_walls'.and.options%products/='catalog_stats'
#else
    native_device_statistics=.false.
#endif
  end function

  subroutine require_sample(ok,message)
    logical,intent(in) :: ok
    character(*),intent(in) :: message
    integer :: bad,any_bad,ierr,ignored
    bad=merge(0,1,ok)
    call MPI_Allreduce(bad,any_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS.or.any_bad/=0) then
      write(*,'(A)') 'ASTR INSITU SAMPLE ERROR: '//message
      call MPI_Abort(MPI_COMM_WORLD,1,ignored)
    endif
  end subroutine

  subroutine configure_session()
    use commvar, only: use_gpu,lrestart,lreadgrid,flowtype,ndims,ia,ja,ka,hm,difschm,conschm, &
      numq,num_species,nondimen,jm
    use bc, only: bctype
    use parallel, only: mpirank,mpisize,isize,jsize,ksize
    use boundary_high_order, only: high_order_wall_enabled
#ifdef _CUDA
    use insitu_statistics_gpu, only: configure_statistics_device_budget
    use case_capability_gpu, only: gpu_profile_mp_ld_flatplate_supported,gpu_sbli_insitu_supported
#endif
#ifdef ASTR_GPU_CPP
    use insitu_wall_runtime_cpp, only: sbli_insitu_cpp_supported
    use insitu_m12_cpp, only: profile_insitu_cpp_supported,m12_diagnostic_layout_supported
#endif
    character(1024) :: filename,message
    character(16) :: entry_command
    integer :: ierr,i,status
    integer(int64) :: view_signature(2)
    real(c_real_kind) :: view_values(19)
    logical :: ok,channel_wall,air5_wall,curve_tgv,device_demo,device_wall,device_plane,device_curve_q,device_air5_wall
    logical :: cartesian_high_wall
    logical :: device_curve_trace,device_curve_demo,device_boundary_layer,device_m12_hd,device_preview_bl,device_sbli
#ifdef ASTR_WITH_CATALYST
    interface
      integer(c_int) function add_streamline_view(index,id,velocity,seeds,color,values) &
          bind(C,name='astr_insitu_streamline_view_add')
        import c_int,c_real_kind,c_char
        integer(c_int),value :: index
        character(c_char),intent(in) :: id(*),velocity(*),seeds(*),color(*)
        real(c_real_kind),intent(in) :: values(*)
      end function
    end interface
#endif
    if(session_checked) return
    native_output=.true.
    call read_consistent_env('ASTR_INSITU_CONFIG',filename)
    if(len_trim(filename)>0) then
      call get_command_argument(1,entry_command)
      call read_insitu_options_collective(trim(filename),MPI_COMM_WORLD,options,ok,message, &
        native_products=trim(entry_command)/='insitu-preview')
      call require_sample(ok,trim(message))
      formal=.true.
      enabled=options%enabled
      configured=.true.
      statistics_configured=.true.
      oracle_io=.false.
      if(enabled) then
        if(options%products=='catalog_stats') then
          call require_sample(numq==5.and.num_species==0.and.ndims==3, &
            'selected-time statistics require five nonreacting variables; read-grid geometry is checked before sampling')
          call require_sample(options%processing_backend/='device'.or.use_gpu, &
            'device selected-time statistics require usegpu=t')
          statistics_enabled=options%statistics;statistics_window=options%statistics_window
          statistics_host_limit=options%host_budget_bytes
          call configure_selected_runtime(statistics_window,options%host_budget_bytes, &
            options%device_budget_bytes,options%device_reserve_bytes,ok)
          call require_sample(ok,'cannot configure selected-time statistics')
          if(options%render) call configure_selected_render()
          prefix=trim(options%output_directory)//'/sample';session_checked=.true.
          return
        endif
        device_preview_bl=trim(entry_command)=='insitu-preview'.and.trim(flowtype)=='bl'.and. &
          all([ia,ja,ka]==[450,130,96]).and.options%products=='streamlines'.and.options%view_count>0
        if(options%view_count>0) then
          call require_sample(trim(entry_command)=='insitu-preview'.or.options%view_count==1, &
            'formal rendering requires one explicitly selected streamline view, not a preview batch')
          do i=1,options%view_count
            if(device_preview_bl) then
              call require_sample(options%views(i)%velocity=='instantaneous'.and. &
                (options%views(i)%seeds=='bl-layered64'.or.options%views(i)%seeds=='bl-layered256'), &
                'M12 preview admits instantaneous layered64/256 views only')
            else
              call require_sample(options%views(i)%seeds=='line16'.or.options%views(i)%seeds=='tgv-stratified', &
                'TGV views require line16 or tgv-stratified seeds')
            endif
          enddo
          call require_sample(device_preview_bl.or.(trim(flowtype)=='tgv'.and.all(bctype==1).and. &
            all([ia,ja,ka]==32)),'streamline views require admitted TGV or read-only M12 state')
#ifdef ASTR_WITH_CATALYST
          do i=1,options%view_count
            view_values=[options%views(i)%camera,options%views(i)%focal,options%views(i)%up, &
              options%views(i)%scale,options%views(i)%bounds,options%views(i)%range,options%views(i)%width]
            status=add_streamline_view(int(i-1,c_int),trim(options%views(i)%id)//c_null_char, &
              trim(options%views(i)%velocity)//c_null_char,trim(options%views(i)%seeds)//c_null_char, &
              trim(options%views(i)%color)//c_null_char,view_values)
            call require_sample(status==0,'cannot configure strict streamline views')
          enddo
#else
          call require_sample(.false.,'streamline views require a strict Catalyst device build')
#endif
        endif
        device_demo=options%processing_backend=='device'.and.options%products=='tgv256_demo'
        device_curve_demo=options%processing_backend=='device'.and.options%products=='curve_demo'
        device_m12_hd=options%processing_backend=='device'.and.options%products=='m12_diagnostics'
        device_sbli=options%processing_backend=='device'.and. &
          (options%products=='sbli_diagnostics'.or.options%products=='sbli_2d')
        device_boundary_layer=options%processing_backend=='device'.and. &
          (options%products=='boundary_layer'.or.device_m12_hd.or.device_preview_bl.or.device_sbli)
        device_wall=options%processing_backend=='device'.and.options%products=='channel_walls'
        device_air5_wall=options%processing_backend=='device'.and.options%products=='air5_walls'
        device_plane=options%processing_backend=='device'.and.options%slice_definition=='plane'
        ! Preserve the old periodic CURVE slice provider without a second geometry definition.
        if(trim(entry_command)/='insitu-preview'.and.lreadgrid.and.options%products=='velocity_slice'.and. &
          .not.options%statistics.and.options%processing_backend=='device') device_plane=.true.
        device_curve_q=options%processing_backend=='device'.and.lreadgrid.and. &
          (options%products=='q_surface'.or.device_curve_demo)
        device_curve_trace=options%processing_backend=='device'.and.lreadgrid.and. &
          (options%products=='streamlines'.or.device_curve_demo)
        if(options%streamline_seeds=='tgv-stratified') call require_sample( &
          trim(flowtype)=='tgv'.and.all(bctype==1), &
          'tgv-stratified seeds currently require periodic TGV; wall/inflow presets remain separate')
        if(device_curve_demo) call require_sample(lreadgrid.and. &
          (all([ia,ja,ka]==32).or.all([ia,ja,ka]==64).or.all([ia,ja,ka]==128).or. &
           (all([ia,ja,ka]==256).and.mpisize==2.and.all([isize,jsize,ksize]==[2,1,1]))).and. &
          .not.options%statistics,'CURVE demonstration requires bounded 32^3/64^3/128^3 or 256^3 NP=2 x without statistics')
        if(options%processing_backend=='device') then
#ifdef ASTR_INSITU_DEVICE_PRODUCTS
          if(device_wall) then
            call require_sample(use_gpu.and. &
              ((trim(flowtype)=='channel'.and..not.lreadgrid.and.all([ia,ja,ka]==16)).or. &
               (trim(flowtype)=='tgv'.and.lreadgrid.and.all([ia,ja,ka]==32))).and. &
              all(bctype==[1,1,41,41,1,1]).and.numq==5.and.num_species==0.and. &
              nondimen.and.ndims==3.and.mpisize<=2.and.hm>=3.and.trim(difschm)=='643e'.and. &
              trim(conschm)=='643e', &
              'device wall products require bc41 channel 16^3 or CURVE TGV 32^3 NP=1/2')
          elseif(device_air5_wall) then
            call require_sample(use_gpu.and.trim(flowtype)=='air5hbl'.and..not.lreadgrid.and. &
              all([ia,ja,ka]==16).and.all(bctype==[11,50,41,51,1,1]).and.numq==11.and.num_species==5.and. &
              .not.nondimen.and.ndims==3.and.mpisize<=2.and.hm>=3.and.jm>=2.and. &
              trim(difschm)=='643e'.and.trim(conschm)=='643e', &
              'device AIR5 wall products require noncatalytic Cartesian HBL 16^3 NP=1/2')
          elseif(device_boundary_layer) then
#ifdef _CUDA
            if(device_sbli) then
              call require_sample(gpu_sbli_insitu_supported().and..not.options%statistics, &
                'SBLI device products require explicit MP7-LD joint NSCBC and NP=1/2/4 x-slab')
            elseif(device_preview_bl) then
              call require_sample(gpu_profile_mp_ld_flatplate_supported().and. &
                all(bctype==[11,21,41,50,1,1]).and.mpisize==2.and.all([isize,jsize,ksize]==[2,1,1]).and. &
                options%rendering_pipeline=='standard-device'.and.options%postprocess_transport=='pinned'.and. &
                .not.options%statistics,'M12 preview requires original NP=2 x, pinned standard-device and no means')
            elseif(device_m12_hd) then
              call require_sample(gpu_profile_mp_ld_flatplate_supported().and. &
                m12_diagnostic_layout_supported().and..not.options%statistics, &
                'M12 HD requires an admitted x-slab diagnostic grid without volume statistics')
            else
              call require_sample(gpu_profile_mp_ld_flatplate_supported().and. &
                all([ia,ja,ka]==[64,32,24]).and.mpisize<=4.and..not.options%statistics, &
                'boundary_layer products require the approved 64x32x24 MP-LD profile short fixture')
            endif
#elif defined(ASTR_GPU_CPP)
            if(device_sbli) then
              call require_sample(sbli_insitu_cpp_supported().and..not.options%statistics, &
                'C++ SBLI products require the existing FP64 MP7-LD joint-NSCBC x-slab layout')
            elseif(device_m12_hd) then
              call require_sample(profile_insitu_cpp_supported().and.m12_diagnostic_layout_supported().and. &
                .not.options%statistics,'C++ M12 products require the existing MP7-LD x-slab diagnostic layout without means')
            elseif(device_preview_bl) then
              call require_sample(profile_insitu_cpp_supported().and. &
                all(bctype==[11,21,41,50,1,1]).and.mpisize==2.and.all([isize,jsize,ksize]==[2,1,1]).and. &
                options%rendering_pipeline=='standard-device'.and.options%postprocess_transport=='pinned'.and. &
                .not.options%statistics,'C++ M12 preview requires original NP=2 x, pinned standard-device and no means')
            else
              call require_sample(profile_insitu_cpp_supported().and.all([ia,ja,ka]==[64,32,24]).and. &
                mpisize<=4.and..not.options%statistics,'C++ boundary-layer products require the existing 64x32x24 profile fixture')
            endif
#else
            call require_sample(.false.,'boundary_layer products require CUDA; no fallback')
#endif
          else
            call require_sample(use_gpu.and.trim(flowtype)=='tgv'.and. &
              (.not.lreadgrid.or.device_plane.or.device_curve_q.or.device_curve_trace).and. &
              (all([ia,ja,ka]==32).or.device_curve_demo.or.(device_demo.and.all([ia,ja,ka]==256))).and. &
              (all(bctype==1).or.((device_curve_trace.or.device_curve_q).and.all(bctype==[1,1,41,41,1,1]))).and. &
              numq==5.and.num_species==0.and.nondimen.and. &
              ndims==3.and.(mpisize<=2.or.(mpisize==4.and..not.lreadgrid.and. &
                all([isize,jsize,ksize]==[2,2,1]))).and.hm>=3.and.trim(difschm)=='643e', &
              'device products require 32^3 TGV or explicit 256^3 render-only demonstration')
            if(device_curve_q) call require_sample(.not.options%statistics.and. &
              options%rendering_pipeline/='compatible', &
              'CURVE device Q requires strict rendering without statistics for this gate')
            if(device_curve_trace) call require_sample(options%rendering_pipeline/='compatible', &
              'CURVE device streamlines require strict physical-coordinate rendering')
            if(device_demo) call require_sample(all([ia,ja,ka]==256).and.mpisize==2.and. &
              all([isize,jsize,ksize]==[2,1,1]).and..not.options%statistics, &
              'device demonstration requires 256^3 TGV NP=2 x partition without statistics')
            call require_sample(device_plane.or.(options%slice_axis=='z'.and.options%slice_index==4), &
              'device slice currently requires the approved z node 4 preset')
          endif
#else
          call require_sample(.false., &
            'IS8 device processing is not connected to the native product bridge yet; no host fallback')
#endif
        endif
        channel_wall=nonreacting_wall_candidate().and.options%products=='channel_walls'
        cartesian_high_wall=channel_wall.and.trim(flowtype)=='channel'.and.high_order_wall_enabled
        air5_wall=trim(flowtype)=='air5hbl'.and.options%products=='air5_walls'
        curve_tgv=lreadgrid.and.trim(flowtype)=='tgv'.and.numq==5.and.num_species==0.and. &
          nondimen.and.(all([ia,ja,ka]==32).or.device_curve_demo).and. &
          (all(bctype==1).or.channel_wall.or.device_curve_trace.or.device_curve_q).and.mpisize<=2.and. &
          hm>=3.and.trim(difschm)=='643e'
        call require_sample((trim(flowtype)=='tgv'.or.channel_wall.or.air5_wall.or.device_boundary_layer).and.ndims==3.and. &
          (.not.lreadgrid.or.curve_tgv.or.device_boundary_layer.or.cartesian_high_wall), &
          'formal in situ requires a supported Cartesian candidate or 32^3 periodic CURVE TGV NP=1/2')
        if(channel_wall) call require_sample( &
          (options%derivative_backend=='cpu'.or.device_wall).and.numq==5.and.num_species==0.and.nondimen.and. &
          all(bctype==[1,1,41,41,1,1]).and.max(ia,ja,ka)<=32.and.jm>=2.and.mpisize<=2.and. &
          trim(difschm)=='643e','channel wall candidate requires bc41 <=32 NP=1/2 and an admitted wall provider')
        call require_sample(options%products/='channel_walls'.or.channel_wall, &
          'channel_walls product requires a channel or approved CURVE wall TGV solver')
        call require_sample(options%products/='air5_walls'.or.air5_wall, &
          'air5_walls product requires an AIR5 HBL solver')
        if(air5_wall) call require_sample((options%derivative_backend=='cpu'.or.device_air5_wall).and. &
          numq==11.and.num_species==5.and..not.nondimen.and.all(bctype==[11,50,41,51,1,1]).and. &
          max(ia,ja,ka)<=32.and.jm>=2.and.mpisize<=2.and.trim(difschm)=='643e', &
          'AIR5 wall candidate requires noncatalytic Cartesian HBL <=32 NP=1/2')
        if(options%render) then
          if(options%product_count>0) call require_sample(device_m12_hd.or.device_sbli.or.(.not.lreadgrid.and.all(bctype==1).and. &
            trim(flowtype)=='tgv'.and.numq==5.and.num_species==0.and.nondimen), &
            'independent product clocks require the admitted periodic Cartesian TGV products')
#ifdef ASTR_WITH_CATALYST
          call require_sample(mesh_pipeline_available(trim(options%rendering_pipeline)//c_null_char)==1, &
            'selected rendering pipeline is not built/admitted; no compatible fallback')
#endif
          if(options%derivative_backend=='gpu'.and..not.device_wall.and..not.device_air5_wall.and. &
            .not.device_curve_trace.and..not.device_boundary_layer) &
            call require_sample(use_gpu.and. &
            (mpisize<=2.or.(.not.lreadgrid.and.mpisize==4.and.all([isize,jsize,ksize]==[2,2,1]))).and. &
            (all([ia,ja,ka]==32).or.(device_demo.and.all([ia,ja,ka]==256))).and. &
            (all(bctype==1).or.(device_curve_q.and.all(bctype==[1,1,41,41,1,1]))).and. &
            hm>=3.and.trim(difschm)=='643e', &
            'GPU in-situ derivative candidate requires 32^3 periodic 643e TGV NP=1/2 or NP=4 (2x2x1)')
          if(options%products=='velocity_slice'.and..not.device_plane) call require_sample(options%slice_index<32, &
            'index-plane slice requires a global node index below 32')
#ifdef ASTR_WITH_CATALYST
          call require_sample(use_gpu,'native EGL rendering requires GPU solver binding')
#else
          call require_sample(.false.,'formal rendering requires ASTR_WITH_CATALYST=ON')
#endif
        endif
        if(native_output) then
          call require_sample(.not.lrestart.and.len_trim(options%restore_batch)==0.and.len_trim(options%batch_prefix)==0, &
            'new checkpoint cannot be combined with legacy in situ pairs')
        else
          call require_sample(lrestart.eqv.(len_trim(options%restore_batch)>0), &
            'formal restart requires both lrestart=t and restore_batch')
        endif
        if(len_trim(options%restore_batch)>0.or.len_trim(options%batch_prefix)>0) then
          call require_sample(paired_supported(),'formal pairs require supported TGV HDF exact checkpoints')
        endif
        statistics_enabled=options%statistics
        statistics_window=options%statistics_window
        statistics_host_limit=options%host_budget_bytes
        call require_sample(len_trim(options%output_directory)+7<len(prefix),'output path exceeds capacity')
        prefix=trim(options%output_directory)//'/sample'
        if(use_gpu) then
          call require_sample(options%device_budget_bytes>0,'GPU statistics require an explicit device budget')
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
          call configure_statistics_device_budget(options%device_budget_bytes,options%device_reserve_bytes,ok)
          call require_sample(ok,'invalid statistics device budget')
#endif
        endif
        if(native_output.and.options%render) then
          render_signature=0; ok=.true.
          if(mpirank==0) then
            call file_fingerprint(trim(options%pipeline_file),render_signature(1),render_signature(2),ok)
            if(ok) call file_fingerprint(trim(options%implementation_path)//'/libcatalyst-paraview.so', &
              render_signature(3),render_signature(4),ok)
          endif
          call require_sample(ok,'cannot fingerprint native render pipeline/backend')
          ! Domain-separate the optional algorithm in the existing configuration fingerprint.
          if(options%derivative_backend=='gpu') render_signature(2)= &
            ieor(render_signature(2),int(z'4750554445524956',int64))
          if(options%processing_backend=='device') then
            render_signature(2)=ieor(render_signature(2),int(z'44455650524F4453',int64))
            render_signature(3)=ieor(render_signature(3),postprocess_transport_marker(options%postprocess_transport))
          endif
          if(options%rendering_pipeline=='standard-device') render_signature(2)= &
            ieor(render_signature(2),int(z'5354414E44415244',int64))
          if(options%rendering_pipeline=='direct-device') render_signature(2)= &
            ieor(render_signature(2),int(z'4449524543545244',int64))
          if(selected_product_profile()>0) render_signature(4)= &
            ieor(render_signature(4),int(selected_product_profile(),int64))
          if(options%wall_mean_render) render_signature(4)=ieor(render_signature(4),int(z'57414C4C4D45414E',int64))
          if(options%mean_streamline_render) render_signature(4)=ieor(render_signature(4),int(z'4D45414E54524143',int64))
          if(options%streamline_seeds=='tgv-stratified') &
            render_signature(4)=ieor(render_signature(4),int(z'5447565345454431',int64))
          if(len_trim(options%streamline_views_file)>0) then
            if(mpirank==0) call file_fingerprint(trim(options%streamline_views_file), &
              view_signature(1),view_signature(2),ok)
            call require_sample(ok,'cannot fingerprint selected streamline views')
            if(mpirank==0) then
              render_signature(3)=ieor(render_signature(3),view_signature(1))
              render_signature(4)=ieor(render_signature(4),view_signature(2))
            endif
          endif
          if(device_boundary_layer) render_signature(4)=ieor(render_signature(4),int(z'424C505245534554',int64))
          if(options%products=='velocity_slice') then
            if(device_plane) then
              render_signature(4)=ieor(render_signature(4),int(z'50485953504C414E',int64))
            else
              render_signature(4)=ieor(render_signature(4), &
                ishft(int(options%slice_index,int64),8)+ishft(int(index('xyz',trim(options%slice_axis)),int64),16))
            endif
          endif
          call MPI_Bcast(render_signature,4,MPI_INTEGER8,0,MPI_COMM_WORLD,ierr)
          call require_sample(ierr==MPI_SUCCESS,'native render signature broadcast')
        endif
      endif
    endif
    session_checked=.true.
  end subroutine

  subroutine configure_selected_render()
    use commvar, only: use_gpu
    use parallel, only: mpirank
    integer :: ierr
    logical :: ok
    call require_sample(use_gpu.and.options%processing_backend=='device', &
      'selected-time catalog rendering requires a GPU-bound solver and device processing')
#ifdef ASTR_WITH_CATALYST
    call require_sample(mesh_pipeline_available(trim(options%rendering_pipeline)//c_null_char)==1, &
      'selected-time catalog rendering requires a built strict device pipeline')
    render_signature=0;ok=.true.
    if(mpirank==0) then
      call file_fingerprint(trim(options%pipeline_file),render_signature(1),render_signature(2),ok)
      if(ok) call file_fingerprint(trim(options%implementation_path)//'/libcatalyst-paraview.so', &
        render_signature(3),render_signature(4),ok)
    endif
    call require_sample(ok,'cannot fingerprint selected-time render pipeline/backend')
    render_signature(2)=ieor(render_signature(2),int(z'53454C4543545244',int64))
    render_signature(3)=ieor(render_signature(3),postprocess_transport_marker(options%postprocess_transport))
    if(options%rendering_pipeline=='direct-device') &
      render_signature(4)=ieor(render_signature(4),int(z'4449524543545244',int64))
    call MPI_Bcast(render_signature,4,MPI_INTEGER8,0,MPI_COMM_WORLD,ierr)
    call require_sample(ierr==MPI_SUCCESS,'selected-time render signature broadcast')
#else
    call require_sample(.false.,'selected-time catalog images require ASTR_WITH_CATALYST=ON')
#endif
  end subroutine

  subroutine paired_inventory(files)
    use commvar, only: use_gpu
    use parallel, only: isize,jsize,ksize
    character(96),allocatable,intent(out) :: files(:)
    integer :: r,n
    n=isize*jsize*ksize
    allocate(files(2+2*n))
    files(1)='flowfield.h5'
    files(2)='auxiliary.txt'
    do r=0,n-1
      write(files(3+2*r),'("restart_q.rank",I8.8,".bin")') r
      if(.not.use_gpu) write(files(3+2*r),'("insitu_cpu_q.rank",I8.8,".bin")') r
      write(files(4+2*r),'("statistics.rank",I8.8,".bin")') r
    enddo
  end subroutine

  logical function paired_supported() result(supported)
    use commvar, only: use_gpu,flowtype,numq,num_species,iomode,lwsequ,lavg,ia,ja,ka, &
      lreadgrid,conschm,difschm,rkscheme
    use bc, only: bctype
    supported=(use_gpu.or.formal).and.trim(flowtype)=='tgv'.and.numq==5.and.num_species==0.and. &
      iomode=='h'.and..not.lwsequ.and..not.lavg.and..not.lreadgrid.and. &
      all([ia,ja,ka]==32).and.all(bctype==1).and.trim(conschm)=='643e'.and. &
      trim(difschm)=='643e'.and.trim(rkscheme)=='rk3'
  end function

  function paired_backend() result(name)
    use commvar, only: use_gpu
    character(32) :: name
    name='tgv-insitu-paired-v1'
    if(.not.use_gpu) name='tgv-insitu-cpu-paired-v1'
  end function

  subroutine capture_insitu_cpu_checkpoint()
    use commvar, only: use_gpu,nstep,feqchkpt
    use commarray, only: q
    integer :: status
    if(use_gpu.or..not.formal.or..not.enabled) return
    if(len_trim(options%batch_prefix)==0.or.nstep==0) return
    if(mod(nstep,feqchkpt)/=0) return
    call require_sample(.not.allocated(cpu_checkpoint_q),'CPU paired snapshot already pending')
    call admit_statistics_host()
    allocate(cpu_checkpoint_q,source=q,stat=status)
    call require_sample(status==0,'cannot allocate CPU paired snapshot')
  end subroutine

  subroutine cpu_checkpoint_file(path,writing)
    use commvar, only: nstep,time,deltat,ia,ja,ka,im,jm,km,hm,numq,lfilter, &
      diffterm,nondimen,const2,const6,reynolds,prandtl,flowtype,conschm,difschm,rkscheme
    use commarray, only: q
    use parallel, only: mpirank,isize,jsize,ksize,ig0,jg0,kg0
    use bc, only: bctype,twall
    use iso_fortran_env, only: iostat_end
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    integer(int32) :: header(26),saved_header(26)
    real(real_kind) :: parameters(12),saved_parameters(12)
    character(32) :: names(4),saved_names(4)
    character(8) :: magic
    integer(int64) :: step
    integer :: unit,status,closed
    character :: trailing
    header=[1,ia,ja,ka,im,jm,km,hm,numq,isize,jsize,ksize,mpirank,ig0,jg0,kg0, &
      merge(1,0,lfilter),merge(1,0,diffterm),merge(1,0,nondimen),bctype,8]
    parameters=[time,deltat,const2,const6,reynolds,prandtl,twall]
    names=[character(32) :: flowtype,conschm,difschm,rkscheme]
    if(writing) then
      call require_sample(allocated(cpu_checkpoint_q),'missing pre-filter CPU snapshot')
      call require_sample(all(ieee_is_finite(cpu_checkpoint_q)),'nonfinite CPU checkpoint')
      open(newunit=unit,file=path,status='new',access='stream',form='unformatted', &
        convert='little_endian',iostat=status)
      call require_sample(status==0,'cannot create CPU exact checkpoint')
      write(unit,iostat=status) 'ASTRCQ01',header,int(nstep,int64),parameters,names,cpu_checkpoint_q
      call require_sample(status==0,'cannot write CPU exact checkpoint')
    else
      open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
        convert='little_endian',iostat=status)
      call require_sample(status==0,'cannot open CPU exact checkpoint')
      read(unit,iostat=status) magic,saved_header,step,saved_parameters,saved_names
      call require_sample(status==0,'truncated CPU checkpoint header')
      call require_sample(magic=='ASTRCQ01'.and.all(saved_header==header).and.step==nstep.and. &
        all(saved_parameters==parameters).and.all(saved_names==names),'CPU exact checkpoint metadata mismatch')
      call admit_statistics_host()
      allocate(cpu_checkpoint_q, mold=q,stat=status)
      call require_sample(status==0,'cannot allocate CPU restore buffer')
      read(unit,iostat=status) cpu_checkpoint_q
      call require_sample(status==0,'truncated CPU exact checkpoint')
      read(unit,iostat=status) trailing
      call require_sample(status==iostat_end,'oversized CPU exact checkpoint')
      call require_sample(all(ieee_is_finite(cpu_checkpoint_q)),'nonfinite CPU checkpoint')
      q=cpu_checkpoint_q
    endif
    close(unit,iostat=closed)
    call require_sample(closed==0,'cannot close CPU exact checkpoint')
    deallocate(cpu_checkpoint_q)
  end subroutine

  subroutine restore_insitu_cpu_checkpoint()
    use commvar, only: use_gpu
    use fludyna, only: updatefvar
    use parallel, only: mpirank
    character(1200) :: path
    if(use_gpu.or.len_trim(restore_batch)==0) return
    write(path,'(A,"/insitu_cpu_q.rank",I8.8,".bin")') trim(restore_batch),mpirank
    call cpu_checkpoint_file(trim(path),.false.)
    call updatefvar()
  end subroutine

  subroutine paired_statistics_file(path,step,t,writing)
    use commvar, only: im,jm,km,use_gpu
#ifdef _CUDA
    use insitu_statistics_gpu, only: write_statistics_gpu_state,restore_statistics_gpu_state
#endif
    character(*),intent(in) :: path
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    logical,intent(in) :: writing
    character(64) :: identity
    character(8) :: magic
    integer :: unit,status,closed,i,j,k
    integer(int32) :: schedule_present
    logical :: ok,all_ok
    call admit_statistics_host()
    write(identity,'("tgv-paired-step",I8.8)') step
    if(writing) then
      open(newunit=unit,file=path,status='new',access='stream',form='unformatted',convert='little_endian',iostat=status)
    else
      open(newunit=unit,file=path,status='old',access='stream',form='unformatted',convert='little_endian',iostat=status)
    endif
    call require_sample(status==0,'cannot open paired statistics record')
    if(writing) then
      schedule_present=merge(1,0,render_configured)
      magic='ASTRPS01'
      if(native_device_statistics()) magic='ASTRPS02'
      write(unit,iostat=status) magic,schedule_present
    else
      read(unit,iostat=status) magic,schedule_present
      call require_sample(status==0,'cannot read paired statistics header')
      call require_sample((magic=='ASTRPS01'.or.(magic=='ASTRPS02'.and.native_device_statistics())).and. &
        (schedule_present==0.or.schedule_present==1),'invalid paired record')
      if(formal) call require_sample(schedule_present==merge(1,0,options%render), &
        'paired rendering configuration mismatch')
      if(magic=='ASTRPS01') allocate(point_statistics(0:im,0:jm,0:km),stat=status)
    endif
    call require_sample(status==0,'cannot initialize paired statistics record')
    all_ok=.true.
    if(magic=='ASTRPS01') then
    do k=0,km
    do j=0,jm
    do i=0,im
      if(writing) then
        call write_velocity_state(unit,point_statistics(i,j,k),identity,int(step,int64),t,ok)
      else
        call restore_velocity_state(unit,point_statistics(i,j,k),identity,int(step,int64),t, &
          statistics_window(1),statistics_window(2),ok)
      endif
      all_ok=all_ok.and.ok
    enddo
    enddo
    enddo
    call require_sample(all_ok,'paired point statistics record failed')
    if(native_device_statistics().and..not.writing) deallocate(point_statistics)
    endif
    if(writing) then
      call write_velocity_state(unit,regional_statistics,identity,int(step,int64),t,ok)
    else
      call restore_velocity_state(unit,regional_statistics,identity,int(step,int64),t, &
        statistics_window(1),statistics_window(2),ok)
    endif
    call require_sample(ok,'paired regional statistics record failed')
#ifdef _CUDA
    if(use_gpu) then
    if(writing) then
      call write_statistics_gpu_state(unit,identity,int(step,int64),t,ok)
    else
      call restore_statistics_gpu_state(unit,identity,int(step,int64),t,statistics_window,ok)
    endif
    call require_sample(ok,'paired device statistics record failed')
    endif
#endif
    if(schedule_present==1) then
      if(writing) then
        call write_schedule_state(unit,render_schedule,identity,int(step,int64),t,ok)
      else
        call configure_render_schedule()
        call restore_schedule_state(unit,render_schedule,identity,int(step,int64),t,ok)
      endif
      call require_sample(ok,'paired schedule record failed')
    endif
    close(unit,iostat=closed)
    call require_sample(closed==0,'cannot close paired statistics record')
  end subroutine

  subroutine save_insitu_pair()
    use commvar, only: nstep,time,use_gpu
    use parallel, only: mpirank,isize,jsize,ksize
    character(1024) :: root,path
    character(64) :: identity
    character(96),allocatable :: files(:)
    integer :: i
    logical :: ok
    if(formal.and..not.enabled) return
    if(formal) then
      root=options%batch_prefix
    else
      call read_consistent_env('ASTR_INSITU_TEST_BATCH_PREFIX',root)
    endif
    if(len_trim(root)==0) return
    call require_sample(paired_supported(),'paired gate requires supported TGV, HDF nonsequence, no legacy averaging')
    call configure_statistics_validation()
    call require_sample(statistics_enabled,'paired gate requires explicit statistics window')
    call require_sample(statistics_step==nstep.and.statistics_time==time, &
                        'paired flow and statistics phase mismatch')
    write(path,'(A,".step",I8.8)') trim(root),nstep
    write(identity,'("tgv-paired-step",I8.8)') nstep
    call paired_inventory(files)
    call create_batch(trim(path),MPI_COMM_WORLD,ok)
    call require_sample(ok,'cannot create immutable paired batch')
    ok=.true.
    if(mpirank==0) then
      do i=1,2
        call copy_batch_file('outdat/'//trim(files(i)),trim(path)//'/'//trim(files(i)),ok)
        if(.not.ok) exit
      enddo
    endif
    call require_sample(ok,'cannot copy flow checkpoint')
    i=3+2*mpirank
    if(use_gpu) then
      call copy_batch_file('outdat/'//trim(files(i)),trim(path)//'/'//trim(files(i)),ok)
      call require_sample(ok,'cannot copy exact device checkpoint')
    else
      call cpu_checkpoint_file(trim(path)//'/'//trim(files(i)),.true.)
    endif
    call paired_statistics_file(trim(path)//'/'//trim(files(i+1)),nstep,time,.true.)
    call publish_batch(trim(path),trim(identity),int(nstep,int64),time,[isize,jsize,ksize], &
      trim(paired_backend()),files,.true.,MPI_COMM_WORLD,ok)
    call require_sample(ok,'cannot publish complete paired batch')
  end subroutine

  subroutine prepare_insitu_pair()
    use commvar, only: lrestart
    use parallel, only: mpirank,isize,jsize,ksize
    character(96),allocatable :: files(:)
    character(64) :: identity
    character(8) :: magic
    integer(int64) :: step
    integer :: unit,status,i
    logical :: ok
    call configure_session()
    if(formal) then
      restore_batch=options%restore_batch
    else
      call read_consistent_env('ASTR_INSITU_TEST_RESTORE_BATCH',restore_batch)
    endif
    if(len_trim(restore_batch)==0) return
    call require_sample(paired_supported(),'paired gate requires supported TGV, HDF nonsequence, no legacy averaging')
    call configure_statistics_validation()
    call require_sample(statistics_enabled,'paired gate requires explicit statistics window')
    call require_sample(lrestart,'paired restore requires lrestart=t')
    open(newunit=unit,file=trim(restore_batch)//'/manifest.bin',status='old',access='stream', &
      form='unformatted',convert='little_endian',iostat=status)
    call require_sample(status==0,'paired batch has no completion manifest')
    read(unit,iostat=status) magic,identity,step,restore_time
    close(unit)
    call require_sample(status==0,'cannot read paired batch identity')
    call require_sample(magic=='ASTRB001'.and.step>=0.and.step<=huge(restore_step),'invalid paired batch identity')
    restore_step=step
    call paired_inventory(files)
    call validate_batch(trim(restore_batch),trim(identity),step,restore_time,[isize,jsize,ksize], &
      trim(paired_backend()),files,MPI_COMM_WORLD,ok)
    call require_sample(ok,'paired batch incomplete or changed')
    ok=.true.
    if(mpirank==0) then
      do i=1,2
        call copy_batch_file(trim(restore_batch)//'/'//trim(files(i)),'outdat/'//trim(files(i)),ok)
        if(.not.ok) exit
      enddo
    endif
    call require_sample(ok,'paired restore requires empty output checkpoint destinations')
    i=3+2*mpirank
    call copy_batch_file(trim(restore_batch)//'/'//trim(files(i)),'outdat/'//trim(files(i)),ok)
    call require_sample(ok,'cannot stage paired exact checkpoint')
  end subroutine

  subroutine configure_statistics_validation()
#ifdef _CUDA
    use insitu_statistics_gpu, only: configure_statistics_device_budget
#endif
    character(128) :: text
    integer :: status
    integer(int64) :: limit,headroom
    logical :: ok
    if(statistics_configured) return
    call read_consistent_env('ASTR_INSITU_TEST_ORACLE_IO',text)
    call require_sample(trim(text)==''.or.trim(text)=='0'.or.trim(text)=='1','invalid oracle I/O flag')
    oracle_io=trim(text)/='0'
    call read_consistent_env('ASTR_INSITU_TEST_STATISTICS_WINDOW',text)
    statistics_enabled=len_trim(text)>0
    if(statistics_enabled) then
      read(text,*,iostat=status) statistics_window
      call require_sample(status==0,'invalid statistics window')
      call require_sample(all(ieee_is_finite(statistics_window)), 'nonfinite statistics window')
      call require_sample(statistics_window(2)>statistics_window(1),'empty statistics window')
    endif
    call read_consistent_env('ASTR_INSITU_TEST_DEVICE_BUDGET',text)
    if(len_trim(text)>0) then
      read(text,*,iostat=status) limit,headroom
      call require_sample(status==0,'device budget requires limit and headroom bytes')
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
      call configure_statistics_device_budget(limit,headroom,ok)
      call require_sample(ok,'invalid statistics device budget')
#else
      call require_sample(.false.,'device budget requires CUDA build')
#endif
    endif
    call read_consistent_env('ASTR_INSITU_TEST_HOST_BUDGET',text)
    if(len_trim(text)>0) then
      read(text,*,iostat=status) statistics_host_limit
      call require_sample(status==0,'invalid statistics host budget')
      call require_sample(statistics_host_limit>0,'statistics host budget must be positive')
    endif
    statistics_configured=.true.
  end subroutine

  subroutine admit_statistics_host()
    use commvar, only: im,jm,km,use_gpu,lreadgrid
    use commarray, only: q
    type(resource_budget) :: budget
    integer(int64) :: request,extra,total,point_bytes
    integer(int64),allocatable :: requests(:)
    integer :: node,nrank,i,ierr,status
    logical :: ok
    if(statistics_host_limit==0) return
    ! Conservative envelope of explicit statistics arrays, not process RSS:
    ! point states + weights/velocity/output; GPU download + checkpoint copy + mask.
    point_bytes=int(storage_size(regional_statistics)/8,int64)+45_int64*real_bytes
    if(formal) then
      point_bytes=point_bytes+(11_int64+14_int64+41_int64)*real_bytes
      if(options%render) point_bytes=point_bytes+(35_int64+28_int64+14_int64)*real_bytes
      ! Render-only: sampled/derived fields, bridge vectors and packing temporaries.
      if(.not.statistics_enabled) point_bytes=100_int64*real_bytes
    endif
    ! Cached physical masses, caller copy and conservative geometric plane-exchange envelope.
    if(lreadgrid.and.statistics_enabled) point_bytes=point_bytes+4_int64*real_bytes
    call checked_bytes(int([im,jm,km],int64)+1_int64,point_bytes,request,ok)
    call require_sample(ok,'statistics host byte count overflow')
    if(formal.and.statistics_enabled.and.selected_product_profile()>=5) then
      extra=wall_statistics_host_bytes()
      call require_sample(extra<=huge(request)-request,'wall statistics host demand overflow')
      request=request+extra
      if(options%air5_volume_statistics) then
        extra=air5_statistics_host_bytes()
        call require_sample(extra<=huge(request)-request,'AIR5 volume host demand overflow')
        request=request+extra
      endif
    endif
    if(formal.and..not.use_gpu) then
      if(len_trim(options%batch_prefix)>0.or.len_trim(options%restore_batch)>0) then
        call checked_bytes(int(shape(q),int64),int(real_bytes,int64),extra,ok)
        call require_sample(ok,'CPU paired snapshot byte count overflow')
        call require_sample(extra<=huge(request)-request,'CPU paired snapshot demand overflow')
        request=request+extra
      endif
    endif
    if(use_gpu.and.statistics_enabled) then
      call checked_bytes(int(insitu_owned_counts(),int64),71_int64*real_bytes+storage_size(0)/8,extra,ok)
      call require_sample(ok,'statistics host GPU workspace byte count overflow')
      call require_sample(extra<=huge(request)-request,'statistics host demand overflow')
      request=request+extra
    endif
    call MPI_Comm_split_type(MPI_COMM_WORLD,MPI_COMM_TYPE_SHARED,0,MPI_INFO_NULL,node,ierr)
    call require_sample(ierr==MPI_SUCCESS,'statistics host node communicator')
    call MPI_Comm_size(node,nrank,ierr)
    call require_sample(ierr==MPI_SUCCESS,'statistics host node size')
    allocate(requests(nrank),stat=status)
    call require_sample(status==0,'statistics host budget metadata allocation')
    call MPI_Allgather(request,1,MPI_INTEGER8,requests,1,MPI_INTEGER8,node,ierr)
    call require_sample(ierr==MPI_SUCCESS,'statistics host demand gather')
    total=0
    ok=.true.
    do i=1,nrank
      if(requests(i)>huge(total)-total) then
        ok=.false.
        exit
      endif
      total=total+requests(i)
    enddo
    call require_sample(ok,'statistics node demand overflow')
    call MPI_Comm_free(node,ierr)
    call require_sample(ierr==MPI_SUCCESS,'statistics host communicator release')
    call configure_budget(budget,statistics_host_limit,0_int64,ok)
    call require_sample(ok,'statistics host budget configuration')
    write(*,'(A,3(1X,I0))') 'INSITU HOST BUDGET local/node/limit:',request,total,statistics_host_limit
    call reserve_bytes(budget,1,total,huge(total),ok)
    call require_sample(ok,'statistics host allocation exceeds node budget')
  end subroutine

  subroutine accumulate_statistics_validation(step,t,fields)
    use commvar, only: im,jm,km,use_gpu,lreadgrid
#ifdef _CUDA
    use insitu_statistics_gpu, only: accumulate_statistics_gpu,write_statistics_gpu_state, &
      restore_statistics_gpu_state,release_statistics_gpu,spatial_statistics_gpu, &
      pack_statistics_gpu_state,unpack_statistics_gpu_state
#endif
    use commarray, only: x
    use parallel, only: mpirank,ig0,jg0,kg0
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t,fields(0:im,0:jm,0:km,11)
    type(velocity_statistics_result) :: result,regional
    real(real_kind),allocatable :: weights(:),values(:,:),output(:,:,:,:)
    real(real_kind),allocatable :: gpu_output(:,:,:,:)
    real(real_kind) :: volume,mean(3),rms_local(3),rms_regional(3),cell_volume
    real(real_kind) :: device_variance(3)
    real(real_kind) :: node_weights(0:jm)
    real(real_kind) :: physical_weights(0:im,0:jm,0:km)
    integer :: extent(3)
    integer :: i,j,k,n,status,unit,close_status
    integer :: bad_unit
    integer(int32) :: saved_header(17)
    character(8) :: saved_magic
    character(64) :: saved_identity
    logical :: ok,all_ok,covered,any_covered
    character(1200) :: filename
    character(128) :: roundtrip
    real(clock_kind) :: statistics_started
    if(.not.statistics_enabled) return
    statistics_started=insitu_clock()
    call admit_statistics_host()
    statistics_step=step
    statistics_time=t
#ifdef _CUDA
    if(use_gpu) then
      if(oracle_io) then
        allocate(gpu_output(0:im-1,0:jm-1,0:km-1,41),stat=status)
        call require_sample(status==0,'cannot allocate GPU statistics verification buffer')
        call accumulate_statistics_gpu(t,statistics_window,gpu_output)
      else
        call accumulate_statistics_gpu(t,statistics_window)
      endif
      call read_consistent_env('ASTR_INSITU_TEST_STATISTICS_ROUNDTRIP',roundtrip)
      call require_sample(trim(roundtrip)==''.or.trim(roundtrip)=='0'.or.trim(roundtrip)=='1', &
                          'invalid statistics roundtrip flag')
      if(step==1.and.trim(roundtrip)=='1') then
        write(filename,'(A,".device_state.rank",I8.8,".bin")') trim(prefix),mpirank
        open(newunit=unit,file=trim(filename),status='new',access='stream',form='unformatted', &
             convert='little_endian',iostat=status)
        call require_sample(status==0,'cannot create device statistics state')
        call write_statistics_gpu_state(unit,'statistics-record-probe',int(step,int64),t,ok)
        call require_sample(ok,'cannot save device statistics state')
        rewind(unit)
        read(unit,iostat=status) saved_magic,saved_header
        call require_sample(status==0,'cannot inspect saved device statistics header')
        open(newunit=bad_unit,status='scratch',access='stream',form='unformatted', &
             convert='little_endian',iostat=status)
        call require_sample(status==0,'cannot open malformed statistics probe')
        write(bad_unit) saved_magic
        rewind(bad_unit)
        call restore_statistics_gpu_state(bad_unit,'statistics-record-probe',int(step,int64),t,statistics_window,ok)
        call require_sample(.not.ok,'accepted truncated device statistics state')
        rewind(bad_unit)
        saved_header(5)=saved_header(5)+1
        saved_identity='statistics-record-probe'
        write(bad_unit) saved_magic,saved_header,saved_identity,int(step,int64),t,t,statistics_window
        rewind(bad_unit)
        call restore_statistics_gpu_state(bad_unit,'statistics-record-probe',int(step,int64),t,statistics_window,ok)
        call require_sample(.not.ok,'accepted wrong device statistics topology')
        close(bad_unit)
        rewind(unit)
        call restore_statistics_gpu_state(unit,'wrong-batch',int(step,int64),t,statistics_window,ok)
        call require_sample(.not.ok,'accepted wrong device statistics batch')
        rewind(unit)
        call restore_statistics_gpu_state(unit,'statistics-record-probe',int(step+1,int64),t,statistics_window,ok)
        call require_sample(.not.ok,'accepted wrong device statistics step')
        rewind(unit)
        call restore_statistics_gpu_state(unit,'statistics-record-probe',int(step,int64),t+1.e0_real_kind,statistics_window,ok)
        call require_sample(.not.ok,'accepted wrong device statistics time')
        rewind(unit)
        call restore_statistics_gpu_state(unit,'statistics-record-probe',int(step,int64),t, &
          statistics_window+[0.e0_real_kind,1.e0_real_kind],ok)
        call require_sample(.not.ok,'accepted wrong device statistics window')
        call release_statistics_gpu()
        rewind(unit)
        call restore_statistics_gpu_state(unit,'statistics-record-probe',int(step,int64),t,statistics_window,ok)
        call require_sample(ok,'cannot restore released device statistics state')
        close(unit,iostat=status)
        call require_sample(status==0,'cannot close device statistics state')
        block
          real(real_kind),allocatable :: packed(:,:,:,:),again(:,:,:,:)
          real(real_kind) :: previous
          integer :: allocation_status
          call require_sample(16_int64*int(im,int64)*jm*km*34<=64_int64*1024*1024, &
            'packed statistics test exceeds 64 MiB host buffer budget')
          allocate(packed(im,jm,km,34),again(im,jm,km,34),stat=allocation_status)
          call require_sample(allocation_status==0,'cannot allocate packed statistics test')
          call pack_statistics_gpu_state(packed,ok)
          call require_sample(ok,'cannot pack device statistics')
          call release_statistics_gpu()
          call unpack_statistics_gpu_state(packed,t,statistics_window,ok)
          call require_sample(ok,'cannot restore packed device statistics')
          call pack_statistics_gpu_state(again,ok)
          call require_sample(ok,'cannot repack device statistics')
          all_ok=.true.
          do n=1,34
            do k=1,km
              do j=1,jm
                do i=1,im
                  if(real_to_word(packed(i,j,k,n))/=real_to_word(again(i,j,k,n))) all_ok=.false.
                enddo
              enddo
            enddo
          enddo
          call require_sample(all_ok,'packed device statistics are not bitwise equal')
          previous=packed(1,1,1,34)
          packed(1,1,1,34)=2.e0_real_kind
          call unpack_statistics_gpu_state(packed,t,statistics_window,ok)
          call require_sample(.not.ok,'accepted invalid packed statistics flag')
          packed(1,1,1,34)=previous
          call pack_statistics_gpu_state(again,ok)
          call require_sample(ok.and.all(again==packed),'invalid packed restore changed device statistics')
          if(mpirank==0) print *, 'PASS packed GPU statistics exact restore and rejection'
        end block
      endif
    endif
#endif
    if(.not.allocated(point_statistics)) then
      allocate(point_statistics(0:im,0:jm,0:km),stat=status)
      call require_sample(status==0,'cannot allocate statistics')
      do k=0,km
      do j=0,jm
      do i=0,im
        call configure_velocity_statistics(point_statistics(i,j,k), &
          statistics_window(1),statistics_window(2),ok)
      enddo
      enddo
      enddo
      call configure_velocity_statistics(regional_statistics,statistics_window(1),statistics_window(2),ok)
      call require_sample(ok,'cannot configure statistics')
    endif
    allocate(weights((im+1)*(jm+1)*(km+1)),values(3,(im+1)*(jm+1)*(km+1)), &
             output(0:im,0:jm,0:km,41),stat=status)
    call require_sample(status==0,'cannot allocate statistics output')
    if(lreadgrid) then
      cell_volume=1.e0_real_kind
      call insitu_volume_weights(physical_weights)
    else
      cell_volume=(x(1,0,0,1)-x(0,0,0,1))*(x(0,1,0,2)-x(0,0,0,2))*(x(0,0,1,3)-x(0,0,0,3))
      call require_sample(ieee_is_finite(cell_volume).and.cell_volume>0,'invalid TGV cell volume')
      call insitu_node_weights(node_weights)
    endif
    extent=insitu_owned_counts()
    n=0
    all_ok=.true.
    covered=.true.
    any_covered=.false.
    do k=0,km
    do j=0,jm
    do i=0,im
      n=n+1
      weights(n)=0.e0_real_kind
      if(lreadgrid) then
        weights(n)=physical_weights(i,j,k)
      else
        if(i<extent(1).and.j<extent(2).and.k<extent(3)) weights(n)=node_weights(j)
      endif
      values(:,n)=fields(i,j,k,7:9)
      call push_velocity_sample(point_statistics(i,j,k),t,fields(i,j,k,6),values(:,n),ok)
      all_ok=all_ok.and.ok
      call read_velocity_statistics(point_statistics(i,j,k),result,ok)
      covered=covered.and.ok
      any_covered=any_covered.or.ok
      output(i,j,k,:)=[result%duration,result%mean_density,result%mean_r,result%mean_f, &
        result%rms_r,result%rms_f,reshape(result%covariance_r,[9]), &
        reshape(result%covariance_f,[9]),reshape(result%density_stress,[9])]
    enddo
    enddo
    enddo
    call require_sample(all_ok,'invalid point statistics update')
    call require_sample(covered.eqv.any_covered,'inconsistent point statistics coverage')
#ifdef _CUDA
    if(use_gpu) then
      call spatial_statistics_gpu(cell_volume,volume,mean,device_variance,ok)
    else
#endif
      call spatial_mean(weights,values,MPI_COMM_WORLD,volume,mean,ok)
#ifdef _CUDA
    endif
#endif
    call require_sample(ok,'invalid regional velocity reduction')
    ! Regional-signal RMS is Reynolds temporal RMS of the geometric mean velocity.
    call push_velocity_sample(regional_statistics,t,1.e0_real_kind,mean,ok)
    call require_sample(ok,'invalid regional statistics update')
    call read_velocity_statistics(regional_statistics,regional,ok)
    call require_sample(ok.eqv.covered,'inconsistent regional statistics coverage')
    if(.not.covered) return
    n=0
    do k=0,km
    do j=0,jm
    do i=0,im
      n=n+1
      values(:,n)=output(i,j,k,[15,19,23])
    enddo
    enddo
    enddo
#ifdef _CUDA
    if(use_gpu) then
      mean=device_variance
      ok=.true.
    else
#endif
      call spatial_mean(weights,values,MPI_COMM_WORLD,volume,mean,ok)
#ifdef _CUDA
    endif
#endif
    call require_sample(ok.and.all(mean>=0),'invalid spatial variance reduction')
    rms_local=sqrt(mean)
    rms_regional=regional%rms_r
    if(formal) then
      final_statistics_meta=[t,statistics_window,volume,rms_local,rms_regional]
      call move_alloc(output,final_statistics)
    endif
    call report_insitu_timing('statistics_inclusive',statistics_started,step)
    if(.not.oracle_io) return
    write(filename,'(A,".statistics.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
    open(newunit=unit,file=trim(filename),status='new',access='stream',form='unformatted', &
         action='write',convert='little_endian',iostat=status)
    call require_sample(status==0,'cannot create statistics output')
    write(unit,iostat=status) 'ASTRST01',int([integer(int64) :: 1,step,mpirank,im+1,jm+1,km+1,ig0,jg0,kg0],int32), &
      t,statistics_window,volume,rms_local,rms_regional,output
    close(unit,iostat=close_status)
    call require_sample(status==0.and.close_status==0,'cannot write statistics output')
    if(allocated(gpu_output)) then
      write(filename,'(A,".device_statistics.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
      open(newunit=unit,file=trim(filename),status='new',access='stream',form='unformatted', &
           action='write',convert='little_endian',iostat=status)
      call require_sample(status==0,'cannot create device statistics output')
      write(unit,iostat=status) 'ASTRST01',int([integer(int64) :: 1,step,mpirank,im,jm,km,ig0,jg0,kg0],int32), &
        t,statistics_window,volume,rms_local,rms_regional,gpu_output
      close(unit,iostat=close_status)
      call require_sample(status==0.and.close_status==0,'cannot write device statistics output')
    endif
  end subroutine

  subroutine accumulate_native_device(step,t)
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    use commvar, only: lreadgrid
#ifdef _CUDA
    use insitu_statistics_gpu, only: accumulate_statistics_gpu,spatial_statistics_gpu
#endif
    use commarray, only: x
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    real(real_kind) :: cell_volume,volume,mean(3),variance(3)
    type(velocity_statistics_result) :: regional
    real(clock_kind) :: statistics_started
    logical :: ok
    statistics_started=insitu_clock()
    call admit_statistics_host()
    if(statistics_step<0) then
      call configure_velocity_statistics(regional_statistics,statistics_window(1),statistics_window(2),ok)
      call require_sample(ok,'cannot configure native regional statistics')
    endif
    call accumulate_statistics_gpu(t,statistics_window)
    cell_volume=(x(1,0,0,1)-x(0,0,0,1))*(x(0,1,0,2)-x(0,0,0,2))*(x(0,0,1,3)-x(0,0,0,3))
    if(lreadgrid) cell_volume=1.e0_real_kind
    call spatial_statistics_gpu(cell_volume,volume,mean,variance,ok)
    call require_sample(ok,'invalid native device spatial reduction')
    call push_velocity_sample(regional_statistics,t,1.e0_real_kind,mean,ok)
    call require_sample(ok,'invalid native regional statistics update')
    call read_velocity_statistics(regional_statistics,regional,ok)
    statistics_step=step
    statistics_time=t
    if(ok) final_statistics_meta=[t,statistics_window,volume,sqrt(variance),regional%rms_r]
    call report_insitu_timing('statistics_inclusive',statistics_started,step)
#else
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    call require_sample(.false.,'device statistics require CUDA')
#endif
  end subroutine

  subroutine export_native_statistics()
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    use commvar, only: im,jm,km,lreadgrid
    use commarray, only: x
#ifdef _CUDA
    use insitu_statistics_gpu, only: download_statistics_gpu_output,spatial_statistics_gpu
#endif
    type(velocity_statistics_result) :: regional
    real(real_kind) :: cell_volume,volume,mean(3),variance(3)
    integer :: status,extent(3)
    logical :: ok
    if(options%processing_backend=='device'.and.options%rendering_pipeline/='compatible') then
#ifdef ASTR_INSITU_RESOURCE_OBSERVER
      status=resource_check('statistics_retained_device'//c_null_char)
      call require_sample(status==0,'cannot check resident statistics resources')
#endif
      return
    endif
    call read_velocity_statistics(regional_statistics,regional,ok)
    if(.not.ok) return
    allocate(final_statistics(0:im,0:jm,0:km,41),stat=status)
    call require_sample(status==0,'cannot allocate requested final statistics')
    final_statistics=0.e0_real_kind
    extent=insitu_owned_counts()
    call download_statistics_gpu_output(final_statistics(0:extent(1)-1,0:extent(2)-1,0:extent(3)-1,:))
    call complete_owned_endpoints(final_statistics)
    cell_volume=(x(1,0,0,1)-x(0,0,0,1))*(x(0,1,0,2)-x(0,0,0,2))*(x(0,0,1,3)-x(0,0,0,3))
    if(lreadgrid) cell_volume=1.e0_real_kind
    call spatial_statistics_gpu(cell_volume,volume,mean,variance,ok)
    call require_sample(ok,'invalid final native spatial statistics')
    final_statistics_meta=[statistics_time,statistics_window,volume,sqrt(variance),regional%rms_r]
#ifdef ASTR_INSITU_RESOURCE_OBSERVER
    status=resource_check('statistics_exported'//c_null_char)
    call require_sample(status==0,'cannot check statistics export resources')
#endif
#endif
  end subroutine

  subroutine render_native_if_due(step,t,final)
    use commvar, only: im,jm,km
    use commarray, only: x
    use parallel, only: mpirank
    use insitu_fields, only: capture_canonical_velocity
#ifdef _CUDA
    use insitu_sample_gpu, only: derive_sample_gpu
    use insitu_products_gpu, only: render_device_sample_gpu,render_device_walls_gpu,render_device_plane_gpu
#endif
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    logical,intent(in) :: final
    type(sample_schedule) :: preview
    real(real_kind),allocatable :: fields(:,:,:,:),derived(:,:,:,:)
    logical :: emit,ok
    integer :: status
    integer(int64) :: crossed
    real(clock_kind) :: started,capture_seconds,canonical_seconds,derived_seconds,render_seconds
    real(real_kind) :: wall_duration,wall_window(2)
    ! Production products now come only from the completed-step runtime catalog.
    ! The separate read-only preview entry calls its renderer directly.
    if(native_output) return
    if(.not.options%render) return
    call configure_render_schedule()
    started=insitu_clock()
    if(product_schedules_active()) then
      call poll_product_schedules(int(step,int64),t,final,emit,ok)
    else
      preview=render_schedule
      call poll_schedule(preview,int(step,int64),t,final,emit,crossed,ok)
    endif
    call require_sample(ok,'invalid native render preview')
    call report_insitu_timing('product_clock',started,step)
    if(.not.emit) then
      if(.not.product_schedules_active()) render_schedule=preview
      return
    endif
    if(options%processing_backend=='device') then
      if(.not.product_schedules_active()) render_schedule=preview
#if defined(_CUDA) && defined(ASTR_WITH_CATALYST)
      if(.not.native_bridge_configured) then
        status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
        call require_sample(status==0,'cannot configure compact device renderer')
        native_bridge_configured=.true.
      endif
      if(options%products=='channel_walls'.or.options%products=='air5_walls') then
        wall_duration=0.e0_real_kind; wall_window=0.e0_real_kind
        if(options%wall_mean_render) call wall_statistics_render_clock(step,t,wall_duration,wall_window)
        call render_device_walls_gpu(trim(options%products),trim(options%postprocess_transport),trim(options%rendering_pipeline), &
          trim(options%implementation_path),trim(options%pipeline_file),step,t, &
          options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes, &
          options%wall_mean_render,wall_duration,wall_window)
      else if(options%slice_definition=='plane'.and.options%products/='boundary_layer') then
        call render_device_plane_gpu(trim(options%postprocess_transport),trim(options%rendering_pipeline), &
          trim(options%implementation_path),trim(options%pipeline_file),step,t,options%slice_origin,options%slice_normal, &
          options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes)
      else
        call render_device_sample_gpu(trim(options%postprocess_transport),trim(options%rendering_pipeline), &
        trim(options%implementation_path), &
        trim(options%pipeline_file),trim(options%products),step,t,statistics_window,statistics_enabled, &
        options%host_budget_bytes,options%device_budget_bytes,options%device_reserve_bytes,options%mean_streamline_render, &
        trim(options%streamline_seeds))
      endif
      call require_sample(product_results_complete(),'device products did not report their publication results')
#else
      call require_sample(.false.,'device rendering requires CUDA and Catalyst; no fallback')
#endif
      return
    endif
    if(options%products/='all') then
      if(.not.product_schedules_active()) render_schedule=preview
      if(options%products=='velocity_slice') then
        call render_index_plane(step,t)
      elseif(options%products=='channel_walls') then
        call render_channel_walls(step,t)
      elseif(options%products=='air5_walls') then
        call render_air5_walls(step,t)
      else
        call render_selected_sample(step,t)
      endif
      call require_sample(product_results_complete(),'selected products did not report their publication results')
      return
    endif
    allocate(fields(0:im,0:jm,0:km,11),derived(0:im,0:jm,0:km,14),stat=status)
    call require_sample(status==0,'cannot allocate requested native frame')
    started=MPI_Wtime()
    if(product_schedules_active()) then
      fields=0.e0_real_kind
      call capture_canonical_velocity(fields(:,:,:,7:9))
    else
      call capture_sample(fields)
    endif
    capture_seconds=MPI_Wtime()-started
    native_flow_downloads=native_flow_downloads+1
    started=MPI_Wtime()
    if(.not.product_schedules_active()) call canonicalize_sample(fields)
    canonical_seconds=MPI_Wtime()-started
    started=MPI_Wtime()
    if(product_schedules_active().and..not.product_scene_due('q_surface')) then
      derived=0.e0_real_kind
    else if(options%derivative_backend=='gpu') then
#ifdef _CUDA
      call derive_sample_gpu(fields(:,:,:,7:9),derived,options%host_budget_bytes, &
        options%device_budget_bytes,options%device_reserve_bytes)
#else
      call require_sample(.false.,'GPU in-situ derivatives require CUDA build')
#endif
    else
      call derive_sample(fields(:,:,:,7:9),derived)
    endif
    derived_seconds=MPI_Wtime()-started
    started=MPI_Wtime()
    call render_sample(step,t,x(0:im,0:jm,0:km,1:3),fields,derived,final)
    call require_sample(product_results_complete(),'products did not report their publication results')
    render_seconds=MPI_Wtime()-started
    write(*,'(a,i0,a,i0,a,4(es16.8,1x))') 'ASTR_INSITU_FRAME_TIMING rank=',mpirank, &
      ' step=',step,' capture canonical derivative render_inclusive=', &
      capture_seconds,canonical_seconds,derived_seconds,render_seconds
  end subroutine

  subroutine render_channel_walls(step,t)
    use insitu_fields, only: capture_channel_walls
    use parallel, only: mpirank
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    real(real_kind),allocatable :: coordinates(:,:,:,:),fields(:,:,:,:),means(:,:,:,:)
    logical,allocatable :: owned(:,:,:)
    real(real_kind) :: unused(1)
    integer :: status
    integer(int64) :: download_bytes
    call capture_channel_walls(coordinates,fields,owned,options%host_budget_bytes, &
      options%device_budget_bytes,options%device_reserve_bytes,download_bytes)
    native_flow_downloads=native_flow_downloads+1
#ifdef ASTR_WITH_CATALYST
    if(.not.native_bridge_configured) then
      status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
      call require_sample(status==0,'cannot configure channel wall renderer')
      native_bridge_configured=.true.
    endif
    unused=0.e0_real_kind
    if(options%wall_mean_render) then
      call wall_statistics_render_values(step,t,means)
      status=mesh_wall_statistics(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
        int(MPI_COMM_WORLD,c_int),size(owned,1),size(owned,2),size(owned,3),step,t,coordinates,fields,means,5_c_int)
    else
      status=mesh_selected(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
        int(MPI_COMM_WORLD,c_int),size(owned,1),size(owned,2),size(owned,3),step,t,coordinates,fields,unused,5_c_int)
    endif
    call require_sample(status==0,'channel wall Catalyst mesh failed')
#else
    call require_sample(.false.,'channel wall rendering requires Catalyst')
#endif
    write(*,'(A,I0,A,I0,A,I0,A,I0)') 'ASTR_INSITU_WALL rank=',mpirank,' step=',step, &
      ' owned_nodes=',count(owned),' field_download_bytes=',download_bytes
  end subroutine

  subroutine render_air5_walls(step,t)
    use insitu_fields, only: capture_air5_walls
    use parallel, only: mpirank
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    real(real_kind),allocatable :: coordinates(:,:,:,:),fields(:,:,:,:),means(:,:,:,:)
    logical,allocatable :: owned(:,:,:)
    real(real_kind) :: unused(1)
    integer :: status
    integer(int64) :: download_bytes
    call capture_air5_walls(coordinates,fields,owned,options%host_budget_bytes, &
      options%device_budget_bytes,options%device_reserve_bytes,download_bytes)
    native_flow_downloads=native_flow_downloads+1
#ifdef ASTR_WITH_CATALYST
    if(.not.native_bridge_configured) then
      status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
      call require_sample(status==0,'cannot configure AIR5 wall renderer')
      native_bridge_configured=.true.
    endif
    unused=0.e0_real_kind
    if(options%wall_mean_render) then
      call wall_statistics_render_values(step,t,means)
      status=mesh_wall_statistics(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
        int(MPI_COMM_WORLD,c_int),size(owned,1),size(owned,2),size(owned,3),step,t,coordinates,fields,means,6_c_int)
    else
      status=mesh_selected(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
        int(MPI_COMM_WORLD,c_int),size(owned,1),size(owned,2),size(owned,3),step,t,coordinates,fields,unused,6_c_int)
    endif
    call require_sample(status==0,'AIR5 wall Catalyst mesh failed')
#else
    call require_sample(.false.,'AIR5 wall rendering requires Catalyst')
#endif
    write(*,'(A,I0,A,I0,A,I0,A,I0)') 'ASTR_INSITU_AIR5_WALL rank=',mpirank,' step=',step, &
      ' owned_nodes=',count(owned),' field_download_bytes=',download_bytes
  end subroutine

  subroutine render_index_plane(step,t)
    use insitu_fields, only: capture_index_plane
    use parallel, only: mpirank
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    real(real_kind),allocatable :: coordinates(:,:,:),velocity(:,:,:)
    real(real_kind) :: unused(1)
    real(clock_kind) :: started,capture_seconds,render_seconds
    integer :: axis,status
    integer(int64) :: nodes
    axis=index('xyz',trim(options%slice_axis))
    started=MPI_Wtime()
    call capture_index_plane(axis,options%slice_index,coordinates,velocity,options%host_budget_bytes, &
      options%device_budget_bytes,options%device_reserve_bytes)
    capture_seconds=MPI_Wtime()-started
    nodes=int(size(velocity,1),int64)*size(velocity,2)
    native_flow_downloads=native_flow_downloads+1
    started=MPI_Wtime()
#ifdef ASTR_WITH_CATALYST
    if(.not.native_bridge_configured) then
      status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
      call require_sample(status==0,'cannot configure index-plane render device')
      native_bridge_configured=.true.
    endif
    unused=0.e0_real_kind
    status=mesh_selected(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
      int(MPI_COMM_WORLD,c_int),size(velocity,1),size(velocity,2),1,step,t,coordinates,velocity,unused,4_c_int)
    call require_sample(status==0,'index-plane Catalyst mesh failed')
#else
    call require_sample(.false.,'index-plane rendering requires ASTR_WITH_CATALYST=ON')
#endif
    render_seconds=MPI_Wtime()-started
    write(*,'(a,i0,a,i0,a,i0,a,i0,a,2(es16.8,1x))') 'ASTR_INSITU_SLICE rank=',mpirank, &
      ' step=',step,' nodes=',nodes,' field_download_bytes=',nodes*4*real_bytes, &
      ' capture_inclusive render_inclusive=',capture_seconds,render_seconds
  end subroutine

  subroutine render_selected_sample(step,t)
    use commvar, only: im,jm,km
    use commarray, only: x
    use parallel, only: mpirank
    use insitu_fields, only: capture_canonical_velocity
#ifdef _CUDA
    use insitu_sample_gpu, only: derive_selected_sample_gpu
#endif
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    real(real_kind),allocatable :: velocity(:,:,:,:),qfield(:,:,:,:)
    real(clock_kind) :: started,capture_seconds,derived_seconds,render_seconds
    integer(int64) :: nodes,download_bytes,upload_bytes
    integer :: status,profile
    profile=selected_product_profile()
    call require_sample(profile>0,'invalid selected native products')
    allocate(velocity(0:im,0:jm,0:km,3),qfield(0:im,0:jm,0:km,1),stat=status)
    call require_sample(status==0,'cannot allocate selected native fields')
    started=MPI_Wtime()
    call capture_canonical_velocity(velocity)
    capture_seconds=MPI_Wtime()-started
    native_flow_downloads=native_flow_downloads+1
    nodes=product(int([im,jm,km]+1,int64))
    download_bytes=nodes*4*real_bytes
    upload_bytes=0
    qfield=0.e0_real_kind
    started=MPI_Wtime()
    if(profile/=2.and.product_scene_due('q_surface')) then
#ifdef _CUDA
      call derive_selected_sample_gpu(velocity,qfield,[10],options%host_budget_bytes, &
        options%device_budget_bytes,options%device_reserve_bytes)
#else
      call require_sample(.false.,'selected Q requires CUDA build')
#endif
      download_bytes=download_bytes+nodes*real_bytes
      upload_bytes=nodes*3*real_bytes
    endif
    derived_seconds=MPI_Wtime()-started
    started=MPI_Wtime()
#ifdef ASTR_WITH_CATALYST
    if(.not.native_bridge_configured) then
      status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
      call require_sample(status==0,'cannot configure selected native render device')
      native_bridge_configured=.true.
    endif
    status=mesh_selected(trim(options%implementation_path)//c_null_char,trim(options%pipeline_file)//c_null_char, &
      int(MPI_COMM_WORLD,c_int),im+1,jm+1,km+1,step,t,x(0:im,0:jm,0:km,1:3),velocity,qfield,int(profile,c_int))
    call require_sample(status==0,'selected Catalyst mesh failed')
#else
    call require_sample(.false.,'selected rendering requires ASTR_WITH_CATALYST=ON')
#endif
    render_seconds=MPI_Wtime()-started
    write(*,'(a,i0,a,i0,a,a,a,i0,a,i0,a,3(es16.8,1x))') &
      'ASTR_INSITU_SELECTED rank=',mpirank,' step=',step,' products=',trim(options%products), &
      ' field_download_bytes=',download_bytes,' velocity_upload_bytes=',upload_bytes, &
      ' capture_canonical derivative render_inclusive=',capture_seconds,derived_seconds,render_seconds
  end subroutine

  subroutine restart_output_statistics(step,t,parent_bytes,parent_time_word)
    use commvar, only: im,jm,km
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    integer,optional,intent(in) :: parent_bytes
    integer(int64),optional,intent(in) :: parent_time_word
    real(real_kind),allocatable :: fields(:,:,:,:)
    integer :: status
    logical :: ok
    call configure_statistics_validation()
    if(.not.statistics_enabled) return
    statistics_segment_step=int(step,int64); statistics_segment_time=t
    statistics_parent_bytes=real_bytes; statistics_parent_time=real_to_word(t)
    if(present(parent_bytes)) statistics_parent_bytes=parent_bytes
    if(present(parent_time_word)) statistics_parent_time=parent_time_word
    statistics_segment_known=.true.
    if(formal.and.options%products=='catalog_stats') then
      call configure_selected_runtime(statistics_window,options%host_budget_bytes, &
        options%device_budget_bytes,options%device_reserve_bytes,ok)
      call require_sample(ok,'cannot begin a new selected statistics segment')
      statistics_step=step;statistics_time=t;output_statistics_restored=.true.
      return
    endif
    ! Seed the resumed interval without advancing a rendering schedule.
    if(formal.and.(options%products=='air5_walls'.or.options%products=='channel_walls')) then
      call admit_statistics_host()
      call accumulate_wall_statistics(step,t,statistics_window,options%host_budget_bytes, &
        options%device_budget_bytes,options%device_reserve_bytes,device_transport=options%postprocess_transport)
      if(options%products=='air5_walls') then
        if(options%air5_volume_statistics) call accumulate_air5_statistics(step,t,statistics_window, &
          options%air5_volume_reduction)
      endif
    endif
    if(.not.(formal.and.options%products=='air5_walls')) then
      if(native_device_statistics()) then
        call accumulate_native_device(step,t)
      else
        call admit_statistics_host()
        allocate(fields(0:im,0:jm,0:km,11),stat=status)
        call require_sample(status==0,'cannot allocate resumed statistics seed')
        if(formal.and.options%products=='channel_walls') then
          call capture_channel_statistics(fields)
        else
          call capture_sample(fields)
          call canonicalize_sample(fields)
        endif
        call accumulate_statistics_validation(step,t,fields)
      endif
    endif
    statistics_step=step; statistics_time=t
    output_statistics_restored=.true.
  end subroutine

  subroutine begin_insitu(step,t)
    use parallel, only: mpirank
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t
    character(128) :: flag
    character(1200) :: filename
    integer :: resource_status
    call configure_session()
    if(formal.and..not.enabled) return
#ifdef _CUDA
    if(formal.and.options%products=='m12_diagnostics'.and..not.native_output) call begin_m12_completed_gpu(step)
#endif
#if defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_RESOURCE_OBSERVER)
    if(formal.and.enabled.and.options%render) then
      if(.not.resource_observer_started) then
      resource_status=resource_begin(int(MPI_COMM_WORLD,c_int), &
        int(options%host_budget_bytes,c_int64_t),int(options%device_budget_bytes,c_int64_t), &
        int(options%device_reserve_bytes,c_int64_t),shared_device_fixture(), &
        trim(options%output_directory)//c_null_char)
      call require_sample(resource_status==0,'cannot initialize native resource observer')
      resource_observer_started=.true.
      endif
    endif
#endif
    call configure_statistics_validation()
    if(output_render_restored.and.formal.and.enabled) then
      call require_sample(int(step,int64)==output_render_step.and.t==output_render_time, &
        'native render restore clock mismatch')
      if(output_render_initial) call render_native_if_due(step,t,.false.)
      return
    endif
    if(output_statistics_restored) then
      call require_sample(step==statistics_step.and.t==statistics_time,'new statistics restore clock mismatch')
      return
    endif
    if(len_trim(restore_batch)>0) then
      call require_sample(step==restore_step.and.t==restore_time,'restored flow does not match paired clock')
      write(filename,'(A,"/statistics.rank",I8.8,".bin")') trim(restore_batch),mpirank
      call paired_statistics_file(trim(filename),step,t,.false.)
      statistics_step=step
      statistics_time=t
      return
    endif
    call read_consistent_env('ASTR_INSITU_TEST_INITIAL',flag)
    if(formal.and.options%initial_frame) flag='1'
    call require_sample(trim(flag)==''.or.trim(flag)=='0'.or.trim(flag)=='1','invalid initial sampling flag')
    if(trim(flag)/='1'.and..not.statistics_enabled) return
    call require_sample(step==0.and.t==0.e0_real_kind,'initial sampling gate does not support restart')
    call sample_insitu_step(0_int64,t,0.e0_real_kind)
  end subroutine
  subroutine configure_render_schedule()
    character(128) :: step_text,time_text,initial_text,final_text
    integer :: status
    integer(int64) :: interval
    real(real_kind) :: period
    logical :: initial,ok
    if(render_configured) return
    if(formal) then
      render_final=options%final_frame
      call configure_product_schedules(options,render_origin_step,render_origin_time,ok)
      call require_sample(ok,'invalid native product schedules')
      if(options%product_count>0) then
        render_configured=.true.
        return
      endif
      call configure_schedule(render_schedule,trim(options%schedule_mode),options%step_interval, &
        options%time_interval,render_origin_step,render_origin_time,options%initial_frame,options%final_frame,ok)
      call require_sample(ok,'invalid native render schedule')
      render_configured=.true.
      return
    endif
    call read_consistent_env('ASTR_INSITU_TEST_STEP_INTERVAL',step_text)
    call read_consistent_env('ASTR_INSITU_TEST_TIME_INTERVAL',time_text)
    call read_consistent_env('ASTR_INSITU_TEST_INITIAL',initial_text)
    call read_consistent_env('ASTR_INSITU_TEST_FINAL',final_text)
    call require_sample(trim(initial_text)==''.or.trim(initial_text)=='0'.or.trim(initial_text)=='1', &
                        'invalid initial sampling flag')
    call require_sample(trim(final_text)==''.or.trim(final_text)=='0'.or.trim(final_text)=='1', &
                        'invalid final sampling flag')
    initial=trim(initial_text)=='1'
    render_final=trim(final_text)=='1'
    call require_sample(len_trim(step_text)==0.or.len_trim(time_text)==0,'choose only one render schedule mode')
    interval=1
    period=0.e0_real_kind
    if(len_trim(time_text)>0) then
      read(time_text,*,iostat=status) period
      call require_sample(status==0,'invalid time interval')
      interval=0
      call configure_schedule(render_schedule,'time',interval,period,0_int64,0.e0_real_kind,initial,render_final,ok)
    else
      if(len_trim(step_text)>0) then
        read(step_text,*,iostat=status) interval
        call require_sample(status==0,'invalid step interval')
      endif
      call configure_schedule(render_schedule,'steps',interval,period,0_int64,0.e0_real_kind,initial,render_final,ok)
    endif
    call require_sample(ok,'invalid render schedule configuration')
    render_configured=.true.
  end subroutine
  subroutine finish_insitu(read_only)
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
#ifdef _CUDA
    use insitu_statistics_gpu, only: release_statistics_gpu,statistics_transfer_counts
    use insitu_sample_gpu, only: release_device_sampling_gpu
#endif
    use commvar, only: use_gpu
    use parallel, only: mpirank
    integer(int64) :: samples,downloads
#endif
#ifdef ASTR_WITH_CATALYST
    integer :: status
#endif
    logical,optional,intent(in) :: read_only
    logical :: preview
    preview=.false.
    if(present(read_only)) preview=read_only
#ifdef ASTR_WITH_CATALYST
    if(native_device_statistics().and..not.native_output) &
      call render_native_if_due(statistics_step,statistics_time,.true.)
    if(allocated(last_fields)) then
      call render_sample(last_step,last_time,last_xyz,last_fields,last_derived,.true.)
      deallocate(last_xyz,last_fields,last_derived)
    endif
    status=mesh_finish()
    call require_sample(status==0,'Catalyst mesh finalization failed')
#endif
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
    if(native_device_statistics().and..not.preview) call export_native_statistics()
    if(native_device_statistics()) then
      call statistics_transfer_counts(samples,downloads)
      write(*,'(A,I0,A,I0,A,I0)') 'ASTR_INSITU_GPU_STATS rank=',mpirank, &
        ' samples=',samples,' full_output_downloads=',downloads
    endif
    if(formal.and.enabled.and.use_gpu.and.(statistics_enabled.or.options%render)) then
      write(*,'(A,I0,A,I0)') 'ASTR_INSITU_GPU_FLOW rank=',mpirank,' frame_downloads=',native_flow_downloads
    endif
    call release_statistics_gpu()
#endif
#ifdef _CUDA
    call release_device_sampling_gpu()
    call finish_m12_completed_gpu()
#endif
    if(.not.preview) call write_final_statistics()
    if(formal.and.enabled.and.statistics_enabled.and.selected_product_profile()>=5) &
      call finish_wall_statistics(prefix)
    if(formal.and.enabled.and.statistics_enabled.and.options%air5_volume_statistics) &
      call finish_air5_statistics(prefix)
    if(allocated(point_statistics)) deallocate(point_statistics)
    if(allocated(final_statistics)) deallocate(final_statistics)
    call release_selected_runtime()
    call release_insitu_geometry()
#if defined(ASTR_WITH_CATALYST) && defined(ASTR_INSITU_RESOURCE_OBSERVER)
    status=resource_finish()
    call require_sample(status==0,'cannot finalize native resource observer')
#endif
  end subroutine

  subroutine write_final_statistics()
    use parallel, only: mpirank,ig0,jg0,kg0
    use commvar, only: im,jm,km
    character(1200) :: filename
    integer :: unit,status,closed
    if(.not.formal.or..not.enabled.or..not.statistics_enabled) return
    if(.not.allocated(final_statistics)) return
    write(filename,'(A,".statistics.step",I8.8,".rank",I8.8,".bin")') trim(prefix),statistics_step,mpirank
    open(newunit=unit,file=trim(filename),status='new',access='stream',form='unformatted', &
      action='write',convert='little_endian',iostat=status)
    call require_sample(status==0,'cannot create final statistics output')
    write(unit,iostat=status) 'ASTRST01',int([integer(int64) :: &
      1,statistics_step,mpirank,im+1,jm+1,km+1,ig0,jg0,kg0],int32), &
      final_statistics_meta,final_statistics
    close(unit,iostat=closed)
    call require_sample(status==0.and.closed==0,'cannot write final statistics output')
  end subroutine
  subroutine render_sample(step,t,xyz,fields,derived,is_final)
    use commvar, only: im,jm,km,use_gpu
#ifdef _CUDA
    use insitu_statistics_gpu, only: download_statistics_gpu_means
#ifdef ASTR_BUILD_TESTING
    use insitu_statistics_gpu, only: check_device_statistics_gpu_means
#endif
#endif
    use parallel, only: mpirank
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t,xyz(0:im,0:jm,0:km,3),fields(0:im,0:jm,0:km,11)
    real(real_kind),intent(in) :: derived(0:im,0:jm,0:km,14)
    logical,optional,intent(in) :: is_final
    type(velocity_statistics_result) :: mean_result
    real(real_kind),allocatable :: means(:,:,:,:)
    character(128) :: mean_flag
    integer :: i,j,k,has_mean
    logical :: all_covered,any_covered,need_reynolds,need_favre
    character(4096) :: script,backend,root
    character(1200) :: filename
    integer :: status,length,ierr,unit,close_status
    integer(int64) :: crossed
    logical :: ok,emit,final
    final=.false.
    if(present(is_final)) final=is_final
    if(formal) then
      if(.not.options%render) return
      script=options%pipeline_file
    else
      call read_consistent_env('ASTR_INSITU_TEST_PIPELINE',script)
    endif
    root=script
    call MPI_Bcast(root,len(root),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call require_sample(ierr==MPI_SUCCESS.and.root==script,'test pipelines differ')
    if(len_trim(script)==0) return
    call configure_render_schedule()
    if(render_final.and..not.final.and..not.native_device_statistics().and..not.native_output) then
      if(.not.allocated(last_fields)) then
        allocate(last_xyz(0:im,0:jm,0:km,3),last_fields(0:im,0:jm,0:km,11), &
                 last_derived(0:im,0:jm,0:km,14),stat=status)
        call require_sample(status==0,'cannot allocate final-state snapshot')
      endif
      last_xyz=xyz
      last_fields=fields
      last_derived=derived
      last_step=step
      last_time=t
    endif
    emit=.true.
    if(.not.product_schedules_active()) then
      call poll_schedule(render_schedule,int(step,int64),t,final,emit,crossed,ok)
      call require_sample(ok,'invalid render schedule clock')
    endif
    if(.not.emit) return
    if(.not.formal) then
    write(filename,'(A,".schedule.step",I8.8,".rank",I8.8,".txt")') trim(prefix),step,mpirank
    open(newunit=unit,file=trim(filename),status='new',action='write',iostat=status)
    call require_sample(status==0,'cannot create schedule record')
    write(unit,*,iostat=status) step,t,crossed
    close(unit,iostat=close_status)
    call require_sample(status==0.and.close_status==0,'cannot write schedule record')
    endif
#ifdef ASTR_WITH_CATALYST
    if(formal) then
      backend=options%implementation_path
      if(.not.native_bridge_configured) then
        status=mesh_configure(trim(options%output_directory)//c_null_char,int(MPI_COMM_WORLD,c_int))
        call require_sample(status==0,'cannot configure native render device')
        native_bridge_configured=.true.
      endif
    else
    call get_environment_variable('ASTR_INSITU_TEST_BACKEND',backend,length,status)
    call require_sample(status==0.and.length>0,'missing test backend')
    root=backend
    call MPI_Bcast(root,len(root),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call require_sample(ierr==MPI_SUCCESS.and.root==backend,'test backends differ')
    endif
    call read_consistent_env('ASTR_INSITU_TEST_MEAN_STREAMLINES',mean_flag)
    if(formal.and.statistics_enabled) then
      if(.not.product_schedules_active().or.product_scene_due('mean_reynolds_streamlines').or. &
        product_scene_due('mean_favre_streamlines')) mean_flag='1'
    endif
    call require_sample(trim(mean_flag)==''.or.trim(mean_flag)=='1','invalid mean streamline flag')
    has_mean=0
    if(trim(mean_flag)=='1') then
      need_reynolds=product_scene_due('mean_reynolds_streamlines')
      need_favre=product_scene_due('mean_favre_streamlines')
      call require_sample(statistics_enabled,'mean streamlines require statistics')
      allocate(means(0:im,0:jm,0:km,7),stat=status)
      call require_sample(status==0,'cannot allocate mean render fields')
#ifdef _CUDA
      if(formal.and.use_gpu) then
        means=0.e0_real_kind
        call download_statistics_gpu_means(means(0:im-1,0:jm-1,0:km-1,:),all_covered,need_reynolds,need_favre)
        if(all_covered) then
          if(product_schedules_active()) then
            if(need_reynolds) call complete_periodic_endpoints(means(:,:,:,1:3))
            if(need_favre) call complete_periodic_endpoints(means(:,:,:,4:6))
            means(:,:,:,7)=means(0,0,0,7)
          else
            call complete_periodic_endpoints(means)
          endif
        endif
#ifdef ASTR_BUILD_TESTING
        call check_device_statistics_gpu_means(means,all_covered,need_reynolds,need_favre)
#endif
      else
#endif
      call require_sample(allocated(point_statistics),'mean streamlines require point statistics')
      means=0.e0_real_kind
      all_covered=.true.
      any_covered=.false.
      do k=0,km
      do j=0,jm
      do i=0,im
        call read_velocity_statistics(point_statistics(i,j,k),mean_result,ok)
        all_covered=all_covered.and.ok
        any_covered=any_covered.or.ok
        if(need_reynolds) means(i,j,k,1:3)=mean_result%mean_r
        if(need_favre) means(i,j,k,4:6)=mean_result%mean_f
        means(i,j,k,7)=mean_result%duration
      enddo
      enddo
      enddo
      call require_sample(all_covered.eqv.any_covered,'inconsistent mean render coverage')
#ifdef _CUDA
      endif
#endif
      has_mean=merge(1,0,all_covered)
    else
      allocate(means(1,1,1,1))
      means=0.e0_real_kind
    endif
    status=mesh_probe(trim(backend)//c_null_char,trim(script)//c_null_char, &
                     int(MPI_COMM_WORLD,c_int),im+1,jm+1,km+1,step,t,xyz,fields,derived,has_mean,means)
    call require_sample(status==0,'Catalyst mesh probe failed')
#else
    call require_sample(.false.,'test rendering requires ASTR_WITH_CATALYST=ON')
#endif
  end subroutine
  subroutine read_consistent_env(name,value)
    character(*),intent(in) :: name
    character(*),intent(out) :: value
    character(len(value)) :: root
    integer :: status,length,ierr
    value=''
#ifndef ASTR_BUILD_TESTING
    if(name/='ASTR_INSITU_CONFIG'.and.name/='ASTR_OUTPUT_CONFIG') return
#endif
    if(formal.and.name/='ASTR_INSITU_CONFIG'.and.name/='ASTR_OUTPUT_CONFIG'.and. &
      name/='ASTR_INSITU_TEST_PREVIEW_ISOLATION') return
    call get_environment_variable(name,value,length,status)
    call require_sample(status==0.or.status==1,'invalid '//name)
    root=value
    call MPI_Bcast(root,len(root),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call require_sample(ierr==MPI_SUCCESS.and.root==value,'rank mismatch for '//name)
  end subroutine

  subroutine write_channel_wall_sample(step,t,dt)
    use insitu_fields, only: capture_channel_walls
    use parallel, only: mpirank,ig0,jg0,kg0
#ifdef ASTR_GPU_CPP
    use commvar, only: use_gpu
    use insitu_fields, only: catalog_wall_fields_supported
    use insitu_wall_runtime_cpp, only: capture_wall_packet_cpp
#endif
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t,dt
    real(real_kind),allocatable :: coordinates(:,:,:,:),fields(:,:,:,:)
    logical,allocatable :: owned(:,:,:)
    character(1200) :: path
    integer :: unit,status,closed
    integer(int64) :: download_bytes
    integer(int32) :: header(9)
#ifdef ASTR_GPU_CPP
    character(16) :: transport
#endif
    call require_sample(step>=0.and.all(ieee_is_finite([t,dt])).and. &
      ((step==0.and.t==0.e0_real_kind.and.dt==0.e0_real_kind).or.(step>0.and.dt>0.e0_real_kind)), &
      'invalid complete-step wall clock')
#ifdef ASTR_GPU_CPP
    if(use_gpu) then
      call require_sample(catalog_wall_fields_supported(),'wall sample requires an admitted nonreacting wall provider')
      call read_consistent_env('ASTR_INSITU_TEST_DEVICE_TRANSPORT',transport)
      call capture_wall_packet_cpp(transport,4294967296_int64,2147483648_int64,1073741824_int64, &
        coordinates,fields,owned,download_bytes)
    else
#endif
      call capture_channel_walls(coordinates,fields,owned,4294967296_int64,2147483648_int64, &
        1073741824_int64,download_bytes)
#ifdef ASTR_GPU_CPP
    endif
#endif
    if(oracle_io) then
      write(path,'(A,".wall.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
      open(newunit=unit,file=trim(path),status='new',access='stream',form='unformatted', &
        convert='little_endian',action='write',iostat=status)
      call require_sample(status==0,'cannot create wall sample')
      header(1)=1_int32;header(2)=int(step,int32);header(3)=int(mpirank,int32)
      header(4:6)=int(shape(owned),int32)
      header(7)=int(ig0,int32);header(8)=int(jg0,int32);header(9)=int(kg0,int32)
      write(unit,iostat=status) 'ASTRIW01',header,t,dt,coordinates,fields, &
        merge(1_int32,0_int32,owned)
      close(unit,iostat=closed)
      call require_sample(status==0.and.closed==0,'cannot write wall sample')
    endif
    write(*,'(A,I0,A,I0,A,I0,A,I0)') 'ASTR_INSITU_WALL rank=',mpirank,' step=',step, &
      ' owned_nodes=',count(owned),' field_download_bytes=',download_bytes
  end subroutine

  subroutine write_air5_wall_sample(step,t,dt)
    use insitu_fields, only: capture_air5_walls
    use parallel, only: mpirank,ig0,jg0,kg0
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: t,dt
    real(real_kind),allocatable :: coordinates(:,:,:,:),fields(:,:,:,:)
    logical,allocatable :: owned(:,:,:)
    character(1200) :: path
    integer(int32) :: header(9)
    integer :: unit,status,closed
    integer(int64) :: download_bytes
    call require_sample(step>=0.and.all(ieee_is_finite([t,dt])).and. &
      ((step==0.and.t==0.e0_real_kind.and.dt==0.e0_real_kind).or.(step>0.and.dt>0.e0_real_kind)), &
      'invalid complete-step AIR5 wall clock')
    call capture_air5_walls(coordinates,fields,owned,4294967296_int64,2147483648_int64, &
      1073741824_int64,download_bytes)
    if(oracle_io) then
      write(path,'(A,".air5_wall.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
      open(newunit=unit,file=trim(path),status='new',access='stream',form='unformatted', &
        convert='little_endian',action='write',iostat=status)
      call require_sample(status==0,'cannot create AIR5 wall sample')
      header(1:3)=[1_int32,int(step,int32),int(mpirank,int32)]
      header(4:6)=int(shape(owned),int32)
      header(7:9)=int([ig0,jg0,kg0],int32)
      write(unit,iostat=status) 'ASTRAW01',header,t,dt,coordinates,fields,merge(1_int32,0_int32,owned)
      close(unit,iostat=closed)
      call require_sample(status==0.and.closed==0,'cannot write AIR5 wall sample')
    endif
    write(*,'(A,I0,A,I0,A,I0,A,I0)') 'ASTR_INSITU_AIR5_WALL rank=',mpirank,' step=',step, &
      ' owned_nodes=',count(owned),' field_download_bytes=',download_bytes
  end subroutine

  subroutine sample_insitu_step(step,time_end,step_dt)
    use commvar, only: im,jm,km,numq,num_species,flowtype,use_gpu,hm,difschm,lreadgrid
    use bc, only: bctype
    use commarray, only: x
    use parallel, only: mpirank,ig0,jg0,kg0
    integer(int64),intent(in) :: step
    real(real_kind),intent(in) :: time_end,step_dt
    real(real_kind),allocatable :: fields(:,:,:,:),derived(:,:,:,:),manufactured(:,:,:,:)
    character(1024) :: root_prefix
    character(1200) :: filename
    integer :: status,length,ierr,unit,close_status
    integer(int32) :: header(9)
    type(sample_schedule) :: preview
    character(4096) :: on_demand, pipeline
    logical :: emit,ok
    integer(int64) :: crossed
    if(.not.configured) then
      call read_consistent_env('ASTR_INSITU_SAMPLE_PREFIX',prefix)
      root_prefix=prefix
      call MPI_Bcast(root_prefix,len(root_prefix),MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
      call require_sample(ierr==MPI_SUCCESS.and.root_prefix==prefix,'sample prefixes differ between ranks')
      enabled=len_trim(prefix)>0
      configured=.true.
    endif
    if(.not.enabled) return
    call configure_statistics_validation()
    if(formal.and.options%products=='catalog_stats') then
      ! The dynamic catalog is polled later by the completed output observer;
      ! selected-time samples there, before numerical products are evaluated.
      statistics_step=step;statistics_time=time_end;return
    endif
    if(trim(flowtype)=='air5hbl'.and..not.formal) then
      call require_sample(.not.statistics_enabled,'AIR5 wall oracle does not implement cumulative statistics')
      call write_air5_wall_sample(step,time_end,step_dt)
      return
    endif
    if(nonreacting_wall_candidate().and..not.formal) then
      call require_sample(.not.statistics_enabled,'channel wall oracle does not implement statistics')
      call write_channel_wall_sample(step,time_end,step_dt)
      return
    endif
    if(formal.and.options%products=='air5_walls') then
      if(statistics_enabled) then
        call admit_statistics_host()
        call accumulate_wall_statistics(step,time_end,statistics_window,options%host_budget_bytes, &
          options%device_budget_bytes,options%device_reserve_bytes, &
          merge(prefix,repeat(' ',len(prefix)),options%wall_separation),options%postprocess_transport)
        if(options%air5_volume_statistics) call accumulate_air5_statistics(step,time_end,statistics_window, &
          options%air5_volume_reduction)
        statistics_step=step; statistics_time=time_end
      endif
      call render_native_if_due(step,time_end,.false.)
      return
    endif
    if(formal.and.options%products=='channel_walls') then
      if(statistics_enabled) then
        call admit_statistics_host()
        call accumulate_wall_statistics(step,time_end,statistics_window,options%host_budget_bytes, &
          options%device_budget_bytes,options%device_reserve_bytes,device_transport=options%postprocess_transport)
        if(native_device_statistics()) then
          call accumulate_native_device(step,time_end)
        else
          call admit_statistics_host()
          allocate(fields(0:im,0:jm,0:km,11),stat=status)
          call require_sample(status==0,'cannot allocate channel statistics buffer')
          call capture_channel_statistics(fields)
          call accumulate_statistics_validation(step,time_end,fields)
        endif
      endif
      call render_native_if_due(step,time_end,.false.)
      return
    endif
    if(formal.and.options%products=='m12_diagnostics') then
#if defined(_CUDA) || defined(ASTR_GPU_CPP)
#ifdef _CUDA
      if(.not.native_output) call sample_m12_completed_gpu(trim(options%output_directory),step,time_end)
#endif
      call render_native_if_due(step,time_end,.false.)
      return
#else
      call require_sample(.false.,'M12 diagnostics require CUDA')
#endif
    endif
    if(formal.and.(options%products=='boundary_layer'.or.options%products=='sbli_diagnostics'.or. &
      options%products=='sbli_2d')) then
      call require_sample(.not.statistics_enabled,'bounded boundary-layer rendering does not accumulate statistics')
      call require_sample(step>=0.and.ieee_is_finite(time_end).and.ieee_is_finite(step_dt), &
        'nonfinite boundary-layer completed-step metadata')
      call render_native_if_due(step,time_end,.false.)
      return
    endif
    ! Validate the supported state even when this step will not be captured.
    call require_sample(trim(flowtype)=='tgv'.and.numq==5.and.num_species==0, &
                        'initial sampling gate supports five-variable TGV only')
    if(formal.and.options%render.and..not.statistics_enabled) then
      call require_sample(max(im,jm,km)<=256.and.min(im,jm,km)>=3, &
                          'render-only demonstration requires local extents in 3..256')
    else
      call require_sample(max(im,jm,km)<=32.and.min(im,jm,km)>=1, &
                          'initial sampling gate requires local extents <=32')
    endif
    call require_sample((all(bctype==1).or.(formal.and.lreadgrid.and.options%processing_backend=='device'.and. &
      (options%products=='streamlines'.or.options%products=='q_surface'.or.options%products=='curve_demo').and. &
      all(bctype==[1,1,41,41,1,1]))).and.hm>=3.and.trim(difschm)=='643e', &
      'diagnostic gate requires admitted boundaries and explicit sixth-order derivatives')
    call require_sample(step>=0.and.ieee_is_finite(time_end).and.ieee_is_finite(step_dt), &
                        'nonfinite sample metadata')
    call require_sample((step==0.and.time_end==0.e0_real_kind.and.step_dt==0.e0_real_kind).or. &
                        (step>0.and.step_dt>0.e0_real_kind),'invalid completed-step metadata')
    if(native_device_statistics()) then
      call accumulate_native_device(step,time_end)
      call render_native_if_due(step,time_end,.false.)
      return
    endif
    if(native_output.and.formal.and.options%render) then
      call render_native_if_due(step,time_end,.false.)
      return
    endif
    call read_consistent_env('ASTR_INSITU_TEST_ON_DEMAND',on_demand)
    call require_sample(trim(on_demand)==''.or.trim(on_demand)=='0'.or.trim(on_demand)=='1', &
                        'invalid on-demand flag')
    if(trim(on_demand)=='1') then
      call read_consistent_env('ASTR_INSITU_TEST_PIPELINE',pipeline)
      call require_sample(len_trim(pipeline)>0,'on-demand test requires a rendering pipeline')
      call configure_render_schedule()
      ! Preview without consuming a due event; render_sample commits it after capture.
      preview=render_schedule
      call poll_schedule(preview,int(step,int64),time_end,.false.,emit,crossed,ok)
      call require_sample(ok,'invalid on-demand sample clock')
      if(.not.emit.and..not.render_final.and..not.statistics_enabled) then
        render_schedule=preview
        return
      endif
    endif
    if(formal) call admit_statistics_host()
    allocate(fields(0:im,0:jm,0:km,11),stat=status)
    call require_sample(status==0,'cannot allocate sample buffer')
    call capture_sample(fields)
    header=int([integer(int64) :: 1,step,mpirank,im+1,jm+1,km+1,ig0,jg0,kg0],int32)
    if(oracle_io) then
    write(filename,'(A,".step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
    open(newunit=unit,file=trim(filename),status='new',access='stream', &
         form='unformatted',action='write',convert='little_endian',iostat=status)
    call require_sample(status==0,'cannot create sample file')
    write(unit,iostat=status) 'ASTRIS01',header,time_end,step_dt, &
                             x(0:im,0:jm,0:km,1:3),fields
    close(unit,iostat=close_status)
    call require_sample(status==0.and.close_status==0,'cannot write sample file')
    endif
    call canonicalize_sample(fields)
    call accumulate_statistics_validation(step,time_end,fields)
    if(formal.and..not.options%render) return
    if(oracle_io) then
    write(filename,'(A,".canonical.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
    open(newunit=unit,file=trim(filename),status='new',access='stream', &
         form='unformatted',action='write',convert='little_endian',iostat=status)
    call require_sample(status==0,'cannot create canonical sample file')
    write(unit,iostat=status) 'ASTRIC01',header,time_end,step_dt,x(0:im,0:jm,0:km,1:3),fields
    close(unit,iostat=close_status)
    call require_sample(status==0.and.close_status==0,'cannot write canonical sample file')
    endif
    allocate(derived(0:im,0:jm,0:km,14),stat=status)
    call require_sample(status==0,'cannot allocate diagnostic buffer')
    call derive_sample(fields(:,:,:,7:9),derived)
    write(filename,'(A,".derived.step",I8.8,".rank",I8.8,".bin")') trim(prefix),step,mpirank
    if(oracle_io) call write_derived()
    call render_sample(step,time_end,x(0:im,0:jm,0:km,1:3),fields,derived)
    if(step==1.and.oracle_io) then
      allocate(manufactured(0:im,0:jm,0:km,3),stat=status)
      call require_sample(status==0,'cannot allocate manufactured velocity')
      manufactured(:,:,:,1)=sin(x(0:im,0:jm,0:km,1))+sin(x(0:im,0:jm,0:km,2))
      manufactured(:,:,:,2)=-sin(x(0:im,0:jm,0:km,1))+sin(x(0:im,0:jm,0:km,2))
      manufactured(:,:,:,3)=sin(x(0:im,0:jm,0:km,3))
      call derive_sample(manufactured,derived)
      write(filename,'(A,".manufactured.rank",I8.8,".bin")') trim(prefix),mpirank
      call write_derived()
      deallocate(manufactured)
    endif
    deallocate(derived)
    deallocate(fields)
  contains
    subroutine write_derived()
      open(newunit=unit,file=trim(filename),status='new',access='stream', &
           form='unformatted',action='write',convert='little_endian',iostat=status)
      call require_sample(status==0,'cannot create derived sample file')
      write(unit,iostat=status) 'ASTRID01',header,time_end,step_dt,derived
      close(unit,iostat=close_status)
      call require_sample(status==0.and.close_status==0,'cannot write derived sample file')
    end subroutine
  end subroutine
end module
