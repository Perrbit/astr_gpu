!+---------------------------------------------------------------------+
!| This module contains subroutines in hte main computational loop.    |
!+---------------------------------------------------------------------+
!| CHANGE RECORD                                                       |
!| -------------                                                       |
!| 09-02-2021  | Created by J. Fang                                    |
!+---------------------------------------------------------------------+
module mainloop
  use iso_fortran_env, only: int64
  use astr_precision, only: real_kind,clock_kind
  !
  use constdef
  use parallel, only: lio,mpistop,mpirank,qswap,mpirankname,pmax,      &
                      ptime,irk,jrk,irkm,jrkm
  use commvar,  only: im,jm,km,ia,ja,ka,ctime,nstep,lcracon,lreport,   &
                      ltimrpt,rkstep
  use commarray,only: crinod
  use tecio
  use stlaio,   only: get_unit
  use utility,  only: timereporter
  use output_runtime, only: begin_output_runtime,completed_output_runtime,new_output_enabled,initial_output_runtime
  use output_runtime, only: observe_output_adaptive
  use output_runtime, only: refresh_output_mean_statistics,write_scheduled_device_mean_statistics
  use output_runtime, only: validate_output_run_control
  use output_runtime, only: complete_restored_output_probe
  !
  implicit none
  private :: real_kind,clock_kind
  !
  integer(int64) :: loop_counter=0
  integer(int64) :: nxtbakup
  integer :: feqbakup=5
  integer :: fhand_err
  integer(int64) :: nstep0
  real(clock_kind) :: time_start
  logical :: rkfirst_pending=.true.
  real(clock_kind) :: mean_sampling_seconds=0.0_clock_kind,mean_writing_seconds=0.0_clock_kind
  !
  contains
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to advance the solution.                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine steploop
    !
    use commvar,  only: maxstep,time,deltat,feqchkpt,feqwsequ,feqlist, &
                        nsrpt,flowtype,limmbou,use_gpu,lrestart
    use statistic, only: initialize_channel_driver,statout
    use readwrite,only: apply_run_input,timerept,nxtchkpt,nxtwsequ,    &
                        write_validation_rk_snapshot,writemon
    use commcal,  only: cflcal
    use commcal, only: collect_timestep_rates_cpu
    use iso_fortran_env, only: int64
    use mpi, only: MPI_COMM_WORLD,MPI_Abort
    use run_control_runtime, only: active_run,select_run_timestep,poll_run_control,run_is_finished
    use run_control_runtime, only: report_run_control_timing
    use compact_runtime, only: configure_global_compact,release_global_compact
    use me6opti_runtime, only: release_me6_runtime
#ifdef _CUDA
    use me6opti_runtime_gpu, only: release_me6_runtime_gpu
#endif
    use bc, only: bctype
#ifdef _CUDA
    use cfl_gpu, only: collect_cfl_gpu,collect_timestep_rates_gpu
#endif
#ifdef ASTR_GPU_CPP
    use fluid_runtime, only: collect_cfl_cpp,collect_timestep_rates_cpp,cpp_device_context
    use device_state, only: device_state_synchronize
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    use commvar, only: lcomb
    use fluid_runtime, only: report_single_temperature_cfl_cpp
#endif
#endif
    use ibmethod, only: ibforce
    use userdefine,only: udf_eom_set
    use parallel, only : bcast
    use commarray,only: x
    use userdefine, only: udf_setup_before_comp
    use benchmark_runtime, only: begin_complete_step_timing,end_complete_step_timing, &
                                insitu_clock,report_insitu_timing,benchmark_window_due,benchmark_mark_window
    use insitu_session, only: sample_insitu_step,finish_insitu,begin_insitu
    use insitu_catalog_m12, only: finish_catalog_m12_diagnostics
#ifdef COMB
    use fdnn, only: finalize
    use commvar, only: odetype
#endif
#if defined(_CUDA) && defined(ASTR_BUILD_TESTING)
    use m12_insitu_diagnostic_check, only: check_profile_device_sample_gpu,check_profile_render_isolation_gpu
#endif
    !
    ! local data
    real(clock_kind) :: time_beg,time_next_step
    real(real_kind) :: crange,completed_step_dt,next_dt,step_start_time
    integer :: hours,minus,secod,n,i,ios,j,k,tgv_diagnostic_interval,channel_diagnostic_interval
    logical,save :: firstcall = .true.
    logical :: lfex,control_ok,control_changed,mean_write_due
    character(512) :: control_message
    integer,dimension(8) :: value
    integer,allocatable :: idata(:,:)
    real(clock_kind) :: time_total,time_dowhile,time_per_loop,time_save
    real(clock_kind) :: phase_started,window_started,iteration_started
    !
    call configure_global_compact(bctype)
    time_start=ptime()
    time_total  =0.e0_real_kind
    time_save   =0.e0_real_kind
    time_dowhile=0.e0_real_kind
    !
    nstep0=nstep
    !
    if(firstcall) then
      
      ! crange=0.01d0
      ! do j=0,jm
      ! do i=0,im
      !   if( x(i,j,0,1)>=20.d0-crange .and. &
      !       x(i,j,0,1)<=20.d0+crange .and. &
      !       x(i,j,0,2)>=-crange .and. &
      !       x(i,j,0,2)<= crange ) then
      !     crinod(i,j,:)=.true.
      !   else
      !     crinod(i,j,:)=.false.
      !   endif
      ! enddo
      ! enddo
      
      crinod=.false.
      
      firstcall=.false.
      !
    endif
    
    call udf_setup_before_comp()

    if(trim(flowtype)=='channel'.and..not.lrestart) call initialize_channel_driver()
    call begin_output_runtime(loop_counter,rkfirst_pending)
    call apply_run_input()

    nxtchkpt=nstep+feqchkpt
    nxtwsequ=nstep+feqwsequ
    nxtbakup=nstep+feqbakup
    !
    nsrpt   =nstep
    !
    fhand_err=get_unit()
    if(use_gpu.and.lcracon) then
      open(fhand_err,file='errnode'//mpirankname//'.log')
    else
      open(fhand_err,file='errnode.log')
    endif
    call crashcheck(.false.)
    call select_next_dt()
    call sample_completed_mean_statistics(0.0_real_kind)
    call complete_restored_output_probe(loop_counter,rkfirst_pending)
    !
    ! if(lio .and. lreport .and. ltimrpt) call timereporter(routine='steploop',timecost=time_dowhile,  &
    !                           message='init file')
    
    time_beg=ptime()
    phase_started=insitu_clock()
    call observe_output_adaptive(nstep,time)
    call begin_insitu(nstep,time)
    call report_insitu_timing('insitu_initialization_inclusive',phase_started,nstep)
    call initial_output_runtime(loop_counter,rkfirst_pending)
    call configure_completed_diagnostics(tgv_diagnostic_interval,channel_diagnostic_interval)
    if(tgv_diagnostic_interval>0) call sample_completed_tgv(tgv_diagnostic_interval)
    if(channel_diagnostic_interval>0) call sample_completed_channel(channel_diagnostic_interval)

    window_started=insitu_clock()
    if(benchmark_window_due(0_int64)) call mark_wall_window(0_int64)
    do while(.not.run_is_finished(int(nstep,int64),time))

      iteration_started=insitu_clock()
      call begin_complete_step_timing()
      completed_step_dt=deltat
      step_start_time=time
      phase_started=insitu_clock()
      call time_integration_rk
      call report_insitu_timing('rk_call_inclusive',phase_started,nstep+1)
      call crashcheck(.true.)
      call report_insitu_timing('advance_inclusive',phase_started,nstep+1)
#if defined(_CUDA) && defined(ASTR_BUILD_TESTING)
      call check_profile_device_sample_gpu()
#endif
#ifdef ASTR_AIR5_CHEMISTRY
      call writemon(time+completed_step_dt)
#endif

      if(.not.use_gpu.and.mod(nstep+1,feqchkpt)==0) call write_validation_rk_snapshot()

      if(feqlist>0.and.mod(nstep,feqchkpt)==0) then
        !
        nxtchkpt=nstep+feqchkpt
        !
#ifdef ASTR_GPU_CPP
        if(use_gpu) then
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
          if(lcomb) then
            call report_single_temperature_cfl_cpp(completed_step_dt)
          else
#endif
          call cflcal(completed_step_dt,collect_cfl_cpp)
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
          endif
#endif
        else
#endif
#ifdef _CUDA
        if(use_gpu) then
          call cflcal(completed_step_dt,collect_cfl_gpu)
        else
#endif
          call cflcal(completed_step_dt)
#ifdef _CUDA
        endif
#endif
#ifdef ASTR_GPU_CPP
        endif
#endif
        !
        time_per_loop=ptime()-time_start

        if(lio) then

          write(*,'(A,I0,A,F16.8,A)')' ** time cost at step',nstep,':',time_per_loop-time_save,'s'

          time_save=time_per_loop

          ! write(*,'(A,I0)',advance='no')'  ** next checkpoint at step : ',nxtchkpt
          ! !
          ! if(loop_counter==0) then
          !   write(*,*)''
          ! else
          !   !
          !   time_next_step=(ctime(2)-ctime(6))*dble(feqchkpt)/dble(nstep-nsrpt)
          !   hours=int(time_next_step/3600.d0)
          !   minus=int((time_next_step-3600.d0*dble(hours))/60.d0)
          !   secod=time_next_step-3600.d0*dble(hours)-60.d0*dble(minus)
          !   !
          !   write(*,'(3(A,I0),A)',advance='no')', after ',hours,'h:',  &
          !                                      minus,'m:',secod,'s'
          !   call date_and_time(VALUES=value)
          !   !
          !   secod=secod+value(7)
          !   if(secod>=60) then
          !     secod=secod-60
          !     minus=minus+1
          !   endif
          !   minus=minus+value(6)
          !   if(minus>=60) then
          !     minus=minus-60
          !     hours=hours+1
          !   endif
          !   hours=hours+value(5)
          !   if(hours>=24) then
          !     hours=hours-24
          !   endif
          !   !
          !   write(*,'(3(A,I0))')', estimated at ',hours,':',minus,':',secod
          !   !
          !   time_next_step=ctime(2)*dble(maxstep-nstep)/dble(nstep-nsrpt)
          !   hours=int(time_next_step/3600.d0)
          !   minus=int((time_next_step-3600.d0*dble(hours))/60.d0)
          !   secod=time_next_step-3600.d0*dble(hours)-60.d0*dble(minus)
          !   !
          !   write(*,'(3(A,I0),A)',advance='no')'  ** job ends after ', &
          !                               hours,'h:',minus,'m:',secod,'s'
          !   call date_and_time(VALUES=value)
          !   !
          !   secod=secod+value(7)
          !   if(secod>=60) then
          !     secod=secod-60
          !     minus=minus+1
          !   endif
          !   minus=minus+value(6)
          !   if(minus>=60) then
          !     minus=minus-60
          !     hours=hours+1
          !   endif
          !   hours=hours+value(5)
          !   if(hours>=24) then
          !     hours=hours-24
          !   endif
          !   !
          !   write(*,'(3(A,I0))')', estimated at ',hours,':',minus,':',secod
          !   !
          !   nsrpt=nstep
          !   !
          !   if(lio .and. lreport .and. ltimrpt) call timereporter(routine='steploop',timecost=time_dowhile,  &
          !                     message='main loop')
          ! endif
          !
        endif
        !
        ! call timerept
        !
        ! if(limmbou) call ibforce
        !
        loop_counter=0
        !
      endif
      !
      call udf_eom_set
      !
      loop_counter=loop_counter+1
      nstep=nstep+1
      time=time+completed_step_dt
      ! Settle the completed interval before accepting controls for future steps.
      call sample_completed_mean_statistics(completed_step_dt,mean_write_due)
      call poll_run_control(nstep,time,MPI_COMM_WORLD,control_changed,control_ok,control_message, &
        validate_output_run_control)
      if(.not.control_ok.and.lio) write(*,'(A,I0,2A)') &
        'ASTR_RUN update rejected at complete_step=',nstep,': ',trim(control_message)
      if(control_changed) then
        call apply_run_input()
        if(lio) write(*,'(A,I0,A,ES24.16E3,A,I0,5(A,ES24.16E3))') &
          'ASTR_RUN accepted complete_step=',nstep,' time=',time,' mode=',active_run%timestep%mode, &
          ' cfl_target=',active_run%timestep%cfl_target,' growth_factor=',active_run%timestep%growth_factor, &
          ' max_dt=',active_run%timestep%max_dt,' initial_dt=',active_run%timestep%initial_dt, &
          ' fixed_dt=',active_run%timestep%fixed_dt
      endif
      ! Predict from the completed, repaired state before publishing dt_next.
      call select_next_dt()
      ! Publish the old schedule's write with the newly selected dt_next.
      if(mean_write_due) call write_completed_mean_statistics(completed_step_dt)
      if(control_changed) call sample_completed_mean_statistics(0.0_real_kind)
      if(lio) write(*,'(A,I0,4(A,ES24.16E3))') 'ASTR_TIMESTEP complete_step=',nstep, &
        ' time_start=',step_start_time,' time_end=',time,' dt_used=',completed_step_dt,' dt_next=',deltat
      phase_started=insitu_clock()
      call observe_output_adaptive(nstep,time)
#if defined(_CUDA) && defined(ASTR_BUILD_TESTING)
      call check_profile_render_isolation_gpu(.true.)
#endif
      call sample_insitu_step(nstep,time,completed_step_dt)
#if defined(_CUDA) && defined(ASTR_BUILD_TESTING)
      call check_profile_render_isolation_gpu(.false.)
#endif
      call report_insitu_timing('insitu_sample_inclusive',phase_started,nstep)
      call end_complete_step_timing(nstep-1)
      phase_started=insitu_clock()
      call completed_output_runtime(completed_step_dt,loop_counter,rkfirst_pending)
      call report_insitu_timing('completed_output_inclusive',phase_started,nstep)
      if(tgv_diagnostic_interval>0) call sample_completed_tgv(tgv_diagnostic_interval)
      if(channel_diagnostic_interval>0) call sample_completed_channel(channel_diagnostic_interval)
      call report_insitu_timing('completed_step_inclusive',iteration_started,nstep)
      if(benchmark_window_due(int(nstep,int64)-nstep0)) call mark_wall_window(int(nstep,int64)-nstep0)
      !
    enddo
    call report_insitu_timing('completed_window',window_started,nstep)
    call report_run_control_timing(MPI_COMM_WORLD)
    call report_mean_statistics_timing()
    !
    ! if(limmbou) call timerept
    !
    ! call ibforce
    !
    time_total=ptime()-time_start
    phase_started=insitu_clock()
    block
      use insitu_temporal_runtime, only: finish_temporal_products
      call finish_temporal_products()
    end block
    call finish_catalog_m12_diagnostics()
    call finish_insitu()
    call statout(finishing=.true.)
#ifdef COMB
    if(odetype=='dnn') call finalize()
#endif
    call release_global_compact()
    call release_me6_runtime()
#ifdef _CUDA
    call release_me6_runtime_gpu()
#endif
    call report_insitu_timing('insitu_finalize_inclusive',phase_started,nstep)
    !
    ! if(lio .and. lreport .and. ltimrpt) call timereporter(timecost=time_total,mode='final')
    !
    ! call errest
    !
  contains
    subroutine mark_wall_window(step)
      integer(int64),intent(in) :: step
#ifdef ASTR_GPU_CPP
      integer :: status,ignored
      if(use_gpu) then
        status=device_state_synchronize(cpp_device_context())
        if(status/=0) call MPI_Abort(MPI_COMM_WORLD,status,ignored)
      endif
#endif
      call benchmark_mark_window(step)
    end subroutine
    subroutine select_next_dt()
#ifdef ASTR_GPU_CPP
      if(use_gpu) then
        call select_run_timestep(collect_timestep_rates_cpp,MPI_COMM_WORLD,deltat,next_dt,control_ok,control_message)
      else
#endif
#ifdef _CUDA
      if(use_gpu) then
        call select_run_timestep(collect_timestep_rates_gpu,MPI_COMM_WORLD,deltat,next_dt,control_ok,control_message)
      else
#endif
        call select_run_timestep(collect_timestep_rates_cpu,MPI_COMM_WORLD,deltat,next_dt,control_ok,control_message)
#ifdef _CUDA
      endif
#endif
#ifdef ASTR_GPU_CPP
      endif
#endif
      if(.not.control_ok) then
        if(lio) write(*,'(2A)') 'ASTR_TIMESTEP selection failed: ',trim(control_message)
        call MPI_Abort(MPI_COMM_WORLD,90,ios)
      endif
      deltat=next_dt
    end subroutine
  end subroutine steploop

  subroutine configure_completed_diagnostics(tgv,channel)
    use mpi, only: MPI_COMM_WORLD,MPI_INTEGER,MPI_Bcast,MPI_Abort
    use commvar, only: flowtype,ndims,nondimen,lreadgrid,numq,use_gpu
    use bc, only: bctype
    integer,intent(out) :: tgv,channel
    integer :: intervals(2),ierr,ignored
    if(lio) then
      intervals(1)=diagnostic_interval('ASTR_TGV_COMPLETE_STATS_INTERVAL')
      intervals(2)=diagnostic_interval('ASTR_CHANNEL_COMPLETE_STATS_INTERVAL')
      if(intervals(1)>0) then
        if(flowtype/='tgv'.or.ndims/=3.or.numq/=5.or..not.nondimen.or.lreadgrid.or.any(bctype/=1)) intervals(1)=-1
      endif
      if(intervals(2)>0) then
        if(flowtype/='channel'.or.ndims/=3.or.numq/=5.or..not.nondimen.or. &
          any(bctype/=[1,1,41,41,1,1])) intervals(2)=-1
      endif
#ifndef ASTR_GPU_CPP
      if(use_gpu) then
        where(intervals>0) intervals=-1
      endif
#endif
      if(intervals(1)<0) write(*,'(A)') &
        'ASTR_TGV_COMPLETE_STATS_INTERVAL requires a nonnegative interval and generated periodic 3-D CPU/C++ GPU TGV'
      if(intervals(2)<0) write(*,'(A)') &
        'ASTR_CHANNEL_COMPLETE_STATS_INTERVAL requires a nonnegative interval and nondimensional bc41 CPU/C++ GPU channel'
    endif
    call MPI_Bcast(intervals,2,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if(ierr/=0) call MPI_Abort(MPI_COMM_WORLD,ierr,ignored)
    if(any(intervals<0)) call MPI_Abort(MPI_COMM_WORLD,1,ignored)
    tgv=intervals(1)
    channel=intervals(2)
  contains
    integer function diagnostic_interval(name) result(interval)
      character(*),intent(in) :: name
      character(32) :: value
      integer :: status
      interval=0
      call get_environment_variable(name,value,status=status)
      if(status==0.and.len_trim(value)>0) then
        read(value,*,iostat=status) interval
        if(status/=0) interval=-1
      elseif(status/=0.and.status/=1) then
        interval=-1
      endif
    end function
  end subroutine

  subroutine sample_completed_channel(interval)
    use mpi, only: MPI_COMM_WORLD,MPI_Allreduce,MPI_SUM,MPI_Abort
    use astr_precision_mpi, only: mpi_real_type
    use commvar, only: time,use_gpu
    use parallel, only: jg0
    use statistic, only: channel_wall_moments_cpu
#ifdef ASTR_GPU_CPP
    use fluid_runtime, only: cpp_channel_wall_moments
#endif
    integer,intent(in) :: interval
    integer :: side,ierr,ignored
    real(real_kind) :: local(11,0:1),total(11,0:1)
    if(mod(nstep,int(interval,int64))/=0) return
    local=0.e0_real_kind
    do side=0,1
      if(side==0.and.jg0/=0) cycle
      if(side==1.and.jg0+jm/=ja) cycle
      if(jm<5) then
        write(*,'(A,I0)') 'Completed channel diagnostics need five inner nodes on wall rank ',mpirank
        call MPI_Abort(MPI_COMM_WORLD,1,ignored)
      endif
#ifdef ASTR_GPU_CPP
      if(use_gpu) then
        call cpp_channel_wall_moments(side,local(:,side))
      else
#endif
        call channel_wall_moments_cpu(side,local(:,side))
#ifdef ASTR_GPU_CPP
      endif
#endif
    enddo
    call MPI_Allreduce(local,total,22,mpi_real_type,MPI_SUM,MPI_COMM_WORLD,ierr)
    if(ierr/=0) call MPI_Abort(MPI_COMM_WORLD,ierr,ignored)
    total=total/(real(ia,real_kind)*real(ka,real_kind))
    if(lio) then
      do side=0,1
        write(*,'(A,1X,I0,1X,ES24.16E3,1X,I0,11(1X,ES24.16E3))') &
          'ASTR_CHANNEL_COMPLETE_STATS',nstep,time,side,total(:,side)
      enddo
    endif
  end subroutine

  subroutine sample_completed_tgv(interval)
    use commvar, only: time,use_gpu
    use commarray, only: vel,tmp
    use comsolver, only: gradcal
    use parallel, only: dataswap
    use statistic, only: kenergycal,enstophycal,diss_rate_cal
#ifdef ASTR_GPU_CPP
    use fluid_runtime, only: cpp_completed_tgv_statistics
#endif
    integer,intent(in) :: interval
    real(real_kind) :: values(3)
    if(mod(nstep,int(interval,int64))/=0) return
#ifdef ASTR_GPU_CPP
    if(use_gpu) then
      call cpp_completed_tgv_statistics(values)
    else
#endif
      call dataswap(vel)
      call dataswap(tmp)
      call gradcal()
      values(1)=kenergycal()
      values(2)=enstophycal()
      values(3)=diss_rate_cal()
#ifdef ASTR_GPU_CPP
    endif
#endif
    if(lio) write(*,'(A,1X,I0,4(1X,ES24.16E3))') 'ASTR_TGV_COMPLETE_STATS',nstep,time,values
  end subroutine

  subroutine sample_completed_mean_statistics(dt_used,writing_pending)
    use iso_fortran_env, only: int64
    use commvar, only: use_gpu,lavg,lcomb,time,num_species,turbmode
    use commarray, only: vel,tmp,spc,tke,omg
    use parallel, only: dataswap
    use statistic, only: meanflowcal,reset_mean_statistics_window
    use comsolver, only: gradcal
    use run_control_runtime, only: active_run,poll_mean_statistics
    use validation_io, only: write_compact_statistics_validation_snapshot
#ifdef ASTR_GPU_CPP
    use production_statistics_runtime, only: accumulate_compact_statistics_cpp,reset_compact_statistics_cpp
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_runtime_cpp, only: sample_air5_mean_cpp
    use chemistry_mean_statistics_cpp, only: reset_air5_mean_statistics_cpp
#endif
#endif
#ifdef _CUDA
    use halo_exchange_gpu, only: exchange_field_halo_gpu
    use commarray_gpu, only: vel_d,tmp_d
    use gradcal_gpu, only: compute_gradcal_gpu
    use production_statistics_gpu, only: accumulate_compact_statistics_gpu,reset_compact_statistics_window_gpu
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_mean_statistics_gpu, only: accumulate_air5_mean_statistics_gpu,reset_air5_mean_statistics_gpu, &
      set_air5_mean_sampling_gpu
#endif
#endif
    real(real_kind),intent(in) :: dt_used
    logical,optional,intent(out) :: writing_pending
    logical :: sample,writing,new_window,changed,ok
    real(clock_kind) :: started
    call refresh_output_mean_statistics()
    call poll_mean_statistics(int(nstep,int64),time,sample,writing,new_window,changed,ok)
    if(.not.ok) then
      if(lio) write(*,'(A)') 'invalid completed-step mean statistics schedule'
      call mpistop()
    endif
    if(changed.and.lio) write(*,'(A,I0,A,ES24.16E3,A,L1,2A,A,I0,A,ES24.16E3,2A,A,I0,A,ES24.16E3)') &
      'ASTR_MEAN_SCHEDULE step=',nstep,' time=',time,' enabled=',lavg, &
      ' sample_clock=',trim(active_run%statistics%sample_clock),' sample_steps=',active_run%statistics%sample_steps, &
      ' sample_time=',active_run%statistics%sample_time,' write_clock=',trim(active_run%statistics%write_clock), &
      ' write_steps=',active_run%statistics%write_steps,' write_time=',active_run%statistics%write_time
    if(new_window) then
      call reset_mean_statistics_window()
#ifdef ASTR_GPU_CPP
      if(use_gpu) then
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb) then
          call reset_air5_mean_statistics_cpp()
        else
#endif
          call reset_compact_statistics_cpp()
#ifdef ASTR_AIR5_CHEMISTRY
        endif
#endif
      endif
#endif
#ifdef _CUDA
      if(use_gpu) then
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb) then
          call reset_air5_mean_statistics_gpu()
        else
#endif
          call reset_compact_statistics_window_gpu()
#ifdef ASTR_AIR5_CHEMISTRY
        endif
#endif
      endif
#endif
    endif
    if(sample) then
      started=ptime()
#ifdef ASTR_GPU_CPP
      if(use_gpu) then
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb) then
          call sample_air5_mean_cpp()
        else
#endif
          call accumulate_compact_statistics_cpp()
#ifdef ASTR_AIR5_CHEMISTRY
        endif
#endif
      else
#endif
#ifdef _CUDA
      if(use_gpu) then
        ! Explicit-shape sequence association presents the scalar as one field.
        call exchange_field_halo_gpu(vel_d,3)
        call exchange_field_halo_gpu(tmp_d,1)
        call compute_gradcal_gpu()
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb) then
          call set_air5_mean_sampling_gpu(.true.)
          call accumulate_air5_mean_statistics_gpu()
        else
#endif
          call accumulate_compact_statistics_gpu()
#ifdef ASTR_AIR5_CHEMISTRY
        endif
#endif
      else
#endif
        call dataswap(vel)
        call dataswap(tmp)
        if(num_species>0) call dataswap(spc)
        if(trim(turbmode)=='k-omega') then
          call dataswap(tke)
          call dataswap(omg)
        endif
        call gradcal()
        call meanflowcal()
        call write_compact_statistics_validation_snapshot()
#ifdef _CUDA
      endif
#endif
#ifdef ASTR_GPU_CPP
      endif
#endif
      mean_sampling_seconds=mean_sampling_seconds+ptime()-started
    endif
    if(present(writing_pending)) then
      writing_pending=writing
    else if(writing) then
      call write_completed_mean_statistics(dt_used)
    endif
  end subroutine

  subroutine write_completed_mean_statistics(dt_used)
    use commvar, only: use_gpu
    use readwrite, only: writemeanflow
    real(real_kind),intent(in) :: dt_used
    real(clock_kind) :: started
    started=ptime()
    if(use_gpu) then
      call write_scheduled_device_mean_statistics(dt_used)
    else
      call writemeanflow()
    endif
    mean_writing_seconds=mean_writing_seconds+ptime()-started
  end subroutine

  subroutine report_mean_statistics_timing()
    use mpi
    real(clock_kind) :: local(2),slowest(2)
    integer :: status,ignored
    local=[mean_sampling_seconds,mean_writing_seconds]
    call MPI_Reduce(local,slowest,2,MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,status)
    if(status/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,status,ignored)
    if(lio) write(*,'(A,2(A,ES24.16E3))') 'ASTR_MEAN_TIMING including_initial_seed', &
      ' sample_max_seconds=',slowest(1),' write_max_seconds=',slowest(2)
  end subroutine
  !+-------------------------------------------------------------------+
  !| The end of the subroutine steploop.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to calculate error to estimate order of        |
  !| accuracy.                                                         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine errest
    !
    use commvar, only : flowtype,xmin,xmax,ymin,ymax,zmin,zmax,time
    use commarray,only: x,vel,rho,prs,spc,tmp,q,acctest_ref
    use parallel, only: psum,pmax,mpirankname
    !
    real(real_kind) :: l1error,l2error,lineror
    !
    integer :: i,j,k,fh
    real(real_kind) :: xc,yc,zc,rvor,radi2,var1
    !
    if(trim(flowtype)=='accutest') then
      !
      ! error calculation
      l1error=0.e0_real_kind
      l2error=0.e0_real_kind
      lineror=0.e0_real_kind
      !
      do i=0,im
        !
        var1=(acctest_ref(i)-spc(i,0,0,1))
        !
        l1error=l1error+abs(var1)
        l2error=l2error+var1**2
        lineror=max(lineror,abs(var1))
        !
        ! if(lio) print*,i,acctest_ref(i),spc(i,0,0,1)
        !
      enddo
      !
      ! print*,l1error,dble(ia)
      l1error=psum(l1error)/real(ia,real_kind)
      l2error=sqrt(psum(l2error)/real(ia,real_kind))
      lineror=pmax(lineror)
      !
      if(lio) then
        print*,' ** nstep= ',nstep,'time= ',time
        write(*,'(2X,A7,3(1X,A13))')'mx','L1_error','L2_error','L∞_error'
        write(*,'(2X,I7,3(1X,E13.6E2))')ia,l1error,l2error,lineror
      endif
      !
      fh=get_unit()
      open(fh,file='prof'//mpirankname//'.dat')
      do i=0,im
        write(fh,*)x(i,0,0,1),acctest_ref(i),spc(i,0,0,1)
      enddo
      close(fh)
      print*,' << prof',mpirankname,'.dat ... done.'
      !
    endif
    !
  end subroutine errest
  !+-------------------------------------------------------------------+
  !| The end of the subroutine errest.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine advances the field solution in time using 3-step  |
  !| 3rd-rder Rungle-Kutta scheme.                                     |
  !+-------------------------------------------------------------------+
  !| rk3: Gottlieb, S., & Shu, C. W. (1998). Total variation           |
  !| diminishing Runge-Kutta schemes. Math. Comput., 67, 73-85         |
  !| rk4: A. Dipankar, T.K. Sengupta, Symmetrized compact scheme for   |
  !| receptivity study of 2D transitional channel flow, Journal of     |
  !| Computational Physics 215 (2006) 245–273.                         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 27-Nov-2018: Created by J. Fang @ STFC Daresbury Laboratory       |
  !| 04-Nov-2024: add all explicit rk time integrator into one routine |
  !+-------------------------------------------------------------------+
  subroutine time_integration_rk(timerept)
#ifdef ASTR_GPU_CPP
    use fluid_runtime, only: cpp_time_integration
#endif
    !
    use commvar,  only : im,jm,km,numq,deltat,lfilter,feqchkpt,hm,     &
                         lavg,feqavg,nstep,limmbou,turbmode,feqslice,  &
                         feqwsequ,lwslic,lreport,flowtype,     &
                         ndims,num_species,maxstep,rkscheme,use_gpu,lcomb,iomode,conschm,difschm,diffterm
    use commarray,only : x,q,qrhs,rho,vel,prs,tmp,spc,jacob,dvel,dtmp,bnorm_j0,bnorm_jm
    use fludyna,  only : updatefvar
    use numerical_forms, only: convection_form,viscous_form
    use comsolver,only : filterq,filter2e,gradcal
    use sponge_layer,only : spongefilter
    use solver,   only : rhscal
    use bc,       only : boucon,immbody,bctype,twall,turbinf,apply_high_order_wall_state
#ifdef ASTR_BUILD_TESTING
    use boundary_high_order, only: high_order_wall_enabled,high_order_boundary_enabled,h1_stage_budget_candidate
    use validation_io, only: check_h1_cpu_stage_state,check_h1_cpu_properties
#endif
    use parallel, only : qswap
    use conservative_boundary_runtime, only: conservative_boundary, &
                           apply_conservative_boundary_stage
    use validation_io, only: rhs_validation_requested,write_rhs_validation_snapshot, &
                             write_q_validation_snapshot, &
                             write_primitive_validation_snapshot,write_gradient_validation_snapshot
    use benchmark_runtime, only: benchmark_cpu_rk_timing_enabled
#ifdef ASTR_AIR5_CHEMISTRY
    use iso_fortran_env, only: real64
    use chemistry_flow_runtime, only: air5_reacting_flowtype,air5_open_x_flowtype, &
                                     air5_hbl_flowtype,air5_conservative_filter
    use chemistry_flow_solver, only: air5_chemistry_half_step, &
                                     air5_save_filter_species_base, &
                                     air5_limit_filtered_state,air5_compensation_filter_state,air5_filter_conservative
    use chemistry_postshock_boundary, only: apply_air5_postshock_boundary
    use chemistry_hbl_boundary, only: apply_air5_hbl_boundary
    use chemistry_compensation, only: air5_compensated,air5_carry,air5_origin, &
      air5_origin_carry,compensated_add,compensated_rk
#endif
#ifdef COMB
    use thermchem,only : imp_euler_ode,heatrate
    use fdnn
    use commvar,  only : odetype
#endif 
#ifdef _CUDA
    use gpu_runtime, only : gpu_time_integration_rk,gpu_prepare_rkfirst_stats, &
                            gpu_write_flow_statistics,gpu_exchange_solution_halo, &
                            gpu_sync_flow_to_host,gpu_restore_stats_snapshot, &
                            gpu_prepare_compact_statistics_checkpoint, &
                            gpu_commit_compact_statistics_checkpoint, &
                            gpu_begin_complete_step_timing, &
                            gpu_end_complete_step_timing
#endif
    use readwrite, only : writechkpt,writeslice
    use insitu_session, only: save_insitu_pair,capture_insitu_cpu_checkpoint
#ifdef _CUDA
    use checkpoint_gpu, only: prepare_exact_checkpoint_gpu,commit_exact_checkpoint_gpu
#endif
    use userdefine, only : udf_write
    !
    ! argument
    logical,intent(in),optional :: timerept
    !
    ! local data
    logical,save :: firstcall = .true.
    real(real_kind),allocatable,save :: rkcoe(:,:)
    integer :: i,j,k,m
    real(clock_kind) :: time_beg,time_beg_rhs,time_beg_sta,time_beg_io
    real(real_kind),allocatable,save :: qsave(:,:,:,:)
#ifdef ASTR_BUILD_TESTING
    real(real_kind),allocatable,save :: h1_common_source(:,:,:,:)
#endif
    real(real_kind),allocatable :: rhsav(:,:,:,:)
    integer :: dt_ratio,jdnn,idnn
    real(real_kind) :: hrr
    real(clock_kind) :: time_beg_2
    real(clock_kind) :: cpu_rk_seconds,cpu_statistics_start,cpu_statistics_seconds
    real(clock_kind),save :: subtime=0.e0_clock_kind
    integer(int64),save :: n_rk_steps
    logical :: gpu_checkpoint_due
    logical :: gpu_slice_due
    logical :: nscbc_boundary_halo_required
    logical :: conservative_case
    logical :: dynamic_inflow_output
    logical :: air5_reacting_case
    logical :: air5_open_x_case
    logical :: air5_hbl_case
    logical :: cpu_rk_timing
    logical :: refresh_filtered_primitives
    !
    time_beg=ptime()
    cpu_rk_timing=benchmark_cpu_rk_timing_enabled()
    cpu_statistics_seconds=0.e0_clock_kind
#ifdef ASTR_GPU_CPP
    if(use_gpu) then
      call cpp_time_integration(time_start)
      rkfirst_pending=.false.
      return
    endif
#endif
    conservative_case=conservative_boundary%enabled
    refresh_filtered_primitives=.not.lcomb.and.numq==5.and.num_species==0.and. &
      (convection_form=='keep'.or.viscous_form=='me6_opti'.or.(conschm(4:4)=='e'.and.difschm(4:4)=='e').or. &
      (conschm=='643c'.and.difschm=='643e').or. &
      ((conschm=='643c'.or.conschm=='743e').and.difschm=='643c'))
    dynamic_inflow_output=bctype(1)==11 .and. trim(turbinf)=='intp'
    air5_reacting_case=.false.
    air5_open_x_case=.false.
    air5_hbl_case=.false.
#ifdef ASTR_AIR5_CHEMISTRY
    air5_reacting_case=lcomb .and. air5_reacting_flowtype(flowtype)
    air5_open_x_case=lcomb .and. air5_open_x_flowtype(flowtype)
    air5_hbl_case=lcomb .and. air5_hbl_flowtype(flowtype)
    if(air5_compensated .and. lcracon) &
      error stop 'AIR5 compensation does not support automatic crash-fix state replacement'
#endif

#ifdef _CUDA
    if(use_gpu) then
      call gpu_begin_complete_step_timing()
      gpu_checkpoint_due = nstep > 0 .and. mod(nstep,feqchkpt)==0 .and..not.new_output_enabled()
      gpu_slice_due = nstep > 0 .and. lwslic .and. mod(nstep,feqslice)==0 .and..not.new_output_enabled()
      if(gpu_checkpoint_due .or. gpu_slice_due) then
        call gpu_sync_flow_to_host()
        if(gpu_checkpoint_due) call prepare_exact_checkpoint_gpu()
        if(flowtype(1:2)/='0d' .and. .not.conservative_case .and. &
           .not.dynamic_inflow_output .and. .not.air5_open_x_case .and. &
           .not.air5_hbl_case) then
          ! Match the CPU checkpoint phase without mutating resident device state.
          nscbc_boundary_halo_required = any(bctype == 22) .or. any(bctype == 52)
          if(nscbc_boundary_halo_required) call qswap(timerept=ltimrpt)
          call boucon
          call qswap(timerept=ltimrpt)
        endif
      endif
      call gpu_prepare_rkfirst_stats()
      if(flowtype(1:2)/='0d') call gpu_exchange_solution_halo()
      call gpu_write_flow_statistics()
      call gpu_restore_stats_snapshot()
      if(gpu_slice_due) then
        call writeslice(ctime(23),include_derivatives=.false.)
      endif
      if(gpu_checkpoint_due) then
        call gpu_prepare_compact_statistics_checkpoint()
        call writechkpt()
        call commit_exact_checkpoint_gpu()
        call gpu_commit_compact_statistics_checkpoint()
      call save_insitu_pair()
      endif
      call gpu_time_integration_rk(.true.,.false.)
      call gpu_end_complete_step_timing()
      return
    endif
#elif !defined(ASTR_GPU_CPP)
    if(use_gpu) then
      stop 'Input requested use_gpu=t, but this binary was not built with ASTR_WITH_CUDA=ON'
    endif
#endif
    
    if(air5_reacting_case .and. nstep>0 .and. mod(nstep,feqchkpt)==0.and..not.new_output_enabled()) then
      if(iomode/='n') then
        ! AIR5 restart files represent the complete state before Strang splitting.
        call writechkpt()
        call udf_write
      endif
    endif

#ifdef COMB
    if(odetype=='dnn') then 
      if(nstep==nstep0) then
        call initialization
        call initialize_locell(im,jm,km)
      endif 
      dnnidx(:,:,:)=1
      jdnn=0
      dt_ratio=delta_t/deltat
    endif 
#endif

    if(firstcall) then

      if(rkscheme=='rk3') then

        allocate(rkcoe(3,3))

        rkcoe(1,1)=1.e0_real_kind
        rkcoe(2,1)=0.e0_real_kind
        rkcoe(3,1)=1.e0_real_kind
        !
        rkcoe(1,2)=0.75e0_real_kind
        rkcoe(2,2)=0.25e0_real_kind
        rkcoe(3,2)=0.25e0_real_kind
        !
        rkcoe(1,3)=num1d3
        rkcoe(2,3)=num2d3
        rkcoe(3,3)=num2d3

        n_rk_steps=3
        !
      elseif(rkscheme=='rk4') then

        allocate(rkcoe(2,4))

        rkcoe(1,1)=0.5e0_real_kind
        rkcoe(1,2)=0.5e0_real_kind
        rkcoe(1,3)=1.e0_real_kind
        rkcoe(1,4)=num1d6
        !
        rkcoe(2,1)=1.e0_real_kind
        rkcoe(2,2)=2.e0_real_kind
        rkcoe(2,3)=2.e0_real_kind
        rkcoe(2,4)=1.e0_real_kind

        n_rk_steps=4

      else
        stop ' rkscheme error @  time_integration_rk'
      endif
      !
      allocate(qsave(0:im,0:jm,0:km,1:numq))

      firstcall=.false.
      !
    endif

    if(loop_counter>0) call capture_insitu_cpu_checkpoint()
    if(rkscheme=='rk4') allocate(rhsav(0:im,0:jm,0:km,1:numq))

#ifdef ASTR_AIR5_CHEMISTRY
    if(air5_reacting_case) then
      if(rhs_validation_requested()) &
        call write_q_validation_snapshot('pre_chemistry',nstep,1)
      call air5_chemistry_half_step(0.5_real64*deltat,1)
      if(air5_open_x_case) call apply_air5_postshock_boundary()
      if(air5_hbl_case) call apply_air5_hbl_boundary()
      call updatefvar
      call qswap(timerept=ltimrpt)
      if(rhs_validation_requested()) &
        call write_q_validation_snapshot('post_chemistry',nstep,1)
    endif
#endif
    !
    do rkstep=1,n_rk_steps
      
      if(lfilter) then
#ifdef ASTR_BUILD_TESTING
        if(.not.lcomb.and.rhs_validation_requested()) &
          call write_q_validation_snapshot('pre_filter')
#endif
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb.and.air5_conservative_filter) then
          call air5_filter_conservative()
          call updatefvar
        else
        if(air5_compensated) then
          call air5_compensation_filter_state(.false.)
          call air5_compensation_filter_state(.true.)
          call filterq(timerept=ltimrpt)
          call air5_compensation_filter_state(.true.)
        endif
        if(lcomb) call air5_save_filter_species_base()
#endif
        call filterq(timerept=ltimrpt)
#ifdef ASTR_BUILD_TESTING
        if(.not.lcomb.and.rhs_validation_requested()) &
          call write_q_validation_snapshot('post_filter')
#endif
        ! Derivatives and fluxes must use the filtered state at every physical node.
        if(refresh_filtered_primitives) then
          call updatefvar
          if(lcracon) then
            call qswap(timerept=ltimrpt)
            if(lio) write(*,'(A,2(1X,I0))') 'ASTR_FILTER_CRASHFIX',nstep,rkstep
            call crashfix(ctime(16))
            call qswap(timerept=ltimrpt)
          endif
        endif
#ifdef ASTR_AIR5_CHEMISTRY
        if(lcomb) then
          call air5_compensation_filter_state(.false.)
          call air5_limit_filtered_state()
          call updatefvar
        endif
        endif
#endif
      endif

      if( (loop_counter==feqchkpt .or. loop_counter==0) .and. rkstep==1 ) then
        lreport=.true.
      else
        lreport=.false.
      endif

      qrhs=0.e0_real_kind
      
      if(limmbou) then
        call immbody(timerept=ltimrpt)

        if(flowtype(1:2)/='0d') call qswap(timerept=ltimrpt)
      endif

      if(.not.conservative_case) then
        nscbc_boundary_halo_required = any(bctype == 22) .or. any(bctype == 52)
        if(flowtype(1:2)/='0d' .and. nscbc_boundary_halo_required) then
          ! NSCBC transverse derivatives and optional filters need current halos.
          call qswap(timerept=ltimrpt)
        endif
        if(air5_open_x_case) then
#ifdef ASTR_AIR5_CHEMISTRY
          call apply_air5_postshock_boundary()
#endif
        elseif(air5_hbl_case) then
#ifdef ASTR_AIR5_CHEMISTRY
          call apply_air5_hbl_boundary()
#endif
        elseif(flowtype(1:2)/='0d') then
          call boucon
        endif

        if(flowtype(1:2)/='0d') call qswap(timerept=ltimrpt)
        if(rhs_validation_requested()) call write_rhs_validation_snapshot('boundary')
      endif

      call gradcal()

#ifdef ASTR_BUILD_TESTING
      if(high_order_boundary_enabled) call check_h1_cpu_properties()
#endif

      if(flowtype(1:2)=='0d') jacob=1.e0_real_kind


      time_beg_2=ptime()

      if(rkstep==1) then

#ifdef ASTR_AIR5_CHEMISTRY
        if(air5_compensated) then
          air5_origin=q(0:im,0:jm,0:km,:)
          air5_origin_carry=air5_carry
        endif
#endif

        do m=1,numq
          qsave(0:im,0:jm,0:km,m)=q(0:im,0:jm,0:km,m)*jacob(0:im,0:jm,0:km)

          if(rkscheme=='rk4') rhsav(0:im,0:jm,0:km,m)=0.e0_real_kind
        enddo

        if(cpu_rk_timing) cpu_statistics_start=ptime()
        call rkfirst(skip_checkpoint=air5_reacting_case)
        if(cpu_rk_timing) cpu_statistics_seconds=cpu_statistics_seconds+ptime()-cpu_statistics_start
        if(nstep>0.and.loop_counter>0.and.mod(nstep,feqchkpt)==0) call save_insitu_pair()

      endif

      if(rhs_validation_requested()) then
        call write_q_validation_snapshot('pre_rhs')
#ifdef ASTR_BUILD_TESTING
        block
          use bc, only: write_h1_outlet_filter_validation
          call write_h1_outlet_filter_validation()
        end block
#endif
        call write_primitive_validation_snapshot('pre_rhs_primitives')
        call write_gradient_validation_snapshot(dvel,dtmp,lower_normal=bnorm_j0,upper_normal=bnorm_jm)
      endif

#ifdef ASTR_BUILD_TESTING
      if(h1_stage_budget_candidate.and.diffterm) then
        if(.not.allocated(h1_common_source)) allocate(h1_common_source(0:im,0:jm,0:km,numq))
        call rhscal(timerept=ltimrpt,common_source=h1_common_source)
      else
#endif
      if(conservative_case) then
        call rhscal(timerept=ltimrpt,physical_halo_rhs=.true., &
                    metric_consistent_eps=.true.)
      else
        call rhscal(timerept=ltimrpt)
      endif
#ifdef ASTR_BUILD_TESTING
      endif
#endif

#ifdef ASTR_BUILD_TESTING
      block
        use boundary_high_order, only: h1_stage_budget_candidate
        use solver, only: limit_h1_stage_cpu
        if(h1_stage_budget_candidate) then
          if(rkscheme/='rk3') error stop 'H1 stage budget candidate requires RK3'
          if(diffterm) then
            call limit_h1_stage_cpu(deltat,rkcoe(1,rkstep),rkcoe(2,rkstep),rkcoe(3,rkstep),rkstep,qsave,h1_common_source)
          else
            call limit_h1_stage_cpu(deltat,rkcoe(1,rkstep),rkcoe(2,rkstep),rkcoe(3,rkstep),rkstep,qsave)
          endif
        endif
      end block
#endif
      if(rkscheme=='rk3') then
#ifdef ASTR_AIR5_CHEMISTRY
        if(air5_compensated) then
          do m=1,numq
            do k=0,km
              do j=0,jm
                do i=0,im
                  if(rkstep==1) then
                    call compensated_add(q(i,j,k,m),air5_carry(i,j,k,m), &
                      deltat*qrhs(i,j,k,m)/jacob(i,j,k))
                  else
                    call compensated_rk(q(i,j,k,m),air5_carry(i,j,k,m), &
                      air5_origin(i,j,k,m),air5_origin_carry(i,j,k,m), &
                      rkcoe(1,rkstep),rkcoe(2,rkstep), &
                      rkcoe(3,rkstep)*deltat*qrhs(i,j,k,m)/jacob(i,j,k))
                  endif
                enddo
              enddo
            enddo
          enddo
        else
#endif
        do m=1,numq
          !
          q(0:im,0:jm,0:km,m)=rkcoe(1,rkstep)*qsave(0:im,0:jm,0:km,m)+      &
                              rkcoe(2,rkstep)*q(0:im,0:jm,0:km,m)*          &
                                       jacob(0:im,0:jm,0:km)+            &
                              rkcoe(3,rkstep)*qrhs(0:im,0:jm,0:km,m)*deltat
          !
          q(0:im,0:jm,0:km,m)=q(0:im,0:jm,0:km,m)/jacob(0:im,0:jm,0:km)
          !
        enddo
#ifdef ASTR_AIR5_CHEMISTRY
        endif
#endif
      elseif(rkscheme=='rk4') then
        if(rkstep<=3) then
          do m=1,numq
            q(0:im,0:jm,0:km,m)=qsave(0:im,0:jm,0:km,m)+                 &
                                rkcoe(1,rkstep)*deltat*qrhs(0:im,0:jm,0:km,m)
            !
            q(0:im,0:jm,0:km,m)=q(0:im,0:jm,0:km,m)/jacob(0:im,0:jm,0:km)
            !
            rhsav(0:im,0:jm,0:km,m)=rhsav(0:im,0:jm,0:km,m)+             &
                                    rkcoe(2,rkstep)*qrhs(0:im,0:jm,0:km,m)
          enddo
        else
          do m=1,numq
            q(0:im,0:jm,0:km,m)=qsave(0:im,0:jm,0:km,m)+                 &
                                    rkcoe(1,rkstep)*deltat*(             &
                                   qrhs(0:im,0:jm,0:km,m)+               &
                                   rhsav(0:im,0:jm,0:km,m) )
            !
            q(0:im,0:jm,0:km,m)=q(0:im,0:jm,0:km,m)/jacob(0:im,0:jm,0:km)
            !
          enddo
        endif
      else
        stop ' !! error2 @ time_integration_rk'
      endif
      !
      call spongefilter
      !
#ifdef ASTR_AIR5_CHEMISTRY
      if(air5_open_x_case) call apply_air5_postshock_boundary()
      if(air5_hbl_case) call apply_air5_hbl_boundary()
#endif
      !
      time_beg_2=ptime()
      !
#ifdef ASTR_AIR5_CHEMISTRY
      if(lcomb .and. rhs_validation_requested()) &
        call write_q_validation_snapshot('pre_updatefvar')
#endif
      call apply_high_order_wall_state()
#ifdef ASTR_BUILD_TESTING
      if(high_order_boundary_enabled) call check_h1_cpu_stage_state()
#endif
      call updatefvar

      if(rhs_validation_requested()) call write_q_validation_snapshot('post_update')

      if(conservative_case) then
        call write_q_validation_snapshot('pre_boundary')
        call write_primitive_validation_snapshot('pre_boundary_primitives')
        call apply_conservative_boundary_stage(twall(3))
        call write_q_validation_snapshot('post_boundary')
        call write_primitive_validation_snapshot('post_boundary_primitives')
      endif
      !
      ctime(15)=ctime(15)+ptime()-time_beg_2
      !
      if(lcracon) call crashfix(ctime(16))
      !
#ifdef COMB
      if(rkstep==n_rk_steps) then
        !
        time_beg_2=ptime()
        !
        do i=0,im 
        do j=0,jm
        do k=0,km
              !
          if(odetype=='ime' .or. odetype=='rk3') then
            !
            if(odetype=='ime') &
              call imp_euler_ode(rho(i,j,k),tmp(i,j,k),spc(i,j,k,:),deltat)
            !
            q(i,j,k,6:numq)=max(0.e0_real_kind,spc(i,j,k,:)*rho(i,j,k))
            q(i,j,k,6:numq)=q(i,j,k,1)*q(i,j,k,6:numq)/sum(q(i,j,k,6:numq))
            !
          elseif(odetype=='dnn' .and. mod(nstep,dt_ratio)==0 .and. nstep>0) then
            !
            ! if(locell(jcell)%tmp<1000.d0 .or. locell(jcell)%tmp>2200.d0) then 
            !
            hrr=heatrate(rho(i,j,k),tmp(i,j,k),spc(i,j,k,:))
            if(hrr<1.e8_real_kind) then 
              !
              dnnidx(i,j,k)=0
              !
              do idnn=1,dt_ratio
                !
                call imp_euler_ode(rho(i,j,k),tmp(i,j,k),spc(i,j,k,:),deltat)
                !
              enddo 
              !
            else 
              !
              jdnn=jdnn+1
              inputholder(1,jdnn)=tmp(i,j,k)
              inputholder(2,jdnn)=1.0
              inputholder(3:num_species+1,jdnn)=spc(i,j,k,1:num_species-1)
              !
            endif
            !
          else
            !
            continue
            !
          endif !odetype
          !
        enddo !i
        enddo !j
        enddo !k
        !
        if(odetype=='dnn' .and. nstep>0 .and. mod(nstep,dt_ratio)==0) then
          !
          allocate(input(n_layer(1),jdnn),output(n_layer(1),jdnn))
          !
          input(:,:)=inputholder(:,1:jdnn)
          if(jdnn/=0) output=netOneStep(input,epoch,n_layer,jdnn)
          !
          idnn=0
          do i=0,im
          do j=0,jm
          do k=0,km
            !
            if(dnnidx(i,j,k)/=0) then 
              idnn=idnn+1
              spc(i,j,k,1:num_species-1)=output(3:num_species+1,idnn)
              spc(i,j,k,num_species)=0.e0_real_kind
            endif 
            !
            q(i,j,k,6:numq)=max(0.e0_real_kind,spc(i,j,k,:)*rho(i,j,k))
            q(i,j,k,6:numq)=q(i,j,k,1)*q(i,j,k,6:numq)/sum(q(i,j,k,6:numq))
            !
          enddo 
          enddo
          enddo
          !
        endif 
        !
        ctime(13)=ctime(13)+ptime()-time_beg_2
        !
        time_beg_2=ptime()
        !
        call updatefvar
        !
        ctime(15)=ctime(15)+ptime()-time_beg_2
        !
      endif !odetype
#endif
    !
    enddo !rk

#ifdef ASTR_AIR5_CHEMISTRY
    if(air5_reacting_case) then
      if(rhs_validation_requested()) &
        call write_q_validation_snapshot('post_transport',nstep,1)
      call air5_chemistry_half_step(0.5_real64*deltat,2)
      if(air5_hbl_case) call apply_air5_hbl_boundary()
      call updatefvar
      ! A global checkpoint has one owner for each duplicated physical node.
      ! Canonicalize every completed step, not only steps that write a file.
      if(air5_compensated) call qswap(timerept=ltimrpt)
      if(rhs_validation_requested()) &
        call write_q_validation_snapshot('post_chemistry',nstep,2)
    endif
#endif
    !
#ifdef COMB
    if(odetype=='dnn') then 
      if(allocated(input))deallocate(input,output)
    endif
    !
#endif
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. loop_counter==feqchkpt .and. ltimrpt) call timereporter(routine='rk3',   &
                                                            timecost=subtime)
      endif
    endif
    !
    if(rkscheme=='rk4') deallocate(rhsav)
    !
    if(cpu_rk_timing) then
      cpu_rk_seconds=ptime()-time_beg-cpu_statistics_seconds
      if(lio) write(*,'(A,1X,I0,3(1X,ES24.16E3))') &
        'ASTR_CPU_RK_TIMING',nstep,0.e0_real_kind,cpu_rk_seconds,cpu_rk_seconds
      write(*,'(A,2(1X,I0),3(1X,ES24.16E3))') &
        'ASTR_CPU_RANK_RK_TIMING',mpirank,nstep,0.e0_clock_kind,cpu_rk_seconds,cpu_rk_seconds
    endif
    !
    ctime(3)=ctime(3)+ptime()-time_beg
    !
    return
    !
  end subroutine time_integration_rk
  !+-------------------------------------------------------------------+
  !| The end of the subroutine time_integration_rk.                    |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to conducte operation in the fist step of rk   |
  !| temporal advance.                                                 |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 28-Dec-2021: Created by J. Fang @ Warrington                      |
  !+-------------------------------------------------------------------+
  subroutine rkfirst(skip_checkpoint)
    !
    use commvar,  only : lwslic,lwsequ,feqchkpt,feqwsequ,              &
                         feqslice,iomode
    use statistic,only : statcal,statout
    use readwrite,only : writechkpt,writemon,writeslice,writeflfed,    &
                         nxtchkpt,nxtwsequ
    use userdefine,only: udf_stalist,udf_write
    use parallel,  only: mpistop
    !
    logical,intent(in),optional :: skip_checkpoint
    !
    ! local data
    logical :: suppress_checkpoint
    !
    suppress_checkpoint=.false.
    if(present(skip_checkpoint)) suppress_checkpoint=skip_checkpoint
    suppress_checkpoint=suppress_checkpoint.or.new_output_enabled()
    !
    
    if(.not. rkfirst_pending) then
    
      call statcal(timerept=ltimrpt)

      call statout(time_start)

      call udf_stalist

    endif
    !
    if(nstep==0 .or. loop_counter.ne.0) then
      ! the first step after reading ehecking out doesn't need to do this
      !
      call writemon
      !
      
      if(.not. rkfirst_pending) then
        if(lwslic .and. mod(nstep,feqslice)==0.and..not.new_output_enabled()) then
          call writeslice(ctime(23))
        endif
      endif

    endif
    !
    if(.not. rkfirst_pending) then
      
      ! time to write checkpoint
      if(iomode == 'n') then
        !
        continue
        !
      else
        !
        ! if(nstep==nxtchkpt) then
        if(mod(nstep,feqchkpt)==0 .and. .not.suppress_checkpoint) then
          !
          ! the checkpoint and flowfield will be writen in the same time
          call writechkpt()
          !
          call udf_write
          !
        endif
        !
      endif

    endif
    !
    if(rkfirst_pending) then
      rkfirst_pending = .false.
    endif

    return
    !
  end subroutine rkfirst
  !+-------------------------------------------------------------------+
  !| The end of the subroutine rkfirst.                                |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to check if the computational is crashed.      |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 27-Nov-2018: Created by J. Fang @ Warrington                      |
  !+-------------------------------------------------------------------+
  subroutine crashcheck(completed_step)
#ifdef ASTR_GPU_CPP
    use commvar, only: use_gpu
    use fluid_runtime, only: cpp_check_state
#endif
    !
    use commvar,  only: hm
    use commarray,only: q,rho,tmp,prs,x,nodestat
    use parallel, only: por
    use fludyna,  only: updateq
    use readwrite,only: readcheckpoint
    use statistic,only: nsamples
#ifdef _CUDA
    use commvar, only: use_gpu
    use crashfix_gpu, only: check_crashfix_state_gpu
#endif
    !
    ! local data
    logical,intent(in) :: completed_step
    integer :: i,j,k,l,fh,ii,jj,kk
    logical :: ltocrash
    !
#ifdef ASTR_GPU_CPP
    if(use_gpu) then
      call cpp_check_state(completed_step)
      return
    endif
#endif
    ltocrash=.false.
#ifdef _CUDA
    if(use_gpu.and.lcracon) then
      call check_crashfix_state_gpu()
      return
    endif
#endif
    !
    fh=get_unit()
    !
    ! open(fh,file='badpoint'//mpirankname//'.dat')
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      if(nodestat(i,j,k)<=0.e0_real_kind) then
        !
        ! only check fluid points
        if(q(i,j,k,1)>=0.e0_real_kind) then
          continue
        else
          !
          crinod(i,j,k)=.true.
          !
          write(fhand_err,'(A,I0)')'error node cant wiped at nstep=',nstep
          write(fhand_err,'(2(A,I0),2(2X,I0),A,3(1X,E13.6E2))')'mpirank= ',mpirank, &
                                               ' i,j,k= ',i,j,k,' x,y,z=',x(i,j,k,:)
          write(fhand_err,'(A,I0)')'nodestat: ',nodestat(i,j,k)
          write(fhand_err,'(A,5(1X,E13.6E2))')'q= ',q(i,j,k,1:5)
          !
          do kk=-1,1
          do jj=-1,1
          do ii=-1,1
            if(ii==0 .and. jj==0 .and. kk==0) then
              continue
            else
              write(fhand_err,'(3(1X,I0),5(1X,E13.6E2),1X,I0)')ii,jj,kk,  &
                             q(i+ii,j+jj,k+kk,1:5),nodestat(i+ii,j+jj,k+kk)
            endif
          enddo
          enddo
          enddo
          !
          ltocrash=.true.
          !
          ! write(fh,'(3(1X,E13.6E2))')x(i,j,k,:)
        endif
        !
      endif
      !
    enddo
    enddo
    enddo
    ! close(fh)
    ! print*,' << badpoint',mpirankname,'.dat'
    !
    ltocrash=por(ltocrash)
    !
    if(ltocrash) then
      !
      if(new_output_enabled()) then
        if(lio) print*,' !! Invalid completed state: new output does not support legacy crash rollback !!'
        call mpistop
      endif
      if(lcracon) then
        if(lio) print*,' !! COMPUTATION CRASHED !!'
        if(lio) print*,' !! FETCH AN BAKUP FLOW FIELD !!'
        !
        call databakup('recovery')
        ! call readcheckpoint(folder='bakup')
        !
        loop_counter=0
      else
        if(lio) print*,' !! COMPUTATION CRASHED, JOB STOPS !!'
        call mpistop
      endif
      !
    else

      if(lcracon.and..not.new_output_enabled()) then
        !
        ! if not crash, backup data
        !
        if(nstep==nxtbakup) then
          !
          call databakup('backup')
          !
          nxtbakup=nstep+feqbakup
          !
          feqbakup=feqbakup*2
          !
          feqbakup=min(500,feqbakup) ! the max frequency of back is set to 500
          !
        endif
      endif

    endif
    !
    return
    !
  end subroutine crashcheck
  !+-------------------------------------------------------------------+
  !| The end of the subroutine crashcheck.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to backup or recovery data                     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 06-04-2022: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine databakup(mode)
    !
    use commvar,  only:  filenumb,fnumslic,time,flowtype,force,numq
    use bc,       only : ninflowslice
    use statistic,only : massflux,massflux_target
    use commarray,only : q 
    use fludyna,  only : updatefvar
    !
    ! argument
    character(len=*),intent(in) :: mode
    !
    ! lcoal data
    type :: databack
      integer(int64) :: nstep
      integer :: filenumb,fnumslic,ninflowslice
      real(real_kind) :: time,massflux,massflux_target,force(3)
      real(real_kind),allocatable :: q(:,:,:,:)
      integer :: recover_counter
    end type databack
    !
    type(databack),save :: dat_a,dat_b
    character(len=1),save :: datpnt='o'
    integer :: counter

    if(mode=='backup') then
      
      if(datpnt=='o') datpnt='a'
      
      if(datpnt=='a') then
        
        dat_a%nstep        =nstep       
        dat_a%filenumb     =filenumb    
        dat_a%fnumslic     =fnumslic    
        dat_a%ninflowslice =ninflowslice
        dat_a%time         =time        
        if(flowtype=='channel') then
          dat_a%massflux       =massflux
          dat_a%massflux_target=massflux_target
          dat_a%force          =force
        endif
        
        if(.not. allocated(dat_a%q)) then
          allocate(dat_a%q(0:im,0:jm,0:km,1:numq))
        endif

        dat_a%q(0:im,0:jm,0:km,1:numq)=q(0:im,0:jm,0:km,1:numq)
        
        dat_a%recover_counter=0

        if(lio) write(*,'(A,I0)')'  ** data backed to dat_a at nstep= ',nstep
        
        datpnt='b'
        
      elseif(datpnt=='b') then
        
        dat_b%nstep        =nstep       
        dat_b%filenumb     =filenumb    
        dat_b%fnumslic     =fnumslic    
        dat_b%ninflowslice =ninflowslice
        dat_b%time         =time        
        if(flowtype=='channel') then
          dat_b%massflux       =massflux
          dat_b%massflux_target=massflux_target
          dat_b%force          =force
        endif
        
        if(.not. allocated(dat_b%q)) then
          allocate(dat_b%q(0:im,0:jm,0:km,1:numq))
        endif

        dat_b%q(0:im,0:jm,0:km,1:numq)=q(0:im,0:jm,0:km,1:numq)
        
        dat_b%recover_counter=0
        
        if(lio) write(*,'(2(A,I0))')'  ** data backed to dat_b at nstep= ',nstep,'filenumb= ',filenumb
        
        datpnt='a'
        
      else
        print*,' !! datpnt: ',datpnt
        stop ' !! error 1 of datpnt @ databakup'
      endif

    elseif(mode=='recovery') then

      if(datpnt=='o') then
        print*,' !! not backup data avaliable !!'
        stop
      elseif(datpnt=='a') then

        nstep       =dat_a%nstep
        ! filenumb    =dat_a%filenumb
        fnumslic    =dat_a%fnumslic
        ninflowslice=dat_a%ninflowslice
        time        =dat_a%time        
        if(flowtype=='channel') then
          massflux       =dat_a%massflux       
          massflux_target=dat_a%massflux_target
          force          =dat_a%force          
        endif

        q(0:im,0:jm,0:km,1:numq)=dat_a%q(0:im,0:jm,0:km,1:numq)
        
        dat_a%recover_counter=dat_a%recover_counter+1

        counter=dat_a%recover_counter

        if(lio) write(*,'(2(A,I0),A)')'  ** data recovered to nstep= ',nstep,' from dat_a for ',counter,' times'

        datpnt='b'

      elseif(datpnt=='b') then

        nstep       =dat_b%nstep       
        ! filenumb    =dat_b%filenumb    
        fnumslic    =dat_b%fnumslic    
        ninflowslice=dat_b%ninflowslice
        time        =dat_b%time        
        if(flowtype=='channel') then
          massflux       =dat_b%massflux       
          massflux_target=dat_b%massflux_target
          force          =dat_b%force          
        endif

        q(0:im,0:jm,0:km,1:numq)=dat_b%q(0:im,0:jm,0:km,1:numq)
        
        dat_b%recover_counter=dat_b%recover_counter+1

        counter=dat_b%recover_counter

        if(lio) write(*,'(2(A,I0),A)')'  ** data recovered to nstep= ',nstep,' from dat_b for ',counter,' times'

        datpnt='a'

      else
        print*,' !! datpnt: ',datpnt
        stop ' !! error 2 of datpnt @ databakup'
      endif
      
      call updatefvar
      
      if(counter>1) then 
        call crinod_expansion()
      endif

    else
      stop ' !! mode error @ databakup'
    endif

  end subroutine databakup
  !+-------------------------------------------------------------------+
  !| The end of the subroutine databakup.                              |
  !+-------------------------------------------------------------------+
  
  !+-------------------------------------------------------------------+
  !| This subroutine is to expand critical nodes if computation keeps  |
  !| crashing                                                          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 16-12-2020: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine crinod_expansion

    use parallel, only: psum,dataswap

    integer :: i,j,k,ilo,jlo,klo,ihi,jhi,khi,i1,j1,k1
    logical :: cnode_temp(-2:im+2,-2:jm+2,-2:km+2)
    integer :: counter
    integer,save :: ntimes=0

    cnode_temp=.false.

    counter=0
    do k=-1,km+1
    do j=-1,jm+1
    do i=-1,im+1
      
      if(crinod(i,j,k)) then

        ilo=i-1;  ihi=i+1
        jlo=j-1;  jhi=j+1
        klo=k-1;  khi=k+1
        
        do k1=klo,khi
        do j1=jlo,jhi
        do i1=ilo,ihi
          cnode_temp(i1,j1,k1)=.true.
          
          counter=counter+1
        enddo
        enddo
        enddo

      endif

    enddo
    enddo
    enddo

    crinod(-2:im+2,-2:jm+2,-2:km+2)=cnode_temp(-2:im+2,-2:jm+2,-2:km+2)

    call dataswap(crinod)

    ntimes=ntimes+1

    counter=psum(counter)

    if(lio) write(*,'(2(A,I0),A)')'  ** crinod expanded for  ',counter,' nodes for ',ntimes,' times'

  end subroutine crinod_expansion
  !+-------------------------------------------------------------------+
  !| The end of the subroutine crinod_expansion.                       |
  !+-------------------------------------------------------------------+

  !+-------------------------------------------------------------------+
  !| This subroutine is to wipe the point where the result is not good.|
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 04-10-2020: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine crashfix(subtime,repaired_nodes,max_q_change)
    !
    use commvar,   only : numq,lreport,nondimen,spcinf,lcomb
    use commarray, only : q,rho,tmp,vel,prs,spc,x,nodestat,qrhs,jacob
    use parallel,  only : por,ig0,jg0,kg0,psum,ptime,reconcile_crashfix_history
    use fludyna,   only : q2fvar,thermal
    use mpi, only: MPI_Abort,MPI_COMM_WORLD
    use iso_fortran_env, only: output_unit
    use ieee_arithmetic, only: ieee_is_finite
    !
    ! arguments
    real(clock_kind),intent(inout),optional :: subtime
    integer,intent(out),optional :: repaired_nodes
    real(real_kind),intent(out),optional :: max_q_change(5)
    !
    ! local data
    integer :: i,j,k,l,fh,ii,jj,kk,status,ierr,diagnostic_unit
    real(real_kind) :: qavg(numq)
    integer :: norm,counter
    !
    logical,save :: firstcall = .true.
    logical,save :: diagnostic_stop=.false.,diagnostic_configured=.false.
    character(16) :: diagnostic_mode
    real(real_kind) :: internal
    real(real_kind),save :: eps_rho,eps_prs,eps_tmp
    real(clock_kind),save :: time_beg
    integer,save :: step_normal = 0
    !
    if(present(subtime)) time_beg=ptime()
    !
    if(.not.diagnostic_configured) then
      diagnostic_mode=''
      call get_environment_variable('ASTR_CPU_CRASHFIX_DIAGNOSTIC',diagnostic_mode,status=status)
      if(status/=0.and.status/=1) error stop 'invalid CPU crashfix diagnostic option'
      if(len_trim(diagnostic_mode)>0.and.trim(diagnostic_mode)/='stop') &
        error stop 'ASTR_CPU_CRASHFIX_DIAGNOSTIC accepts only stop'
      diagnostic_stop=trim(diagnostic_mode)=='stop'
      if(diagnostic_stop.and.(numq/=5.or.lcomb)) error stop 'CPU crashfix diagnostic requires five-variable flow'
      diagnostic_configured=.true.
    endif
    if(firstcall) then
      eps_rho=1.e-5_real_kind
      eps_tmp=1.e-5_real_kind
      !
      if(nondimen) then 
        eps_prs=thermal(density=eps_rho,temperature=eps_tmp)
      else 
        eps_prs=thermal(density=eps_rho,temperature=eps_tmp,species=spcinf)
      endif 
    endif
    !
    counter=0
    if(present(max_q_change)) max_q_change=0.e0_real_kind
    !
    repair_scan: do k=0,km
    do j=0,jm
    do i=0,im
      !
      if(nodestat(i,j,k)<=0.e0_real_kind) then
        ! only check fluid points
        !
        if(rho(i,j,k)>=eps_rho .and. prs(i,j,k)>=eps_prs .and.         &
           tmp(i,j,k)>=eps_tmp) then
          continue
        else
          if(diagnostic_stop) then
            open(newunit=diagnostic_unit,file='cpu_first_repair'//mpirankname//'.log',status='replace',action='write')
            write(diagnostic_unit,'(a,4(1x,i0))') 'ASTR_CPU_FIRST_REPAIR step/stage/rank/finite:', &
              nstep,rkstep,mpirank,merge(1,0,all(ieee_is_finite(q(i,j,k,:))))
            write(diagnostic_unit,'(a,3(1x,i0))') 'global_ijk:',i+ig0,j+jg0,k+kg0
            write(diagnostic_unit,'(a,3(1x,i0))') 'local_ijk:',i,j,k
            write(diagnostic_unit,'(a,3(1x,es24.16))') 'xyz:',x(i,j,k,:)
            write(diagnostic_unit,'(a,3(1x,es24.16))') 'rho/pressure/temperature:',rho(i,j,k),prs(i,j,k),tmp(i,j,k)
            write(diagnostic_unit,'(a,5(1x,es24.16))') 'q_before_repair:',q(i,j,k,1:5)
            write(diagnostic_unit,'(a,5(1x,es24.16))') 'full_rhs:',qrhs(i,j,k,1:5)
            write(diagnostic_unit,'(a,es24.16)') 'jacobian:',jacob(i,j,k)
            if(all(ieee_is_finite(q(i,j,k,1:5))).and.q(i,j,k,1)>0.e0_real_kind) then
              internal=q(i,j,k,5)-sum(0.5e0_real_kind*q(i,j,k,2:4)*(q(i,j,k,2:4)/q(i,j,k,1)))
              write(diagnostic_unit,'(a,es24.16)') 'internal_energy_density:',internal
            endif
            close(diagnostic_unit)
            counter=1
            exit repair_scan
          endif
          !
          crinod(i,j,k)=.true.
          !
          ! print*,' !! non-positive density/energy identified !!'
          ! write(*,'(2(A,I0),2(2X,I0),A,3(1X,E13.6E2))')'   ** mpirank= ',&
          !                    mpirank,' i,j,k= ',i,j,k,' x,y,z=',x(i,j,k,:)
          ! write(*,'(A,I0)')'   ** nodestat: ',nodestat(i,j,k)
          ! write(*,'(A,5(1X,E13.6E2))')'   ** q= ',q(i,j,k,1:5)
          ! !
          qavg=0.e0_real_kind
          norm=0
          do kk=-1,1
          do jj=-1,1
          do ii=-1,1
            !
            if(ii==0 .and. jj==0 .and. kk==0) then
              continue
            elseif( ig0+i+ii<0 .or. ig0+i+ii>ia .or.  &
                    jg0+j+jj<0 .or. jg0+j+jj>ja ) then
              continue
            else
              if(rho(i+ii,j+jj,k+kk)>=0.e0_real_kind .and. prs(i+ii,j+jj,k+kk)>=0.e0_real_kind &
                  .and. tmp(i+ii,j+jj,k+kk)>=0.e0_real_kind) then
                qavg(:)=qavg(:)+q(i+ii,j+jj,k+kk,:)
                norm=norm+1
              endif
            endif
            !
          enddo
          enddo
          enddo
          !
          if(norm>=1) then
            !
            write(fhand_err,'(A,I0)')' error nodes identified and wiped at nstep=',nstep
            write(fhand_err,'(2(A,I0),2(2X,I0),A,3(1X,E13.6E2))')'mpirank= ', mpirank,    &
                                                    ' i,j,k= ',i,j,k,' x,y,z=',x(i,j,k,:)
            write(fhand_err,'(3(A,E13.6E2))')'rho=',rho(i,j,k),' prs=',prs(i,j,k),        &
                                                               ' tmp=',tmp(i,j,k)
            write(fhand_err,'(2(A,5(1X,E13.6E2)))')'q= ',q(i,j,k,1:5),' -> ',qavg/real(norm,real_kind)
            !
            if(present(max_q_change)) max_q_change=max(max_q_change, &
              abs(qavg(1:5)/real(norm,real_kind)-q(i,j,k,1:5)))
            q(i,j,k,:)=qavg/real(norm,real_kind)
            !
            call q2fvar(q=q(i,j,k,:),                       &
                                       density=rho(i,j,k),  &
                                      velocity=vel(i,j,k,:),&
                                      pressure=prs(i,j,k),  &
                                   temperature=tmp(i,j,k),  &
                                       species=spc(i,j,k,:) )
            !
            counter=counter+1
            !
          endif
          !
        endif
        !
      endif
      !
    enddo
    enddo
    enddo repair_scan
    !
    counter=psum(counter)
    if(diagnostic_stop.and.counter>0) then
      if(lio) write(*,'(a,3(1x,i0))') 'ASTR_CPU_FIRST_REPAIR_STOP step/stage/reporting_ranks:',nstep,rkstep,counter
      flush(output_unit)
      call MPI_Abort(MPI_COMM_WORLD,93,ierr)
    endif
    if(present(repaired_nodes)) repaired_nodes=counter
    !
    if(counter==0) then
      step_normal=step_normal+1
    else
      step_normal=0
    endif
    !
    if(lio .and. counter>1) then
      write(*,'(A,I0,A)')'  !! ',counter,' error nodes were wiped.'
    endif
    !
    if(lreport) then
      !
      if(lio) then
        if(step_normal>0) then
          write(*,'(A,I0,A)')'  ** the comput. been normal for: ',     &
                                                    step_normal,' steps'
        endif
      endif
      !
      counter=0
      do k=0,km
      do j=0,jm
      do i=0,im
        !
        if(crinod(i,j,k)) then
          counter=counter+1
        endif
        !
      enddo
      enddo
      enddo
      !
      counter=psum(counter)
      !
      if(lio) then
        write(*,'(A,I0,A)')'  ** ',counter,' critical nodes'
      endif
      !
    endif
    !
    if(.not.lcomb.and.numq==5) call reconcile_crashfix_history(crinod)
    if(present(subtime)) subtime=subtime+ptime()-time_beg
    !
    return
    !
  end subroutine crashfix
  !+-------------------------------------------------------------------+
  !| The end of the subroutine crashfix.                               |
  !+-------------------------------------------------------------------+
  !
end module mainloop
!+---------------------------------------------------------------------+
!| The end of the module readwrite.                                    |
!+---------------------------------------------------------------------+
