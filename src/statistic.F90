!+---------------------------------------------------------------------+
!| This module contains subroutines of calculating statistics.         |
!+---------------------------------------------------------------------+
!| CHANGE RECORD                                                       |
!| -------------                                                       |
!| 12-02-2021  | Created by J. Fang                                    |
!+---------------------------------------------------------------------+
module statistic
  use iso_fortran_env, only: int64
  use case_model_options, only: get_case_option
  use astr_precision, only: real_kind,clock_kind,real_to_word,word_to_real
  use mean_statistics_math, only: mean_point_moments,mean_endpoint_count,mean_moment_count
  use grid_count_math, only: grid_count64
  !
  use constdef
  use commvar,  only : im,jm,km,ia,ja,ka,ndims,xmin,xmax,ymin,ymax,    &
                       zmin,zmax,nstep,deltat,force,numq,num_species,  &
                       lreport,ltimrpt
  use parallel, only : mpirank,lio,psum,pmax,pmin,bcast,mpistop,       &
                       irk,jrk,irkm,jrkm,ptime
  use stlaio,  only: get_unit
  use utility, only: timereporter
  !
  implicit none
  private :: real_kind,clock_kind,real_to_word,word_to_real,int64
  private :: mean_point_moments,mean_endpoint_count,mean_moment_count
  private :: grid_count64
  !
  type :: tsta
    real(real_kind) :: urms,machrms,macht,kolmoglength,kolmogvelocity,        &
               kolmogtime,taylorlength,retaylor
    real(real_kind) :: rhoe
  end type tsta
  !
  integer(int64) :: nsamples,nstep_sbeg
  integer(int64),private,save :: mean_last_sample_step=-1
  real(real_kind),private,save :: mean_last_sample_time=0.e0_real_kind
  real(real_kind),save :: mean_time_weight=0.e0_real_kind
  real(real_kind),allocatable,private :: mean_endpoint(:,:,:,:)
  logical :: lmeanallocated=.false.
  logical :: liosta=.false.
  real(real_kind) :: time_sbeg
  real(real_kind) :: enstophy,kenergy,fbcx,massflux,wrms,      &
             wallheatflux,dissipation,nominal_thickness,xflame,vflame, &
             poutrt
  real(real_kind) :: massflux_target=0.e0_real_kind
  real(real_kind),private,save :: frozen_force=0.e0_real_kind
  logical,private,save :: frozen_initialised=.false.
  real(real_kind) :: maxT,overall_qdot,v_H2O,v_HO2
  real(real_kind) :: vel_incom,prs_incom,rho_incom
  real(real_kind) :: umax,rhomax,tmpmax,qdotmax
  real(real_kind),allocatable :: max_q(:),min_q(:)
  !
  real(real_kind),allocatable,dimension(:) :: ro_xzm,u1_xzm,u2_xzm,t_xzm,p_xzm,&
                                      eng_xzm,tke_xzm,ee_xzm
  real(real_kind),allocatable,dimension(:,:) :: ro_zm,u1_zm,u2_zm,t_zm,p_zm
  real(real_kind),allocatable,dimension(:,:,:) :: rom,u1m,u2m,u3m,pm,tm,       &
                                          u11,u22,u33,u12,u13,u23,pp,  &
                                          tt,tu1,tu2,tu3,              &
                                          u111,u222,u333,u112,u113,    &
                                          u122,u133,u223,u233,u123,    &
                                          u1rem,u2rem,u3rem,pu1,pu2,   &
                                          pu3,sgmam11,sgmam22,sgmam33, &
                                          sgmam12,sgmam13,sgmam23,     &
                                          disspa,predil,               &
                                          visdif1,visdif2,visdif3
  !
  type(tsta) :: hitsta
  !
  contains
  subroutine initialize_channel_driver()
    character(32) :: fixed
    integer :: status

    force=0.e0_real_kind
    call get_case_option('channel_force_fixed',fixed,status=status)
    if(status==0.and.len_trim(fixed)>0) read(fixed,*) force(1)
  end subroutine initialize_channel_driver

  subroutine channel_wall_moments_cpu(side,values)
    use commvar, only: const2,const5,const6,reynolds,prandtl
    use commarray, only: q,x
    use fludyna, only: miucal
    integer,intent(in) :: side
    real(real_kind),intent(out) :: values(11)
    integer :: i,j,k,m,wall,inward
    real(real_kind) :: r(0:2),v(3,0:2),t(0:2),c1,c2,y0,d1,d2,d5,mu,v1,heat_scale
    wall=merge(0,jm,side==0); inward=merge(1,-1,side==0)
    heat_scale=1.e0_real_kind/(prandtl*const5)
    values=0.e0_real_kind
    do k=0,km-1
    do i=0,im-1
      do m=0,2
        j=wall+inward*m
        r(m)=q(i,j,k,1)
        v(:,m)=q(i,j,k,2:4)/r(m)
        t(m)=(const2/const6)*(q(i,j,k,5)/r(m)-.5e0_real_kind*sum(v(:,m)**2))
      enddo
      y0=x(i,wall,k,2)
      d1=inward*(x(i,wall+inward,k,2)-y0)
      d2=inward*(x(i,wall+2*inward,k,2)-y0)
      d5=inward*(x(i,wall+5*inward,k,2)-y0)
      c1=d2/(d1*(d2-d1)); c2=-d1/(d2*(d2-d1))
      mu=miucal(t(0))/reynolds
      v1=v(2,1)
      values=values+[mu*(c1*(v(1,1)-v(1,0))+c2*(v(1,2)-v(1,0))), &
        heat_scale*mu*(c1*(t(1)-t(0))+c2*(t(2)-t(0))),r(0),mu,v1,v1*v1,r(1),r(1)*v1,r(1)*v1*v1,d1,d5]
    enddo
    enddo
  end subroutine channel_wall_moments_cpu

  real(real_kind) function mean_last_sample_identity() result(t)
    t=mean_last_sample_time
  end function
  subroutine reset_mean_statistics_window()
    nsamples=0;nstep_sbeg=0;mean_last_sample_step=-1
    time_sbeg=0.e0_real_kind;mean_last_sample_time=0.e0_real_kind
    mean_time_weight=0.e0_real_kind;liosta=.false.
  end subroutine
  subroutine complete_mean_statistics_file(path,writing,identity,budget,allow_repartition,repartition_axes)
    use iso_fortran_env, only: int64
    use ieee_arithmetic, only: ieee_is_finite
    use mpi, only: MPI_COMM_WORLD
    use parallel, only: ig0,jg0,kg0
    use checkpoint_state_io, only: checkpoint_state_identity,checkpoint_state_transfer, &
      allocate_checkpoint_buffer,checkpoint_state_require
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    logical,optional,intent(in) :: allow_repartition,repartition_axes(3)
    type(checkpoint_state_identity),intent(inout) :: identity
    integer(int64),intent(in) :: budget
    real(real_kind),allocatable :: values(:,:,:,:)
    integer(int64) :: remaining,metadata(9)
    type(checkpoint_state_identity) :: expected
    call allocate_checkpoint_buffer([im,jm,km],0,mean_moment_count+mean_endpoint_count,budget,values,remaining,MPI_COMM_WORLD)
    expected=identity
    ! Time-integral payloads cannot be resumed as old equal-sample sums.
    metadata=[3_int64,int(nsamples,int64),0_int64,0_int64,0_int64,0_int64,0_int64,0_int64,0_int64]
    if(writing) then
      values=0.e0_real_kind
      call checkpoint_state_require(nsamples>=0,MPI_COMM_WORLD,'negative mean statistics count')
      if(nsamples>0) then
        call checkpoint_state_require(lmeanallocated.and.liosta.and.mean_last_sample_step<=identity%step, &
          MPI_COMM_WORLD,'mean sampling identity')
        call checkpoint_state_require(nstep_sbeg>=0.and.nstep_sbeg<=mean_last_sample_step.and. &
          nsamples<=mean_last_sample_step-nstep_sbeg+1.and.ieee_is_finite(time_sbeg).and. &
          ieee_is_finite(mean_last_sample_time).and.time_sbeg>=0.e0_real_kind.and. &
          mean_last_sample_time>=time_sbeg.and.mean_last_sample_time<=identity%time, &
          MPI_COMM_WORLD,'mean sampling clock')
        metadata(3:8)=[int(nstep_sbeg,int64),int(mean_last_sample_step,int64), &
          real_to_word(time_sbeg),1_int64,1_int64,real_to_word(mean_last_sample_time)]
        metadata(9)=real_to_word(mean_time_weight)
        values(:,:,:,1)=rom
        values(:,:,:,2)=u1m
        values(:,:,:,3)=u2m
        values(:,:,:,4)=u3m
        values(:,:,:,5)=pm
        values(:,:,:,6)=tm
        values(:,:,:,7)=u11
        values(:,:,:,8)=u22
        values(:,:,:,9)=u33
        values(:,:,:,10)=u12
        values(:,:,:,11)=u13
        values(:,:,:,12)=u23
        values(:,:,:,13)=pp
        values(:,:,:,14)=tt
        values(:,:,:,15)=tu1
        values(:,:,:,16)=tu2
        values(:,:,:,17)=tu3
        values(:,:,:,18)=u111
        values(:,:,:,19)=u222
        values(:,:,:,20)=u333
        values(:,:,:,21)=u112
        values(:,:,:,22)=u113
        values(:,:,:,23)=u122
        values(:,:,:,24)=u133
        values(:,:,:,25)=u223
        values(:,:,:,26)=u233
        values(:,:,:,27)=u123
        values(:,:,:,28)=u1rem
        values(:,:,:,29)=u2rem
        values(:,:,:,30)=u3rem
        values(:,:,:,31)=pu1
        values(:,:,:,32)=pu2
        values(:,:,:,33)=pu3
        values(:,:,:,34)=sgmam11
        values(:,:,:,35)=sgmam22
        values(:,:,:,36)=sgmam33
        values(:,:,:,37)=sgmam12
        values(:,:,:,38)=sgmam13
        values(:,:,:,39)=sgmam23
        values(:,:,:,40)=disspa
        values(:,:,:,41)=predil
        values(:,:,:,42)=visdif1
        values(:,:,:,43)=visdif2
        values(:,:,:,44)=visdif3
        values(:,:,:,45:58)=mean_endpoint
      endif
      call checkpoint_state_require(all(ieee_is_finite(values)),MPI_COMM_WORLD,'nonfinite mean statistics payload')
    endif
    ! Role 6 stores raw accumulated moments, including duplicated physical endpoints.
    call checkpoint_state_transfer(path,writing,.true.,[ia,ja,ka]+1,[ig0,jg0,kg0], &
      [im,jm,km],0,values,identity,remaining,MPI_COMM_WORLD,role=6,metadata=metadata, &
      allow_repartition=allow_repartition,repartition_axes=repartition_axes)
    if(.not.writing) then
      call checkpoint_state_require(identity%step==expected%step.and.identity%time==expected%time.and. &
        identity%dt_used==expected%dt_used.and.identity%dt_next==expected%dt_next, &
        MPI_COMM_WORLD,'mean checkpoint clock mismatch')
      call checkpoint_state_require(metadata(1)==3.and.metadata(2)>=0.and.metadata(2)<=huge(nsamples).and. &
        metadata(3)>=0.and.metadata(3)<=identity%step.and.metadata(4)>=0.and. &
        metadata(4)<=identity%step.and.ieee_is_finite(word_to_real(metadata(5))).and. &
        ieee_is_finite(word_to_real(metadata(8))).and.word_to_real(metadata(5))>=0.e0_real_kind.and. &
        word_to_real(metadata(8))>=word_to_real(metadata(5)).and.word_to_real(metadata(8))<=identity%time.and. &
        metadata(6)==merge(1_int64,0_int64,metadata(2)>0).and.metadata(7)==metadata(6).and. &
        ieee_is_finite(word_to_real(metadata(9))).and.word_to_real(metadata(9))>=0.e0_real_kind, &
        MPI_COMM_WORLD,'mean checkpoint metadata')
      call checkpoint_state_require(all(ieee_is_finite(values)),MPI_COMM_WORLD,'nonfinite mean statistics payload')
      if(metadata(2)>0) then
        call checkpoint_state_require(metadata(3)>=0.and.metadata(3)<=metadata(4).and. &
          metadata(2)<=metadata(4)-metadata(3)+1,MPI_COMM_WORLD,'mean checkpoint sample sequence')
        if(.not.lmeanallocated) call allomeanflow
        rom=values(:,:,:,1)
        u1m=values(:,:,:,2)
        u2m=values(:,:,:,3)
        u3m=values(:,:,:,4)
        pm=values(:,:,:,5)
        tm=values(:,:,:,6)
        u11=values(:,:,:,7)
        u22=values(:,:,:,8)
        u33=values(:,:,:,9)
        u12=values(:,:,:,10)
        u13=values(:,:,:,11)
        u23=values(:,:,:,12)
        pp=values(:,:,:,13)
        tt=values(:,:,:,14)
        tu1=values(:,:,:,15)
        tu2=values(:,:,:,16)
        tu3=values(:,:,:,17)
        u111=values(:,:,:,18)
        u222=values(:,:,:,19)
        u333=values(:,:,:,20)
        u112=values(:,:,:,21)
        u113=values(:,:,:,22)
        u122=values(:,:,:,23)
        u133=values(:,:,:,24)
        u223=values(:,:,:,25)
        u233=values(:,:,:,26)
        u123=values(:,:,:,27)
        u1rem=values(:,:,:,28)
        u2rem=values(:,:,:,29)
        u3rem=values(:,:,:,30)
        pu1=values(:,:,:,31)
        pu2=values(:,:,:,32)
        pu3=values(:,:,:,33)
        sgmam11=values(:,:,:,34)
        sgmam22=values(:,:,:,35)
        sgmam33=values(:,:,:,36)
        sgmam12=values(:,:,:,37)
        sgmam13=values(:,:,:,38)
        sgmam23=values(:,:,:,39)
        disspa=values(:,:,:,40)
        predil=values(:,:,:,41)
        visdif1=values(:,:,:,42)
        visdif2=values(:,:,:,43)
        visdif3=values(:,:,:,44)
        mean_endpoint=values(:,:,:,45:58)
      else
        call checkpoint_state_require(all(metadata(3:9)==0).and.all(values==0.e0_real_kind), &
          MPI_COMM_WORLD,'nonempty zero-sample mean checkpoint')
      endif
      nsamples=metadata(2)
      nstep_sbeg=metadata(3)
      mean_last_sample_step=metadata(4)
      time_sbeg=word_to_real(metadata(5))
      mean_last_sample_time=word_to_real(metadata(8))
      mean_time_weight=word_to_real(metadata(9))
      if(nsamples==0) mean_last_sample_step=-1
      liosta=metadata(7)==1
    endif
  end subroutine complete_mean_statistics_file

  subroutine channel_driver_state(values,writing,ok)
    use ieee_arithmetic, only: ieee_is_finite
    real(real_kind),intent(inout) :: values(6)
    logical,intent(in) :: writing
    logical,intent(out) :: ok
    if(writing) values=[force,massflux_target,frozen_force,merge(1.e0_real_kind,0.e0_real_kind,frozen_initialised)]
    ok=all(ieee_is_finite(values)).and.(values(6)==0.e0_real_kind.or.values(6)==1.e0_real_kind)
    if(.not.ok.or.writing) return
    force=values(1:3)
    massflux_target=values(4)
    frozen_force=values(5)
    frozen_initialised=values(6)==1.e0_real_kind
  end subroutine
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to allocate mean flow arraies.            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 19-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine allomeanflow
    !
    ! local data
    integer :: lallo
    !
    allocate(rom(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating rom'
    allocate(u1m(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u1m'
    allocate(u2m(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u2m'
    allocate(u3m(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u3m'
    allocate(pm(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating pm'
    allocate(tm(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating tm'
    !
    allocate(u11(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u11'
    allocate(u22(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u22'
    allocate(u33(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u33'
    allocate(u12(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u12'
    allocate(u13(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u13'
    allocate(u23(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating u23'
    allocate( pp(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating pp'
    allocate( tt(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating tt'
    allocate( tu1(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating tu1'
    allocate( tu2(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating tu2'
    allocate( tu3(0:im,0:jm,0:km),stat=lallo)
    if(lallo.ne.0) stop ' !! error at allocating tu3'
    !
    allocate( u111(0:im,0:jm,0:km),stat=lallo)
    allocate( u222(0:im,0:jm,0:km),stat=lallo)
    allocate( u333(0:im,0:jm,0:km),stat=lallo)
    allocate( u112(0:im,0:jm,0:km),stat=lallo)
    allocate( u113(0:im,0:jm,0:km),stat=lallo)
    allocate( u122(0:im,0:jm,0:km),stat=lallo)
    allocate( u133(0:im,0:jm,0:km),stat=lallo)
    allocate( u223(0:im,0:jm,0:km),stat=lallo)
    allocate( u233(0:im,0:jm,0:km),stat=lallo)
    allocate( u123(0:im,0:jm,0:km),stat=lallo)
    !
    allocate( disspa(0:im,0:jm,0:km),stat=lallo)
    allocate( predil(0:im,0:jm,0:km),stat=lallo)
    allocate( pu1(0:im,0:jm,0:km),stat=lallo)
    allocate( pu2(0:im,0:jm,0:km),stat=lallo)
    allocate( pu3(0:im,0:jm,0:km),stat=lallo)
    allocate( u1rem(0:im,0:jm,0:km),stat=lallo)
    allocate( u2rem(0:im,0:jm,0:km),stat=lallo)
    allocate( u3rem(0:im,0:jm,0:km),stat=lallo)
    allocate( visdif1(0:im,0:jm,0:km),stat=lallo)
    allocate( visdif2(0:im,0:jm,0:km),stat=lallo)
    allocate( visdif3(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam11(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam22(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam33(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam12(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam13(0:im,0:jm,0:km),stat=lallo)
    allocate( sgmam23(0:im,0:jm,0:km),stat=lallo)
    allocate(mean_endpoint(0:im,0:jm,0:km,mean_endpoint_count))
    !
    lmeanallocated=.true.
    !
  end subroutine allomeanflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine allomeanflow.                           |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to calculate mean flow variables.         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 19-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine meanflowcal(timerept)
    !
    use commvar,   only : reynolds,nstep,time,nondimen
    use commarray, only : rho,vel,prs,tmp,dvel
    use fludyna,   only : miucal
    use ieee_arithmetic, only: ieee_is_finite
    use mpi, only: MPI_Abort,MPI_COMM_WORLD
#ifdef ASTR_AIR5_CHEMISTRY
    use commvar, only: lcomb,num_modequ
    use commarray, only: tve,spc
    use chemistry_air5_data, only: air5_num_species
    use chemistry_transport, only: air5_transport_properties
#endif
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    real(real_kind) :: rho_t,prs_t,tmp_t,u,v,w
    integer :: i,j,k
    integer :: abort_ierr
    real(real_kind) :: endpoint(mean_endpoint_count),previous(mean_endpoint_count), &
      current_values(mean_moment_count),old_values(mean_moment_count),increment(mean_moment_count),interval
    real(real_kind) :: d11,d12,d13,d21,d22,d23,d31,d32,d33,s11,s12,s13,s22,    &
               s23,s33,skk,miu,div
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.0_clock_kind
#ifdef ASTR_AIR5_CHEMISTRY
    integer :: transport_status
    real(real_kind) :: conductivity_tr,conductivity_v,species_viscosity(air5_num_species), &
      binary_diffusion(air5_num_species,air5_num_species),mixture_diffusion(air5_num_species)
#endif
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    
    if(nstep<=mean_last_sample_step) return
    if(.not.ieee_is_finite(time)) call MPI_Abort(MPI_COMM_WORLD,90,abort_ierr)
    interval=0.e0_real_kind
    if(nsamples>0) then
      interval=time-mean_last_sample_time
      if(interval<=0.e0_real_kind.or..not.ieee_is_finite(interval)) then
        write(*,'(A)') 'Mean statistics require strictly increasing finite sample times'
        call MPI_Abort(MPI_COMM_WORLD,90,abort_ierr)
      endif
    endif
#ifdef ASTR_AIR5_CHEMISTRY
    if(lcomb) then
      if(nondimen.or.num_species/=air5_num_species.or.num_modequ/=1.or. &
         .not.allocated(spc).or..not.allocated(tve)) then
        write(*,'(A)') 'AIR5 meanflow requires dimensional five-species two-temperature state'
        call MPI_Abort(MPI_COMM_WORLD,1,abort_ierr)
        error stop 'AIR5 meanflow state mismatch'
      endif
    endif
#endif

    if(nsamples==0) then
      !
      if(.not. lmeanallocated) call allomeanflow
      !
      rom=0.e0_real_kind
      u1m=0.e0_real_kind
      u2m=0.e0_real_kind
      u3m=0.e0_real_kind
      pm =0.e0_real_kind
      tm =0.e0_real_kind
      !
      u11=0.e0_real_kind
      u22=0.e0_real_kind
      u33=0.e0_real_kind
      u12=0.e0_real_kind
      u13=0.e0_real_kind
      u23=0.e0_real_kind
      !
      pp =0.e0_real_kind
      tt =0.e0_real_kind
      tu1=0.e0_real_kind
      tu2=0.e0_real_kind
      tu3=0.e0_real_kind
      !
      u111=0.e0_real_kind
      u222=0.e0_real_kind 
      u333=0.e0_real_kind
      u112=0.e0_real_kind
      u113=0.e0_real_kind
      u122=0.e0_real_kind
      u133=0.e0_real_kind
      u223=0.e0_real_kind
      u233=0.e0_real_kind
      u123=0.e0_real_kind
      !
      u1rem=0.e0_real_kind
      u2rem=0.e0_real_kind
      u3rem=0.e0_real_kind
      !
      pu1=0.e0_real_kind
      pu2=0.e0_real_kind
      pu3=0.e0_real_kind
      !
      sgmam11=0.e0_real_kind
      sgmam12=0.e0_real_kind
      sgmam13=0.e0_real_kind
      sgmam22=0.e0_real_kind
      sgmam23=0.e0_real_kind
      sgmam33=0.e0_real_kind
      !
      disspa=0.e0_real_kind
      predil=0.e0_real_kind
      !
      visdif1=0.e0_real_kind
      visdif2=0.e0_real_kind
      visdif3=0.e0_real_kind
      !
      if(lio) print*,' ** meanflow initilised, nsamples=',nsamples,'nstep=',nstep
      !
      nstep_sbeg=nstep
      time_sbeg=time
      mean_time_weight=0.e0_real_kind
    endif
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      rho_t=rho(i,j,k)
      prs_t=prs(i,j,k)
      tmp_t=tmp(i,j,k)
      u=vel(i,j,k,1)
      v=vel(i,j,k,2)
      w=vel(i,j,k,3)
      !
      d11=dvel(i,j,k,1,1); d12=dvel(i,j,k,1,2); d13=dvel(i,j,k,1,3)
      d21=dvel(i,j,k,2,1); d22=dvel(i,j,k,2,2); d23=dvel(i,j,k,2,3)
      d31=dvel(i,j,k,3,1); d32=dvel(i,j,k,3,2); d33=dvel(i,j,k,3,3)
      !
#ifdef ASTR_AIR5_CHEMISTRY
      if(lcomb) then
        call air5_transport_properties(tmp_t,tve(i,j,k),prs_t,spc(i,j,k,:), &
          miu,conductivity_tr,conductivity_v,species_viscosity,binary_diffusion, &
          mixture_diffusion,transport_status)
        if(transport_status/=0) then
          write(*,'(A,I0,A,I0,A,3(I0,1X))') 'AIR5 meanflow transport failed, rank=', &
            mpirank,', status=',transport_status,', i/j/k=',i,j,k
          call MPI_Abort(MPI_COMM_WORLD,transport_status,abort_ierr)
          error stop 'AIR5 meanflow transport failed'
        endif
      else
#endif
      if(nondimen) then
        miu=miucal(tmp(i,j,k))/reynolds
      else
        miu=miucal(tmp(i,j,k))
      endif
#ifdef ASTR_AIR5_CHEMISTRY
      endif
#endif
      !
      skk=num1d3*(d11+d22+d33)
      !
      s11=2.e0_real_kind*miu*(d11-skk)
      s22=2.e0_real_kind*miu*(d22-skk)
      s33=2.e0_real_kind*miu*(d33-skk)
      !
      s12=miu*(d12+d21)
      s13=miu*(d13+d31)
      s23=miu*(d23+d32)
      !
      endpoint=[rho_t,u,v,w,prs_t,tmp_t,s11,s22,s33,s12,s13,s23, &
        s11*d11+s12*d12+s13*d13+s12*d21+s22*d22+s23*d23+s13*d31+s23*d32+s33*d33, &
        prs_t*(d11+d22+d33)]
      increment=0.e0_real_kind
      if(nsamples>0) then
        previous=mean_endpoint(i,j,k,:)
        call mean_point_moments(previous,old_values)
        call mean_point_moments(endpoint,current_values)
        increment=(0.5e0_real_kind*interval)*(old_values+current_values)
      endif
      mean_endpoint(i,j,k,:)=endpoint
      rom(i,j,k)=rom(i,j,k)+increment(1)
      u1m(i,j,k)=u1m(i,j,k)+increment(2)
      u2m(i,j,k)=u2m(i,j,k)+increment(3)
      u3m(i,j,k)=u3m(i,j,k)+increment(4)
      pm(i,j,k)=pm(i,j,k)+increment(5)
      tm(i,j,k)=tm(i,j,k)+increment(6)
      u11(i,j,k)=u11(i,j,k)+increment(7)
      u22(i,j,k)=u22(i,j,k)+increment(8)
      u33(i,j,k)=u33(i,j,k)+increment(9)
      u12(i,j,k)=u12(i,j,k)+increment(10)
      u13(i,j,k)=u13(i,j,k)+increment(11)
      u23(i,j,k)=u23(i,j,k)+increment(12)
      pp(i,j,k)=pp(i,j,k)+increment(13)
      tt(i,j,k)=tt(i,j,k)+increment(14)
      tu1(i,j,k)=tu1(i,j,k)+increment(15)
      tu2(i,j,k)=tu2(i,j,k)+increment(16)
      tu3(i,j,k)=tu3(i,j,k)+increment(17)
      u111(i,j,k)=u111(i,j,k)+increment(18)
      u222(i,j,k)=u222(i,j,k)+increment(19)
      u333(i,j,k)=u333(i,j,k)+increment(20)
      u112(i,j,k)=u112(i,j,k)+increment(21)
      u113(i,j,k)=u113(i,j,k)+increment(22)
      u122(i,j,k)=u122(i,j,k)+increment(23)
      u133(i,j,k)=u133(i,j,k)+increment(24)
      u223(i,j,k)=u223(i,j,k)+increment(25)
      u233(i,j,k)=u233(i,j,k)+increment(26)
      u123(i,j,k)=u123(i,j,k)+increment(27)
      u1rem(i,j,k)=u1rem(i,j,k)+increment(28)
      u2rem(i,j,k)=u2rem(i,j,k)+increment(29)
      u3rem(i,j,k)=u3rem(i,j,k)+increment(30)
      pu1(i,j,k)=pu1(i,j,k)+increment(31)
      pu2(i,j,k)=pu2(i,j,k)+increment(32)
      pu3(i,j,k)=pu3(i,j,k)+increment(33)
      sgmam11(i,j,k)=sgmam11(i,j,k)+increment(34)
      sgmam22(i,j,k)=sgmam22(i,j,k)+increment(35)
      sgmam33(i,j,k)=sgmam33(i,j,k)+increment(36)
      sgmam12(i,j,k)=sgmam12(i,j,k)+increment(37)
      sgmam13(i,j,k)=sgmam13(i,j,k)+increment(38)
      sgmam23(i,j,k)=sgmam23(i,j,k)+increment(39)
      disspa(i,j,k)=disspa(i,j,k)+increment(40)
      predil(i,j,k)=predil(i,j,k)+increment(41)
      visdif1(i,j,k)=visdif1(i,j,k)+increment(42)
      visdif2(i,j,k)=visdif2(i,j,k)+increment(43)
      visdif3(i,j,k)=visdif3(i,j,k)+increment(44)
      !
    enddo
    enddo
    enddo
    !
    nsamples=nsamples+1
    mean_time_weight=mean_time_weight+interval
    
    mean_last_sample_step=nstep
    mean_last_sample_time=time

    liosta=.true.
    !
    if(lio) print*,' ** meanflow calculated, nsamples=',nsamples,'nstep=',nstep
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='meanflowcal', &
                                              timecost=subtime, &
                                              message='data collection for statistics')
      !
      endif
    endif
    !
    return
    !
  end subroutine meanflowcal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine meanflowcal.                            |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to calculate spatical averaged variables. |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 15-05-2022  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine meanflowxzm
    !
    use commvar,  only : ndims
    use commarray,only : vel,prs,rho,tmp,x,q
    use parallel, only : mpi_ikgroup
    !
    ! local data
    integer :: i,j,k
    integer,save :: ks,ke
    logical,save :: linit=.true.
    real(real_kind),save :: varsamp
    real(real_kind) :: eng,ro,u1,u2,u3
    !
    if(linit) then
      allocate(ro_xzm(0:jm),u1_xzm(0:jm),u2_xzm(0:jm),t_xzm(0:jm),     &
               p_xzm(0:jm),eng_xzm(0:jm),tke_xzm(0:jm),ee_xzm(0:jm))
      !
      if(ndims==2) then
        ks=0
        ke=0
        varsamp=real(ia,kind=real_kind)
      elseif(ndims==3) then
        ks=1
        ke=km
        varsamp=real(ia*ka,kind=real_kind)
      endif
      !
      linit=.false.
      !
    endif
    !
    ro_xzm=0.e0_real_kind
    u1_xzm=0.e0_real_kind
    u2_xzm=0.e0_real_kind
     t_xzm=0.e0_real_kind
     p_xzm=0.e0_real_kind
   eng_xzm=0.e0_real_kind
    !
    tke_xzm=0.e0_real_kind
    ee_xzm=0.e0_real_kind
    !
    do k=ks,ke
    do i=1,im
      !
      do j=0,jm
        !
        ro=rho(i,j,k)
        eng=q(i,j,k,5)/ro
        !
        ro_xzm(j)=ro_xzm(j)+ro
         p_xzm(j)= p_xzm(j)+prs(i,j,k)
        !
        u1_xzm(j)=u1_xzm(j)+ro*vel(i,j,k,1)
        u2_xzm(j)=u2_xzm(j)+ro*vel(i,j,k,2)
         t_xzm(j)= t_xzm(j)+ro*tmp(i,j,k)
       eng_xzm(j)=eng_xzm(j)+q(i,j,k,5)
        !
        tke_xzm(j)=tke_xzm(j)+ro*(vel(i,j,k,1)**2+vel(i,j,k,2)**2+     &
                                  vel(i,j,k,3)**2)
        ee_xzm(j)=ee_xzm(j)+ro*eng**2
        !
      enddo
      !
    enddo
    enddo
    !
    p_xzm =psum( p_xzm,comm=mpi_ikgroup(jrk))
    ro_xzm=psum(ro_xzm,comm=mpi_ikgroup(jrk))
    u1_xzm=psum(u1_xzm,comm=mpi_ikgroup(jrk))
    u2_xzm=psum(u2_xzm,comm=mpi_ikgroup(jrk))
     t_xzm=psum( t_xzm,comm=mpi_ikgroup(jrk))
    eng_xzm=psum(eng_xzm,comm=mpi_ikgroup(jrk))
    !
    tke_xzm=psum(tke_xzm,comm=mpi_ikgroup(jrk))
    ee_xzm=psum(ee_xzm,comm=mpi_ikgroup(jrk))
    !
    u1_xzm=u1_xzm/ro_xzm
    u2_xzm=u2_xzm/ro_xzm
    t_xzm = t_xzm/ro_xzm
    eng_xzm=eng_xzm/ro_xzm
    !
    tke_xzm=tke_xzm/ro_xzm
    ee_xzm=ee_xzm/ro_xzm
    !
    ro_xzm=ro_xzm/varsamp
     p_xzm= p_xzm/varsamp
    !
    tke_xzm=sqrt(tke_xzm-(u1_xzm**2+u2_xzm**2))
    ee_xzm=sqrt(ee_xzm-eng_xzm**2)
    !
  end subroutine meanflowxzm
  !+-------------------------------------------------------------------+
  !| The end of the subroutine meanflowxzm.                            |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to calculate turbulence statistics.            |
  !+-------------------------------------------------------------------+
  !| ref: Samtaney, et al., Physics of Fluids, 2001,13,1415-1430.      |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 17-08-2023  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine turbstats
    !
    use commvar,  only : reynolds,lrestart,mach,nondimen
    use commarray,only : vel,rho,tmp,dvel,q
    use fludyna,  only : miucal,sos
    use utility,  only : listinit,listwrite
    !
    type(tsta) :: stas
    !
    integer :: i,j,k,ns
    real(real_kind) :: s11,s12,s13,s22,s23,s33,div,miu,dissa
    real(real_kind) :: rsamples,miudrho,dudx2,csavg,v2,cs,ufluc
    !
    logical :: fex
    logical,save :: linit=.true.
    integer,save :: hand_fs
    !
    if(linit) then
      !
      if(lio) then
        call listinit(filename='turbstats.dat',handle=hand_fs, &
                          firstline='nstep time urms taylorlength kolmoglength Retaylor machrms macht roE')
      endif
      !
      linit=.false.
      !
    endif
    !
    rsamples=real(ia*ja*ka,kind=real_kind)
    !
    stas%urms=0.e0_real_kind
    stas%machrms=0.e0_real_kind
    stas%rhoe=0.e0_real_kind
    !
    miudrho=0.e0_real_kind
    dudx2=0.e0_real_kind
    csavg=0.e0_real_kind
    dissa=0.e0_real_kind
    do k=1,km
    do j=1,jm
    do i=1,im
      !
      if(nondimen) then
        miu=miucal(tmp(i,j,k))/Reynolds
      else
        miu=miucal(tmp(i,j,k))
      endif
      !
      s11=dvel(i,j,k,1,1)
      s12=0.5e0_real_kind*(dvel(i,j,k,1,2)+dvel(i,j,k,2,1))
      s13=0.5e0_real_kind*(dvel(i,j,k,1,3)+dvel(i,j,k,3,1))
      s22=dvel(i,j,k,2,2)
      s23=0.5e0_real_kind*(dvel(i,j,k,2,3)+dvel(i,j,k,3,2))
      s33=dvel(i,j,k,3,3)
      !
      div=s11+s22+s33
      !
      v2=vel(i,j,k,1)**2+vel(i,j,k,2)**2+vel(i,j,k,3)**2
      !
      cs=sos(tmp(i,j,k))
      !
      stas%urms=stas%urms+v2
      !
      dudx2=dudx2+s11**2+s22**2+s33**2
      !
      miudrho=miudrho+miu/rho(i,j,k)
      !
      csavg=csavg+cs
      !
      stas%machrms=stas%machrms+v2/(cs*cs)
      !
      stas%rhoe=stas%rhoe+q(i,j,k,5)
      !
      dissa=dissa+2.e0_real_kind*miu*(s11**2+s22**2+s33**2+2.e0_real_kind*(s12**2+s13**2+s23**2)-num1d3*div**2)
      !
    enddo
    enddo
    enddo
    stas%urms  = sqrt(psum(stas%urms)/rsamples)
    dudx2      = num1d3*psum(dudx2)/rsamples
    miudrho    = psum(miudrho)/rsamples
    csavg      = psum(csavg)/rsamples
    dissa      = psum(dissa)/rsamples
    !
    stas%machrms=sqrt(psum(stas%machrms)/rsamples)
    !
    stas%rhoe=psum(stas%rhoe)/rsamples
    !
    ufluc=stas%urms/sqrt(3.e0_real_kind)
    !
    stas%macht         = stas%urms/csavg
    stas%taylorlength  = ufluc/sqrt(dudx2)
    stas%retaylor      = ufluc*stas%taylorlength/miudrho
    stas%kolmoglength  = sqrt(sqrt(miudrho**3/dissa))
    ! stas%kolmogvelocity= sqrt(sqrt(dissipation*miudrho))
    ! stas%kolmogtime    = sqrt(miudrho/dissipation)
    !
    if(lio) call listwrite(hand_fs,stas%urms,stas%taylorlength,       &
                stas%kolmoglength,stas%Retaylor,stas%machrms,stas%macht,stas%rhoe)
    !
  end subroutine turbstats
  !+-------------------------------------------------------------------+
  !| The end of the subroutine turbstats.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to calculate and output instantous status.|
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine statcal(timerept)
    !
    use commvar,  only : flowtype,voldom
    use commarray,only : vel,prs,rho,tmp,spc,cell,x
    use interp,   only : interlinear
#ifdef COMB
    use thermchem,only : heatrate,spcindex
#endif
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k
    real(clock_kind) :: time_beg
    real(real_kind) :: qdot,var1,var2
    real(clock_kind),save :: subtime=0.0_clock_kind
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    if(trim(flowtype)=='tgv' .or. trim(flowtype)=='hit') then
      enstophy=enstophycal()
      kenergy =kenergycal()
      dissipation=diss_rate_cal()
      !
      if(trim(flowtype)=='hit') then
        !
        call turbstats
        !
      endif
      !
    elseif(trim(flowtype)=='bl' .or. trim(flowtype)=='swbli') then
      fbcx=fbcxbl()
      massflux=massfluxcal()
      wrms=wrmscal()
      wallheatflux=whfbl()
      !
      ! can be used for reacting case
      ! maxT=maxval(tmp(0:im,0:jm,0:km))
      ! maxT=pmax(maxT)
      ! !
      ! overall_qdot=0.d0
      ! v_H2O=0.d0
      ! v_HO2=0.d0
      ! !
      ! do i=1,im
      !   do j=1,jm
      !     do k=1,km
      !       overall_qdot=overall_qdot+heatrate(rho(i,j,k),tmp(i,j,k),spc(i,j,k,:))*cell(i,j,k)%vol
      !       v_H2O =v_H2O+spc(i,j,k,spcindex('H2O'))*rho(i,j,k)*cell(i,j,k)%vol
      !       v_HO2 =v_HO2+spc(i,j,k,spcindex('HO2'))*rho(i,j,k)*cell(i,j,k)%vol
      !     enddo 
      !   enddo 
      ! enddo   
      ! !
      ! overall_qdot=psum(overall_qdot)
      ! v_H2O =psum(v_H2O) /voldom
      ! v_HO2 =psum(v_HO2) /voldom
      !
    elseif(trim(flowtype)=='tbl') then
      !
      call meanflowxzm
      !
      fbcx=fbcxbl()
      massflux=massfluxcal()
      wrms=wrmscal()
      wallheatflux=whfbl()
      nominal_thickness=blthickness('nominal')
      !
    elseif(trim(flowtype)=='channel') then
      !
      fbcx=fbcxchan()
      !
      massflux=massfluxchan()
      !
      wrms=wrmscal()
      !
      if(abs(massflux_target)<1.e-16_real_kind) then
        !
        massflux_target=massflux
        force=0.e0_real_kind
        !
        if(lio) print*,' ** target mass flux= ',massflux_target
        !
      endif
      !
      force(1)=chanfoce(force(1),massflux,fbcx,massflux_target)
      
      call bcast(force)
      
    elseif(trim(flowtype)=='cylinder') then
      !
      vel_incom=0.e0_real_kind
      prs_incom=0.e0_real_kind
      rho_incom=0.e0_real_kind
      !
      if(irk==0 .and. jrk==jrkm) then
        vel_incom=vel(0,jm,0,1)
        prs_incom=prs(0,jm,0)
        rho_incom=rho(0,jm,0)
      endif
      !
      vel_incom=psum(vel_incom)
      prs_incom=psum(prs_incom)
      rho_incom=psum(rho_incom)
      !
    elseif(flowtype=='tgvflame'.or. flowtype=='1dflame'.or.flowtype=='0dreactor' &
        .or.flowtype=='h2supersonic') then
      
#ifdef COMB
      tmpmax=maxval(tmp(0:im,0:jm,0:km))
      tmpmax=pmax(tmpmax)
      rhomax=maxval(rho(0:im,0:jm,0:km))
      rhomax=pmax(rhomax)
      umax=maxval(vel(0:im,0:jm,0:km,1))
      umax=pmax(umax)
      !
      enstophy=enstophycal()
      !
      var1=0.e0_real_kind
      var2=0.e0_real_kind
      !
      qdotmax=-1.e30_real_kind
      !
      do i=0,im
        do j=0,jm
          do k=0,km
            !
            qdot=heatrate(rho(i,j,k),tmp(i,j,k),spc(i,j,k,:))
            if(qdot>qdotmax) then
              qdotmax=qdot
            endif
            !
          enddo 
        enddo 
      enddo  
      qdotmax=pmax(qdotmax)
      !
#endif
      !
    endif
    !
    call maxmincal
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='statcal', &
                                              timecost=subtime, &
                                              message='on-fly statistics')
      !
      endif
    endif
    !
  end subroutine statcal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine statcal.                                |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is to return min and max variables.               |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine maxmincal
    !
    use commvar,   only : im,jm,km
    use commarray, only : q
    !
    ! local data
    integer :: n
    logical,save :: linit=.true.
    !
    if(linit) then
      allocate(max_q(1:numq),min_q(1:numq))
      linit=.false.
    endif
    !
    do n=1,numq
      !
      max_q(n)=maxval(q(0:im,0:jm,0:km,n))
      min_q(n)=minval(q(0:im,0:jm,0:km,n))
      !
      max_q(n)=pmax(max_q(n))
      min_q(n)=pmin(min_q(n))
      !
    enddo
    !
    return
    !
  end subroutine maxmincal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine maxmincal.                              |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to print state on screen and write to a   |
  !| file.                                                             |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine statout(time_verybegin,finishing)
    !
    use commvar, only : flowtype,nstep,time,maxstep,lrestart,feqlist,uinf
    use parallel,only : ptime
    use utility,  only : listinit,listwrite
    !
    ! arguments
    real(clock_kind),intent(in),optional :: time_verybegin
    logical,intent(in),optional :: finishing
    !
    ! local data
    logical,save :: linit=.true.
    logical :: fex
    integer :: nprthead=200
    integer :: i,ferr,ns,walltime
    integer,save :: hand_fs
    real(real_kind) :: l_0
    character(len=1024) :: fstitle
    if(present(finishing)) then
      if(finishing) then
        if(lio.and..not.linit) close(hand_fs)
        return
      endif
    endif
    ! 
    if(lio) then
      !
      if(linit) then
        !
        if(trim(flowtype)=='tgv' .or. trim(flowtype)=='hit') then
          fstitle='nstep time kenergy enstophy dissipation'
        elseif(trim(flowtype)=='channel') then
          fstitle='nstep time massflux fbcx forcex wrms'
        elseif(trim(flowtype)=='bl' .or. trim(flowtype)=='swbli') then
          fstitle='nstep time massflux fbcx wallheatflux wrms'
          !can be used for reacting case
          ! write(hand_fs,"(A7,1X,A13,4(1X,A20))")'nstep time',      &
          !                  'maxT overall-qdot H2O_aver HO2_aver'
        elseif(trim(flowtype)=='tbl') then
          fstitle='nstep time massflux fbcx blthickness wrms'
        elseif(flowtype=='tgvflame' .or. flowtype=='1dflame' .or. flowtype=='0dreactor' .or. &
               flowtype=='h2supersonic') then
          fstitle='nstep time maxT maxU maxHRR xflame vflame pout'
        else
          fstitle='nstep time maxq1 maxq2 maxq3 maxq4 maxq5'
        endif
        !
        call listinit(filename='flowstate.dat',handle=hand_fs, &
                      firstline=trim(fstitle))
        !
        linit=.false.
        !
      endif
      !
      if(trim(flowtype)=='tgv' .or. trim(flowtype)=='hit') then
        call listwrite(hand_fs,kenergy,enstophy,dissipation)
      elseif(trim(flowtype)=='channel') then
        call listwrite(hand_fs,massflux,fbcx,force(1),wrms)
      elseif(trim(flowtype)=='bl' .or. trim(flowtype)=='tbl' .or. trim(flowtype)=='swbli') then
        call listwrite(hand_fs,massflux,fbcx,wallheatflux,wrms)
      elseif(trim(flowtype)=='cylinder') then
        call listwrite(hand_fs,vel_incom,prs_incom,rho_incom)
      elseif(flowtype=='tgvflame' .or. flowtype=='1dflame' .or. flowtype=='0dreactor' .or. &
             flowtype=='h2supersonic') then
        call listwrite(hand_fs,tmpmax,umax,qdotmax,xflame,vflame,poutrt)
      else
        ! general flowstate
        call listwrite(hand_fs,max_q(1),max_q(2),max_q(3),max_q(4),max_q(5))
      endif
      !
      if(feqlist>0) then
      if(mod(nstep,feqlist)==0) then
        !
        if(mod(nstep,nprthead*feqlist)==0) then
          write(*,"(2X,A7,6(1X,A13))")'nstep','time','q1max','q2max','q3max','q4max','q5max'
          !
          write(*,'(2X,92A)')('-',i=1,91)
        endif
        !
        write(*,"(2X,I7,1X,E13.6E2,5(1X,E13.6E2))")nstep,time,(max_q(i),i=1,5)
        !
      endif
      endif
      !
      !
    endif
    !
  end subroutine statout
  !+-------------------------------------------------------------------+
  !| The end of the subroutine statprint.                              |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return spatial averaged enstrophy.            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  function enstophycal() result(vout)
    !
    use commvar,   only : im,jm,km,ia,ja,ka,roinf,uinf
    use commarray, only : vel,cell,rho,dvel
    use commfunc,  only : volhex
    !
    real(real_kind) :: vout
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: omega(3),omegam
    real(real_kind) :: l_0,u_0
    !
    vout=0.e0_real_kind
    !
    if(ndims==2) then
      k=0
      do j=1,jm
      do i=1,im
        !
        omega(3)=dvel(i,j,k,2,1)-dvel(i,j,k,1,2)
        omegam=omega(3)*omega(3)
        !
        vout=vout+rho(i,j,k)*omegam
        !
        !
      enddo
      enddo
      vout=0.5e0_real_kind*psum(vout)/real(ia*ja,kind=real_kind)
    elseif(ndims==3) then
      do k=1,km
      do j=1,jm
      do i=1,im
        ! dx=
        omega(1)=dvel(i,j,k,3,2)-dvel(i,j,k,2,3)
        omega(2)=dvel(i,j,k,1,3)-dvel(i,j,k,3,1)
        omega(3)=dvel(i,j,k,2,1)-dvel(i,j,k,1,2)
        omegam=omega(1)*omega(1)+omega(2)*omega(2)+omega(3)*omega(3)
        !
        vout=vout+rho(i,j,k)*omegam
        !
        !
      enddo
      enddo
      enddo
      !
      vout=0.5e0_real_kind*psum(vout)/real(grid_count64([ia,ja,ka]),kind=real_kind)
    endif
    !
    l_0=xmax/(2.e0_real_kind*pi)
    !
    vout=vout/(roinf*(uinf/l_0)**2)
    !
    return
    !
  end function enstophycal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine enstophycal.                            |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return spatial averaged kinetic energy.       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  function kenergycal() result(vout)
    !
    use commvar,   only : im,jm,km,ia,ja,ka,roinf,uinf
    use commarray, only : vel,cell,rho,dvel
    use commfunc,  only : volhex
    !
    real(real_kind) :: vout
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: var1
    !
    vout=0.e0_real_kind
    if(ndims==2) then
      k=0
      do j=1,jm
      do i=1,im
        ! 
        var1=vel(i,j,k,1)**2+vel(i,j,k,2)**2+vel(i,j,k,3)**2
        !
        vout=vout+rho(i,j,k)*var1
      enddo
      enddo
      !
      vout=0.5e0_real_kind*psum(vout)/real(ia*ja,kind=real_kind)
    elseif(ndims==3) then
      do k=1,km
      do j=1,jm
      do i=1,im
        ! 
        var1=vel(i,j,k,1)**2+vel(i,j,k,2)**2+vel(i,j,k,3)**2
        !
        vout=vout+rho(i,j,k)*var1
      enddo
      enddo
      enddo
      !
      vout=0.5e0_real_kind*psum(vout)/real(grid_count64([ia,ja,ka]),kind=real_kind)
    endif
    !
    vout=vout/(roinf*uinf*uinf)
    !
    return
    !
  end function kenergycal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine kenergycal.                             |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return spatial averaged dissipation rate.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  function diss_rate_cal() result(vout)
    !
    use commvar,  only : im,jm,km,ia,ja,ka,reynolds,nondimen
    use commarray,only : tmp,dvel
    use fludyna,  only : miucal
    !
    real(real_kind) :: vout
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: var1,miu
    real(real_kind) :: du11,du12,du13,du21,du22,du23,du31,du32,du33,           &
               s11,s12,s13,s22,s23,s33,div
    !
    vout=0.e0_real_kind
    !
    do k=1,km
    do j=1,jm
    do i=1,im
      ! 
      if(nondimen) then
        miu=miucal(tmp(i,j,k))/reynolds
      else
        miu=miucal(tmp(i,j,k))
      endif
      !
      du11=dvel(i,j,k,1,1); du12=dvel(i,j,k,1,2); du13=dvel(i,j,k,1,3)
      du21=dvel(i,j,k,2,1); du22=dvel(i,j,k,2,2); du23=dvel(i,j,k,2,3)
      du31=dvel(i,j,k,3,1); du32=dvel(i,j,k,3,2); du33=dvel(i,j,k,3,3)
      !
      s11=du11; s12=0.5e0_real_kind*(du12+du21); s13=0.5e0_real_kind*(du13+du31)
                s22=du22;              s23=0.5e0_real_kind*(du23+du32)
                                       s33=du33
      !
      div=s11+s22+s33
      !
      var1=2.e0_real_kind*miu*(s11**2+s22**2+s33**2+2.e0_real_kind*(s12**2+s13**2+s23**2)- &
                                                          num1d3*div**2)
      !
      vout=vout+var1
      !
    enddo
    enddo
    enddo
    !
    vout=psum(vout)/real(grid_count64([ia,ja,ka]),kind=real_kind)
    !
    return
    !
  end function diss_rate_cal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine diss_rate_cal.                          |
  !+-------------------------------------------------------------------+
  !+-------------------------------------------------------------------+
  !| This function is to return rms spanwise velocity fluctuation.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  function wrmscal() result(vout)
    !
    use commvar,   only : im,jm,km,ia,ja,ka
    use commarray, only : vel
    !
    real(real_kind) :: vout
    !
    ! local data
    integer :: i,j,k,k1,k2
    real(real_kind) :: norm
    !
    if(ndims==2) then
      k1=0
      k2=0
      norm=real(ia*ja,kind=real_kind)
    elseif(ndims==3) then
      k1=1
      k2=km
      norm=real(ia*ja*ka,kind=real_kind)
    else
      print*,' !! ndims=',ndims
      stop ' !! error @ fbcxchan !!'
    endif
    !
    vout=0.e0_real_kind
    do k=k1,k2
    do j=1,jm
    do i=1,im
      vout=vout+vel(i,j,k,3)*vel(i,j,k,3)
    enddo
    enddo
    enddo
    !
    vout=sqrt(psum(vout)/norm)
    !
    return
    !
  end function wrmscal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine wrmscal.                                |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return wall skin-friction of bl flow.         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 29-09-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function fbcxbl()
    !
    use commvar,  only : reynolds,nondimen
    use commarray,only : tmp,dvel,x
    use parallel, only : jrk,jrkm
    use fludyna,  only : miucal
    use commfunc, only : arquad3d
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: miu,norm,area
    real(real_kind) :: tau(0:im,0:km)
    !
    fbcxbl=0.e0_real_kind
    norm=0.e0_real_kind
    !
    if(jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
        !
        if(nondimen) then
          miu=miucal(tmp(i,j,k))/reynolds
        else
          miu=miucal(tmp(i,j,k))
        endif
        !
        tau(i,k)=miu*dvel(i,j,k,1,2)
      enddo
      enddo
      !
      if(ndims==2) then
        !
        k=0
        do i=1,im
          area=abs(x(i,j,k,1)-x(i-1,j,k,1))
          fbcxbl=fbcxbl+0.5e0_real_kind*area*(tau(i,k)+tau(i-1,k))
          norm=norm+area
        enddo
        !
      elseif(ndims==3) then
        do k=1,km
        do i=1,im
          area=arquad3d(x(i-1,j,k-1,:),x(i,j,k-1,:),                 &
                        x(i,j,k,:),x(i-1,j,k,:))
          fbcxbl=fbcxbl+0.25e0_real_kind*area*(tau(i,k)+tau(i-1,k)+tau(i,k-1)+tau(i-1,k-1))
          norm=norm+area
        enddo
        enddo
      else
        print*,' !! ndims=',ndims
        stop ' !! error @ fbcxbl !!'
      endif
      !
    endif
    !
    fbcxbl=psum(fbcxbl)/psum(norm)
    !
    return
    !
  end function fbcxbl
  !+-------------------------------------------------------------------+
  !| The end of the subroutine fbcxbl.                                 |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return wall skin-friction of bl flow.         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 29-09-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function blthickness(which_thickness) result(thickness)
    !
    use commvar,  only : reynolds
    use commarray,only : tmp,dvel,x
    use parallel, only : jrk,jrkm
    use fludyna,  only : miucal
    use interp,   only : interlinear
    !
    character(len=*),intent(in) :: which_thickness
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: miu,norm,area
    real(real_kind) :: tau(0:im,0:km)
    !
    if(which_thickness=='nominal') then
      !
      thickness=0.e0_real_kind
      do j=1,jm
        !
        if(u1_xzm(j-1)<0.99e0_real_kind .and. u1_xzm(j)>=0.99e0_real_kind) then
          thickness=interlinear(u1_xzm(j-1),u1_xzm(j),                 &
                                x(0,j-1,0,2),x(0,j,0,2),0.99e0_real_kind)
        endif
        !
      enddo
      !
    else
      stop ' !! which_thickness not defined @ blthickness'
    endif
    !
    thickness=pmax(thickness)
    !
    ! if(thickness>1.05d0) then
    !   if(lio) print*,' ** target BL thickness achieved:',thickness
    !   call mpistop
    ! endif
    !
    return
    !
  end function blthickness
  !+-------------------------------------------------------------------+
  !| The end of the subroutine blthickness.                            |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This function is to return wall wallheatflux of bl flow.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 29-09-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function whfbl()
    !
    use commvar,  only : reynolds,const5,prandtl,nondimen,cp
    use commarray,only : tmp,dtmp,x
    use parallel, only : jrk,jrkm
    use fludyna,  only : miucal
    use commfunc, only : arquad3d
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: miu,hcc,norm,area
    real(real_kind) :: qw(0:im,0:km)
    !
    whfbl=0.e0_real_kind
    norm=0.e0_real_kind
    !
    if(jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
        if(nondimen) then
          miu=miucal(tmp(i,j,k))/reynolds
          hcc=(miu/prandtl)/const5
        else
          miu=miucal(tmp(i,j,k))
          hcc=cp*miu/prandtl
        endif
        !
        qw(i,k)=hcc*dtmp(i,j,k,2)
      enddo
      enddo
      !
      if(ndims==2) then
        !
        k=0
        do i=1,im
          area=abs(x(i,j,k,1)-x(i-1,j,k,1))
          whfbl=whfbl+0.5e0_real_kind*area*(qw(i,k)+qw(i-1,k))
          norm=norm+area
        enddo
        !
      elseif(ndims==3) then
        do k=1,km
        do i=1,im
          area=arquad3d(x(i-1,j,k-1,:),x(i,j,k-1,:),                 &
                        x(i,j,k,:),x(i-1,j,k,:))
          whfbl=whfbl+0.25e0_real_kind*area*(qw(i,k)+qw(i-1,k)+qw(i,k-1)+qw(i-1,k-1))
          norm=norm+area
        enddo
        enddo
      else
        print*,' !! ndims=',ndims
        stop ' !! error @ whfbl !!'
      endif
      !
    endif
    !
    whfbl=psum(whfbl)/psum(norm)
    !
    return
    !
  end function whfbl
  !+-------------------------------------------------------------------+
  !| The end of the subroutine whfbl.                                  |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return wall skin-friction of channel.         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function fbcxchan()
    !
    use commvar,  only : reynolds,nondimen
    use commarray,only : tmp,dvel
    use parallel, only : jrk,jrkm
    use fludyna,  only : miucal
    !
    ! local data
    integer :: i,j,k,k1,k2
    real(real_kind) :: miu,norm
    !
    fbcxchan=0.e0_real_kind
    !
    if(ndims==2) then
      k1=0
      k2=0
      norm=real(ia,kind=real_kind)
    elseif(ndims==3) then
      k1=1
      k2=km
      norm=real(ia*ka,kind=real_kind)
    else
      print*,' !! ndims=',ndims
      stop ' !! error @ fbcxchan !!'
    endif
    !
    if(jrk==0) then
      j=0
      do k=k1,k2
      do i=1,im
        !
        if(nondimen) then
          miu=miucal(tmp(i,j,k))/reynolds
        else
          miu=miucal(tmp(i,j,k))
        endif
        !
        fbcxchan=fbcxchan+miu*dvel(i,j,k,1,2)
      enddo
      enddo
      !
    endif
    !
    if(jrk==jrkm) then
      !
      j=jm
      do k=k1,k2
      do i=1,im
        !
        if(nondimen) then
          miu=miucal(tmp(i,j,k))/reynolds
        else
          miu=miucal(tmp(i,j,k))
        endif
        !
        fbcxchan=fbcxchan-miu*dvel(i,j,k,1,2)
      enddo
      enddo
    endif
    !
    fbcxchan=psum(fbcxchan)/norm
    !
    return
    !
  end function fbcxchan
  !+-------------------------------------------------------------------+
  !| The end of the subroutine fbcxchan.                               |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This function is to return mass flux of flow.                     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 29-09-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function massfluxcal()
    !
    use commvar,  only : voldom
    use commarray,only : x,q,rho,cell
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: dy,var1,norm
    !
    massfluxcal=0.e0_real_kind
    !
    if(ndims==2) then
      !
      k=0
      do j=1,jm
      do i=1,im
        var1=0.25e0_real_kind*(q(i-1,j-1,k,2)+q(i,j-1,k,2)+q(i-1,j,k,2)+q(i,j,k,2))
        !
        massfluxcal=massfluxcal+var1*cell(i,j,k)%vol
        !
      enddo
      enddo
      !
    elseif(ndims==3) then
      !
      do k=1,km
      do j=1,jm
      do i=1,im
        var1=0.125e0_real_kind*( q(i-1,j-1,k,2)  +q(i,j-1,k,2)  +q(i-1,j,k,2)  +q(i,j,k,2) + &
                       q(i-1,j-1,k-1,2)+q(i,j-1,k-1,2)+q(i-1,j,k-1,2)+q(i,j,k-1,2) )
        !
        massfluxcal=massfluxcal+var1*cell(i,j,k)%vol
        !
      enddo
      enddo
      enddo
      !
    else
      print*,' !! ndims=',ndims
      stop ' !! error @ massfluxcal !!'
    endif
    !
    massfluxcal=psum(massfluxcal)/voldom
    !
    return
    !
  end function massfluxcal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine massfluxcal.                            |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This function is to return mass flux of channel flow.             |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021  | Created by J. Fang STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  real(real_kind) function massfluxchan()
    !
    use commarray,only : x,q,rho
    !
    ! local data
    integer :: i,j,k,k1,k2
    real(real_kind) :: dy,var1,norm
    !
    massfluxchan=0.e0_real_kind
    !
    if(ndims==2) then
      k1=0
      k2=0
      norm=real(ia,kind=real_kind)
    elseif(ndims==3) then
      k1=1
      k2=km
      norm=real(ia*ka,kind=real_kind)
    else
      print*,' !! ndims=',ndims
      stop ' !! error @ massfluxchan !!'
    endif
    !
    do k=k1,k2
    do j=1,jm
    do i=1,im
      dy=x(i,j,k,2)-x(i,j-1,k,2)
      var1=0.5e0_real_kind*(q(i,j,k,2)+q(i,j-1,k,2))
      !
      massfluxchan=massfluxchan+var1*dy
      !
    enddo
    enddo
    enddo
    !
    massfluxchan=psum(massfluxchan)/norm
    !
    return
    !
  end function massfluxchan
  !+-------------------------------------------------------------------+
  !| The end of the subroutine massfluxchan.                           |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to calcualte the body force in the channel|
  !| to main the target mass flux.                                     |
  !+-------------------------------------------------------------------+
  !| ref: Lenormand, E., Sagaut, P.  and Phuoc, L.T., Large eddy       |
  !|      simulation of subsonic and supersonic channel flow at        |
  !|      moderate Reynolds number. international journal for numerical|
  !|       methods in fluids, 2000, 32: 369-406.                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 22-Mar-2019  | Created by J. Fang STFC Daresbury Laboratory       |
  !+-------------------------------------------------------------------+
  real(real_kind) function chanfoce(force,massflux,friction,massfluxtarget)
    !
    use commvar, only: time,roinf,uinf,ref_len,ref_tim,ref_miu,nondimen
    !
    ! arguments
    real(real_kind),intent(in) :: force,massflux,friction,massfluxtarget
    !
    ! local data
    real(real_kind) :: gn,qn1,ly,feedback_force,fixed_force
    integer :: env_status,i,ich
    logical :: use_fixed_force
    character(len=32) :: force_mode,force_fixed
    !
    ly=(ymax-ymin)
    !
    if(nstep==0) then
      feedback_force=friction/ly
    else
      gn=(ly*force-friction)
      qn1=massflux+deltat*gn
      feedback_force=force-(2.e0_real_kind*(qn1-massfluxtarget)-                 &
               0.2e0_real_kind*(massflux-massfluxtarget))/ly*(uinf/ref_len)
    endif
    !
    force_mode='feedback'
    call get_case_option('channel_force_mode',force_mode, &
                                  status=env_status)
    if(env_status/=0 .or. len_trim(force_mode)==0) force_mode='feedback'
    do i=1,len_trim(force_mode)
      ich=iachar(force_mode(i:i))
      if(ich>=iachar('A') .and. ich<=iachar('Z')) then
        force_mode(i:i)=achar(ich+iachar('a')-iachar('A'))
      endif
    enddo
    !
    use_fixed_force=.false.
    force_fixed=''
    call get_case_option('channel_force_fixed',force_fixed, &
                                  status=env_status)
    if(env_status==0 .and. len_trim(force_fixed)>0) then
      read(force_fixed,*) fixed_force
      use_fixed_force=.true.
    endif
    !
    if(trim(force_mode)=='fixed' .or. use_fixed_force) then
      if(.not.use_fixed_force) fixed_force=force
      chanfoce=fixed_force
    elseif(trim(force_mode)=='frozen' .or. trim(force_mode)=='freeze') then
      if(.not.frozen_initialised) then
        frozen_force=feedback_force
        frozen_initialised=.true.
      endif
      chanfoce=frozen_force
    else
      chanfoce=feedback_force
    endif
    !
    ! if(nondimen) then
    !   if(lio) write(*,"(I7,6(1X,E20.13E2))")                           &
    !                      nstep,time,deltat*gn 
    !                      !massflux,qn1,force,chanfoce,friction
    ! else
    !   if(lio) write(*,"(I7,6(1X,E20.13E2))")                           &
    !           nstep,time/ref_tim,                                      &
    !           deltat*gn/(roinf*uinf*ref_len)
    !           ! massflux/(ref_den*uinf*ref_len),                      &
    !           ! qn1/(ref_den*uinf*ref_len),                           &
    !           ! force/(ref_den*uinf*uinf/ref_len),                 &
    !           ! chanfoce/(ref_den*uinf*uinf/ref_len),              &
    !           ! friction/(ref_miu*uinf/ref_len)
    ! endif
    ! !
    ! if(nstep==100) call mpistop
    !
  end function chanfoce
  !+-------------------------------------------------------------------+
  !| The end of the subroutine chanfoce.                               |
  !+-------------------------------------------------------------------+
  !!
end module statistic
!+---------------------------------------------------------------------+
!| The end of the module statistic.                                    |
!+---------------------------------------------------------------------+
