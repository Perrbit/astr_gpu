module chemistry_flow_solver
  use iso_fortran_env, only: real64,int64
  use constdef, only: num1d60,num1d12,num2d3
  use chemistry_air5_data, only: air5_num_species,air5_species_name, &
    air5_temperature_min_k,air5_formation_energy
  use chemistry_model, only: chemistry_status_ok,air5_ratio_bisection_iterations, &
    air5_interior_ratio,air5_limit_filter_species,air5_transport_species_ratio, &
    air5_close_species_flux_moment,air5_transport_roundoff_gamma,air5_preserve_zero_flux_support
  use chemistry_state_layout, only: air5_num_conservative,air5_idx_density, &
    air5_idx_momentum_first,air5_idx_total_energy,air5_idx_species_first, &
    air5_idx_species_last,air5_idx_ev
  use chemistry_flow_state, only: air5_conservative_to_primitive
  use chemistry_thermo, only: air5_species_gas_constant,air5_species_cv_tr, &
    air5_species_vibrational_energy
  use chemistry_ros2, only: air5_ros2_advance
  use chemistry_flow_runtime, only: configure_air5_source_mode,air5_active_source_mode, &
    air5_layered_diffusion,air5_symmetric_species_convection
  use chemistry_transport, only: air5_diffusive_flux
  implicit none
  private

  real(real64), allocatable, save :: momentum_flux(:,:,:,:)
  real(real64), allocatable, save :: energy_flux(:,:,:,:)
  real(real64), allocatable, save :: species_flux(:,:,:,:,:)
  real(real64), allocatable, save :: vibrational_flux(:,:,:,:)
  real(real64), allocatable, save :: diffusion_ratio(:,:,:)
  real(real64), allocatable, save :: convection_fluid_ratio(:,:,:)
  real(real64), allocatable, save :: convection_low_state(:,:,:,:)
  real(real64), allocatable, save :: top_normal_high_rhs(:,:,:)
  real(real64), allocatable, save :: convection_face(:,:,:,:),convection_face_buffer(:,:)
  real(real64), allocatable, save :: diffusion_energy_ratio(:,:,:),species_energy_flux(:,:,:,:)
  real(real64), allocatable, save :: transport_origin_species(:,:,:,:)
  real(real64), allocatable, save :: transport_origin_ev(:,:,:)
  real(real64), allocatable, save :: transport_origin_state(:,:,:,:)
  real(real64), save :: vibrational_floor_energy(air5_num_species)=0.0_real64
  logical, save :: vibrational_floor_configured=.false.
  integer, parameter :: air5_limiter_constraint_species=1
  integer, parameter :: air5_limiter_constraint_vibrational=2
  integer, parameter :: air5_limiter_constraint_density=3
  integer, parameter :: air5_limiter_constraint_translational=4
  integer, parameter :: air5_limiter_constraint_count=4

  public :: air5_diffusion_rhs
  public :: air5_convection_rhs
  public :: air5_limit_full_state_convection
  public :: air5_save_filter_species_base
  public :: air5_compensation_filter_state
  public :: air5_limit_filtered_state
  public :: air5_chemistry_half_step
  public :: air5_characteristic_top_rhs
  public :: air5_filter_conservative,configure_air5_filter_exchange,exchange_air5_filter_strips
  public :: air5_filter_configuration
  public :: exchange_air5_filter_faces,check_air5_filter_status
  public :: filter_send,filter_receive,filter_comm,filter_local,filter_global,filter_offset,filter_periodic
  public :: filter_lower,filter_upper,filter_area,filter_width,filter_plane
  public :: filter_tr_floor,filter_v_floor
  real(real64), save :: filter_tr_floor(5),filter_v_floor(5)
  real(real64), allocatable, save :: filter_send(:,:,:,:),filter_receive(:,:,:,:)
  integer, save :: filter_comm=-1,filter_local(3),filter_global(3),filter_offset(3)
  integer, save :: filter_lower(3),filter_upper(3),filter_area,filter_width,filter_plane(2,3)
  logical, save :: filter_periodic(3)
#ifdef ASTR_BUILD_TESTING
  public :: air5_filter_test_active,air5_filter_test_begin,air5_filter_test_end
  integer, save :: filter_test_rank=-1
  logical, save :: filter_test_configured=.false.
  real(real64), allocatable, save :: filter_test_high(:,:,:,:),filter_test_carry(:,:,:,:)
#endif

contains
#ifdef ASTR_BUILD_TESTING
  logical function air5_filter_test_active()
    use mpi
    character(32) :: value
    integer :: status,nranks,ierr
    if(.not.filter_test_configured) then
      call get_environment_variable('ASTR_TEST_AIR5_FILTER_FAIL_RANK',value,status=status)
      if(status/=1) then
        if(status/=0) error stop 'invalid AIR5 filter failure probe rank'
        read(value,*,iostat=status) filter_test_rank
        call MPI_Comm_size(MPI_COMM_WORLD,nranks,ierr)
        if(status/=0.or.filter_test_rank<0.or.filter_test_rank>=nranks) &
          error stop 'invalid AIR5 filter failure probe rank'
      endif
      filter_test_configured=.true.
    endif
    air5_filter_test_active=filter_test_rank>=0
  end function

  subroutine air5_filter_test_begin(high,carry)
    real(real64), intent(in) :: high(:,:,:,:),carry(:,:,:,:)
    filter_test_high=high; filter_test_carry=carry
  end subroutine

  subroutine air5_filter_test_end(high,carry)
    use iso_fortran_env, only: int64,output_unit
    use mpi
    real(real64), intent(in) :: high(:,:,:,:),carry(:,:,:,:)
    integer :: rank,ierr,status
    logical :: unchanged
    unchanged=all(transfer(high,[0_int64],size(high))==transfer(filter_test_high,[0_int64],size(high))).and. &
      all(transfer(carry,[0_int64],size(carry))==transfer(filter_test_carry,[0_int64],size(carry)))
    call check_air5_filter_status(merge(0,1,unchanged),'failure probe mutated state before commit')
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    write(*,'(A,I0,A,L1)') 'AIR5_FILTER_TRANSACTION rank=',rank,' unchanged=',unchanged
    flush(output_unit)
    status=merge(3,0,rank==filter_test_rank)
    call check_air5_filter_status(status,'injected failure before commit')
  end subroutine
#endif

  subroutine check_air5_filter_status(status,phase)
    use mpi
    integer, intent(in) :: status
    character(*), intent(in) :: phase
    integer :: global_status,ierr,abort_error,rank
    call MPI_Allreduce(status,global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,abort_error)
    if(global_status==0) return
    call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
    if(rank==0) write(*,'(A,A,A,I0)') 'AIR5 conservative filter ',phase,' status=',global_status
    call MPI_Abort(MPI_COMM_WORLD,global_status,abort_error)
  end subroutine

  subroutine air5_filter_configuration(global_cells,offset,tr,v)
    use mpi
    use ieee_arithmetic, only: ieee_is_finite
    use commvar, only: im,jm,km,ia,ja,ka,hm,ndims,conschm,difschm
    use commarray, only: x
    use parallel, only: ig0,jg0,kg0
    integer,intent(out) :: global_cells(3),offset(3)
    real(real64),intent(out) :: tr(5),v(5)
    integer :: ierr,status,i,j,k,d,a(3),n
    integer :: local(3)
    real(real64) :: step(3),lowest(3),highest(3),expected,scale
    local=[im,jm,km]; global_cells=[ia,ja,ka]; offset=[ig0,jg0,kg0]
    status=0
    if(ndims/=3.or.hm<5.or.minval(local)<hm.or.minval(global_cells)<7.or. &
      trim(conschm)/='643e'.or.trim(difschm)/='643e') status=1
    call check_air5_filter_status(status,'grid/stencil contract')
    ! The face proof currently covers separable uniform Cartesian geometry only.
    do d=1,3
      a=0; a(d)=local(d)
      step(d)=(x(a(1),a(2),a(3),d)-x(0,0,0,d))/local(d)
      if(.not.ieee_is_finite(step(d)).or.step(d)<=0.0_real64) status=1
      do k=0,km
        do j=0,jm
          do i=0,im
            a=[i,j,k]; n=a(d)
            expected=x(0,0,0,d)+n*step(d)
            scale=max(abs(expected),abs(x(0,0,0,d)),abs(step(d)))
            if(.not.ieee_is_finite(x(i,j,k,d))) status=1
            if(abs(x(i,j,k,d)-expected)>128.0_real64*epsilon(scale)*scale) status=1
          enddo
        enddo
      enddo
    enddo
    call MPI_Allreduce(step,lowest,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) status=1
    call MPI_Allreduce(step,highest,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) status=1
    if(any(highest-lowest>128.0_real64*epsilon(1.0_real64)*highest)) status=1
    call check_air5_filter_status(status,'uniform Cartesian geometry')
    do d=1,5
      tr(d)=air5_formation_energy(d)+air5_temperature_min_k*air5_species_cv_tr(d)
      v(d)=air5_species_vibrational_energy(d,air5_temperature_min_k)
    enddo
  end subroutine air5_filter_configuration

  subroutine configure_air5_filter_exchange()
    use mpi
    use commvar, only: im,jm,km,hm,lihomo,ljhomo,lkhomo
    use parallel, only: mpileft,mpiright,mpidown,mpiup,mpiback,mpifront,mpirank
    integer :: ierr,d
    if(filter_comm/=-1) return
    call air5_filter_configuration(filter_global,filter_offset,filter_tr_floor,filter_v_floor)
    filter_local=[im,jm,km]
    filter_periodic=[lihomo,ljhomo,lkhomo]
    filter_lower=[mpileft,mpidown,mpiback]; filter_upper=[mpiright,mpiup,mpifront]
    do d=1,3
      if(.not.filter_periodic(d)) cycle
      if(filter_lower(d)==MPI_PROC_NULL) filter_lower(d)=mpirank
      if(filter_upper(d)==MPI_PROC_NULL) filter_upper(d)=mpirank
    enddo
    filter_plane(:,1)=[jm,km]; filter_plane(:,2)=[im,km]; filter_plane(:,3)=[im,jm]
    call MPI_Comm_dup(MPI_COMM_WORLD,filter_comm,ierr)
    call check_air5_filter_status(merge(0,1,ierr==MPI_SUCCESS),'communicator')
    filter_width=hm+1
    filter_area=maxval((filter_plane(1,:)+1)*(filter_plane(2,:)+1))
    allocate(filter_send(22,0:hm,0:filter_area-1,2),filter_receive(22,0:hm,0:filter_area-1,2))
    filter_send=0.0_real64; filter_receive=0.0_real64
  end subroutine

  subroutine exchange_air5_filter_strips(axis)
    use mpi
    integer, intent(in) :: axis
    integer :: ierr,status,count
    count=22*filter_width*product(filter_plane(:,axis)+1); status=0
    call MPI_Sendrecv(filter_send(1,0,0,1),count,MPI_DOUBLE_PRECISION,filter_lower(axis),10, &
      filter_receive(1,0,0,2),count,MPI_DOUBLE_PRECISION,filter_upper(axis),10,filter_comm,MPI_STATUS_IGNORE,ierr)
    if(ierr/=MPI_SUCCESS) status=1
    call MPI_Sendrecv(filter_send(1,0,0,2),count,MPI_DOUBLE_PRECISION,filter_upper(axis),11, &
      filter_receive(1,0,0,1),count,MPI_DOUBLE_PRECISION,filter_lower(axis),11,filter_comm,MPI_STATUS_IGNORE,ierr)
    if(ierr/=MPI_SUCCESS) status=1
    call check_air5_filter_status(status,'state strips')
  end subroutine

  subroutine exchange_air5_filter_faces(axis)
    use mpi
    integer, intent(in) :: axis
    integer :: ierr,status,area
    area=product(filter_plane(:,axis)+1)
    call MPI_Sendrecv(filter_send(:,0,0:area-1,2),22*area,MPI_DOUBLE_PRECISION,filter_upper(axis),12, &
      filter_receive(:,0,0:area-1,1),22*area,MPI_DOUBLE_PRECISION,filter_lower(axis),12, &
      filter_comm,MPI_STATUS_IGNORE,ierr)
    status=merge(0,1,ierr==MPI_SUCCESS)
    call check_air5_filter_status(status,'owned faces')
  end subroutine

  subroutine air5_filter_conservative()
    use mpi
    use commvar, only: im,jm,km,hm
    use commarray, only: q,qrhs
    use chemistry_compensation, only: air5_compensated,air5_carry,compensated_add
    use chemistry_filter_math, only: filter_state_magnitude,filter_pressure_represented_admissible
    use chemistry_filter_operator, only: filter_node,filter_high_face,face_bounds,thermal_limit,lower_admissible
    use chemistry_model, only: air5_close_species_flux
    real(real64) :: stencil(11,-4:5),stencil_c(11,-4:5),left(11),right(11),lh(11),lc(11),rh(11),rc(11)
    real(real64) :: lm(11),rm(11),high(11),candidate(11),flux(11),lower(5),upper(5),mass,ratio
    real(real64) :: tr(5),v(5),h,c,fr,fl
    real(real64) :: state(11),low(11),density,velocity(3),temperature,tv,pressure,y(5)
    integer :: axis,t1,t2,t,r,s,layer,side,a(3),b(3),status,failed,n,g,plane_size
    call configure_air5_filter_exchange()
    tr=filter_tr_floor; v=filter_v_floor
    do axis=1,3
      n=filter_local(axis); plane_size=filter_plane(1,axis)+1
#ifdef ASTR_BUILD_TESTING
      if(air5_filter_test_active()) then
        if(.not.air5_compensated) error stop 'filter failure probe requires compensation'
        call air5_filter_test_begin(q(0:im,0:jm,0:km,:),air5_carry)
      endif
#endif
      call pack_state()
      call exchange_air5_filter_strips(axis)
      failed=0
      do t2=0,filter_plane(2,axis)
        do t1=0,filter_plane(1,axis)
          t=t1+plane_size*t2
          do r=0,n
            call filter_node(axis,r,t1,t2,a)
            flux=0.0_real64
            g=filter_offset(axis)+r
            if(r<n.and.(filter_periodic(axis).or.(g>0.and.g<filter_global(axis)-1))) then
              stencil=0.0_real64; stencil_c=0.0_real64
              do layer=-4,5
                ! The factorized boundary never reads outside the free physical nodes.
                if(.not.filter_periodic(axis)) then
                  if(g+layer<1.or.g+layer>filter_global(axis)-1) cycle
                endif
                call get_state(r+layer,lh,lc)
                stencil(:,layer)=lh
                stencil_c(:,layer)=lc
              enddo
              call get_state(r,lh,lc); call get_state(r+1,rh,rc)
              left=lh; right=rh; lm=abs(lh); rm=abs(rh)
              if(air5_compensated) then
                call filter_state_magnitude(lh,lc,lm); call filter_state_magnitude(rh,rc,rm)
                left=lh-lc; right=rh-rc
              endif
              call filter_high_face(stencil,stencil_c,g,filter_global(axis),filter_periodic(axis),air5_compensated,high)
              call face_bounds(left,right,high,lower,upper,mass)
              candidate=high; candidate(1)=mass
              call air5_close_species_flux(high(6:10),lower,upper,mass,candidate(6:10),status)
              if(status==0) call thermal_limit(left,right,candidate,tr,v,flux,ratio,status,lm,rm,air5_compensated)
              if(status/=0.and.failed==0) then
                write(*,'(A,4I8,2L3)') 'AIR5_FILTER_FAILED_FACE axis/i/j/k, base admissible=',axis,a, &
                  lower_admissible(left,tr,v),lower_admissible(right,tr,v)
                write(*,'(A,11ES25.17)') 'left=',left
                write(*,'(A,11ES25.17)') 'right=',right
                write(*,'(A,11ES25.17)') 'high=',high
                write(*,'(A,11ES25.17)') 'candidate=',candidate
              endif
              failed=max(failed,status)
            endif
            qrhs(a(1),a(2),a(3),:)=flux
          enddo
          call filter_node(axis,n-1,t1,t2,a)
          filter_send(1:11,0,t,2)=qrhs(a(1),a(2),a(3),:)
        enddo
      enddo
      call check_air5_filter_status(failed,'face constraints before commit')
#ifdef ASTR_BUILD_TESTING
      if(air5_filter_test_active()) call air5_filter_test_end(q(0:im,0:jm,0:km,:),air5_carry)
#endif
      call exchange_air5_filter_faces(axis)
      do t2=0,filter_plane(2,axis)
        do t1=0,filter_plane(1,axis)
          t=t1+plane_size*t2
          do r=0,n
            if(r==n.and.filter_upper(axis)/=MPI_PROC_NULL) cycle
            g=filter_offset(axis)+r
            if(.not.filter_periodic(axis).and.(g==0.or.g==filter_global(axis))) cycle
            call filter_node(axis,r,t1,t2,a); call filter_node(axis,r-1,t1,t2,b)
            do s=1,11
              fr=qrhs(a(1),a(2),a(3),s); fl=0.0_real64
              if(r==0) then
                if(filter_lower(axis)/=MPI_PROC_NULL) fl=filter_receive(s,0,t,1)
              else
                fl=qrhs(b(1),b(2),b(3),s)
              endif
              if(fr==0.0_real64.and.fl==0.0_real64) cycle
              h=q(a(1),a(2),a(3),s)
              if(air5_compensated) then
                c=air5_carry(a(1),a(2),a(3),s)
                call compensated_add(h,c,fr); call compensated_add(h,c,-fl)
                air5_carry(a(1),a(2),a(3),s)=c
              else
                h=(h+fr)-fl
              endif
              q(a(1),a(2),a(3),s)=h
            enddo
          enddo
        enddo
      enddo
      ! Copy the unique right owner's node, including its low part; never average it.
      call pack_state()
      call exchange_air5_filter_strips(axis)
      if(filter_upper(axis)/=MPI_PROC_NULL) then
        do t2=0,filter_plane(2,axis)
          do t1=0,filter_plane(1,axis)
            t=t1+plane_size*t2; call filter_node(axis,n,t1,t2,a)
            q(a(1),a(2),a(3),:)=filter_receive(1:11,0,t,2)
            if(air5_compensated) air5_carry(a(1),a(2),a(3),:)=filter_receive(12:22,0,t,2)
          enddo
        enddo
      endif
      failed=0
      do t2=0,km
        do t1=0,jm
          do r=0,im
            state=q(r,t1,t2,:); low=0.0_real64
            if(air5_compensated) low=air5_carry(r,t1,t2,:)
            if(.not.filter_pressure_represented_admissible(state,low)) failed=3
            state=state-low
            call air5_conservative_to_primitive(state,density,velocity,temperature,y,tv,pressure,status)
            failed=max(failed,status)
          enddo
        enddo
      enddo
      call check_air5_filter_status(failed,'committed axis model domain')
    enddo
  contains
    subroutine pack_state()
      filter_send=0.0_real64
      do t2=0,filter_plane(2,axis)
        do t1=0,filter_plane(1,axis)
          t=t1+plane_size*t2
          do layer=0,hm
            do side=1,2
              r=layer
              if(side==2) r=n-hm+layer
              call filter_node(axis,r,t1,t2,a)
              filter_send(1:11,layer,t,side)=q(a(1),a(2),a(3),:)
              if(air5_compensated) filter_send(12:22,layer,t,side)=air5_carry(a(1),a(2),a(3),:)
            enddo
          enddo
        enddo
      enddo
    end subroutine
    subroutine get_state(index,h,c)
      integer, intent(in) :: index
      real(real64), intent(out) :: h(11),c(11)
      integer :: pos(3)
      if(index<0) then
        h=filter_receive(1:11,index+hm,t,1); c=filter_receive(12:22,index+hm,t,1)
      elseif(index>=n.and.filter_upper(axis)/=MPI_PROC_NULL) then
        h=filter_receive(1:11,index-n,t,2); c=filter_receive(12:22,index-n,t,2)
      else
        call filter_node(axis,index,t1,t2,pos)
        h=q(pos(1),pos(2),pos(3),:); c=0.0_real64
        if(air5_compensated) c=air5_carry(pos(1),pos(2),pos(3),:)
      endif
    end subroutine
  end subroutine air5_filter_conservative

  subroutine air5_characteristic_top_rhs()
    use mpi
    use commvar, only: im,jm,km,rkstep,deltat
    use commarray, only: q,x,jacob,qrhs
    use parallel, only: mpiup,mpileft
    use chemistry_characteristic, only: air5_top_normal_convection,air5_top_transport_rhs
    use chemistry_hbl_boundary, only: air5_dynamic_top,get_air5_top_target,get_air5_top_rate, &
      get_air5_top_reference_sound
    real(real64) :: target(11),relaxation_rate
    real(real64) :: local_q(11),inner_one(11),inner_two(11),gradient(11),normal(11),remaining(11),rhs(11)
    real(real64) :: density,velocity(3),temperature,tv,pressure,y(5),a,b,c
    real(real64) :: gas(5),cv(5),beta,sound,spacing
    integer :: i,k,s,first_i,status,failed,global_failed,ierr
    logical :: valid

    ! Assemble the convection baseline before the shared diffusion positivity budget.
    if(.not.air5_dynamic_top()) return
    relaxation_rate=get_air5_top_rate()
    failed=0
    do s=1,5
      gas(s)=air5_species_gas_constant(s)
      cv(s)=air5_species_cv_tr(s)
    enddo
    if(mpiup==MPI_PROC_NULL) then
      if(.not.allocated(top_normal_high_rhs)) allocate(top_normal_high_rhs(0:im,0:km,11))
      if(jm<2) failed=1
      first_i=0
      if(mpileft==MPI_PROC_NULL) first_i=1
      if(failed==0) then
        do k=0,km
          do i=first_i,im
            local_q=q(i,jm,k,:)
            call air5_conservative_to_primitive(local_q,density,velocity,temperature,y,tv,pressure,status)
            if(status/=chemistry_status_ok) then
              failed=1
              exit
            endif
            beta=sum(y*gas)/sum(y*cv)
            sound=sqrt((1.0_real64+beta)*pressure/density)
            gradient(1)=0.5_real64*beta*sum(velocity*velocity)
            gradient(2:4)=-beta*velocity
            gradient(5)=beta
            gradient(6:10)=(gas-beta*cv)*temperature-beta*air5_formation_energy
            gradient(11)=-beta
            spacing=x(i,jm,k,2)-x(i,jm-1,k,2)
            inner_one=q(i,jm-1,k,:)
            inner_two=q(i,jm-2,k,:)
            call air5_top_normal_convection(local_q,inner_one,inner_two, &
              spacing,pressure,gradient,normal,valid)
            if(.not.valid) then
              failed=1
              exit
            endif
            remaining=0.0_real64
            if(.not.(jacob(i,jm,k)>0.0_real64)) then
              failed=1
              exit
            endif
            remaining=remaining/jacob(i,jm,k)
            call get_air5_top_target(x(i,jm,k,1),target,status)
            if(status/=chemistry_status_ok) then
              failed=1
              exit
            endif
            call air5_top_transport_rhs(local_q,target,pressure,sound,gradient,normal, &
              remaining,relaxation_rate,rhs,valid,get_air5_top_reference_sound())
            if(.not.valid) then
              failed=1
              exit
            endif
            top_normal_high_rhs(i,k,:)=jacob(i,jm,k)*rhs
            call air5_top_normal_convection(local_q,inner_one,inner_two, &
              spacing,pressure,gradient,normal,valid,.true.)
            if(.not.valid) then
              failed=1
              exit
            endif
            call air5_top_transport_rhs(local_q,target,pressure,sound,gradient,normal, &
              remaining,relaxation_rate,rhs,valid,get_air5_top_reference_sound())
            if(.not.valid) then
              failed=1
              exit
            endif
            qrhs(i,jm,k,:)=jacob(i,jm,k)*rhs
            if(.not.all(abs(qrhs(i,jm,k,:))<=huge(1.0_real64))) then
              failed=1
              exit
            endif
          enddo
          if(failed/=0) exit
        enddo
      endif
      if(failed/=0) write(*,'(A)') 'AIR5 characteristic top RHS failed before update'
    endif
    call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS.or.global_failed/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    select case(rkstep)
    case(1); a=1.0_real64; b=0.0_real64; c=1.0_real64
    case(2); a=0.75_real64; b=0.25_real64; c=0.25_real64
    case(3); a=1.0_real64/3.0_real64; b=2.0_real64/3.0_real64; c=b
    case default; error stop 'invalid characteristic top RK stage'
    end select
    call air5_limit_symmetric_convection(a,b,c*deltat,.true.)
  end subroutine air5_characteristic_top_rhs

  subroutine configure_air5_vibrational_floor()
    integer :: species

    if(vibrational_floor_configured) return
    do species=1,air5_num_species
      vibrational_floor_energy(species)= &
        air5_species_vibrational_energy(species,air5_temperature_min_k)
    enddo
    vibrational_floor_configured=.true.
  end subroutine configure_air5_vibrational_floor

  real(real64) function air5_vibrational_excess(ev,rho_species)
    real(real64), intent(in) :: ev,rho_species(air5_num_species)

    air5_vibrational_excess=ev-dot_product(vibrational_floor_energy,rho_species)
  end function air5_vibrational_excess

  pure real(real64) function air5_translational_margin(state)
    real(real64), intent(in) :: state(air5_num_conservative)
    real(real64) :: thermal_energy
    integer :: species,component

    if(state(air5_idx_density)<=0.0_real64) then
      air5_translational_margin=-huge(1.0_real64)
      return
    endif
    thermal_energy=state(air5_idx_total_energy)-state(air5_idx_ev)
    do species=1,air5_num_species
      component=air5_idx_species_first+species-1
      thermal_energy=thermal_energy-state(component)*(air5_formation_energy(species)+ &
        air5_temperature_min_k*air5_species_cv_tr(species))
    enddo
    air5_translational_margin=thermal_energy- &
      sum(state(air5_idx_momentum_first:air5_idx_momentum_first+2)**2)/ &
      (2.0_real64*state(air5_idx_density))
  end function air5_translational_margin

  logical function air5_state_is_admissible(state)
    real(real64), intent(in) :: state(air5_num_conservative)
    real(real64) :: rho_species(air5_num_species)

    rho_species=state(air5_idx_species_first:air5_idx_species_last)
    air5_state_is_admissible=state(air5_idx_density)>0.0_real64 .and. &
      minval(rho_species)>=0.0_real64 .and. &
      air5_vibrational_excess(state(air5_idx_ev),rho_species)>=0.0_real64 .and. &
      air5_translational_margin(state)>=0.0_real64
  end function air5_state_is_admissible

  integer function air5_state_constraint_mask(state,species_mask)
    real(real64), intent(in) :: state(air5_num_conservative)
    real(real64) :: rho_species(air5_num_species)
    integer, intent(out) :: species_mask
    integer :: species

    rho_species=state(air5_idx_species_first:air5_idx_species_last)
    air5_state_constraint_mask=0
    species_mask=0
    do species=1,air5_num_species
      if(rho_species(species)<0.0_real64) species_mask=ibset(species_mask,species-1)
    enddo
    if(species_mask/=0) air5_state_constraint_mask=ibset( &
      air5_state_constraint_mask,air5_limiter_constraint_species-1)
    if(air5_vibrational_excess(state(air5_idx_ev),rho_species)<0.0_real64) &
      air5_state_constraint_mask=ibset(air5_state_constraint_mask, &
        air5_limiter_constraint_vibrational-1)
    if(state(air5_idx_density)<=0.0_real64) air5_state_constraint_mask= &
      ibset(air5_state_constraint_mask,air5_limiter_constraint_density-1)
    if(air5_translational_margin(state)<0.0_real64) air5_state_constraint_mask= &
      ibset(air5_state_constraint_mask,air5_limiter_constraint_translational-1)
  end function air5_state_constraint_mask

  logical function air5_face_state_is_admissible(state,species_budget)
    real(real64), intent(in) :: state(air5_num_conservative)
    logical, intent(in) :: species_budget

    if(species_budget) then
      ! Species positivity is already enforced by the summed negative-face budget.
      air5_face_state_is_admissible=state(air5_idx_density)>0.0_real64 .and. &
        air5_vibrational_excess(state(air5_idx_ev), &
          state(air5_idx_species_first:air5_idx_species_last))>=0.0_real64 .and. &
        air5_translational_margin(state)>=0.0_real64
    else
      air5_face_state_is_admissible=air5_state_is_admissible(state)
    endif
  end function air5_face_state_is_admissible

  real(real64) function air5_admissible_face_ratio(low_state,face_correction, &
      collect_diagnostics,constraint_mask,species_mask,species_budget)
    real(real64), intent(in) :: low_state(air5_num_conservative)
    real(real64), intent(in) :: face_correction(air5_num_conservative)
    logical, intent(in) :: collect_diagnostics
    logical, intent(in), optional :: species_budget
    integer, intent(out) :: constraint_mask,species_mask
    real(real64) :: lower,upper,middle
    real(real64) :: trial_state(air5_num_conservative)
    integer :: iteration
    logical :: use_species_budget

    use_species_budget=.false.
    if(present(species_budget)) use_species_budget=species_budget
    trial_state=low_state+6.0_real64*face_correction
    if(air5_face_state_is_admissible(trial_state,use_species_budget)) then
      air5_admissible_face_ratio=1.0_real64
      constraint_mask=0
      species_mask=0
      return
    endif
    lower=0.0_real64
    upper=1.0_real64
    do iteration=1,air5_ratio_bisection_iterations
      middle=0.5_real64*(lower+upper)
      trial_state=low_state+6.0_real64*middle*face_correction
      if(air5_face_state_is_admissible(trial_state,use_species_budget)) then
        lower=middle
      else
        upper=middle
      endif
    enddo
    air5_admissible_face_ratio=air5_interior_ratio(lower)
    constraint_mask=0
    species_mask=0
    if(collect_diagnostics) then
      trial_state=low_state+6.0_real64*upper*face_correction
      constraint_mask=air5_state_constraint_mask(trial_state,species_mask)
      if(use_species_budget) then
        constraint_mask=ibclr(constraint_mask,air5_limiter_constraint_species-1)
        species_mask=0
      endif
    endif
  end function air5_admissible_face_ratio

  subroutine air5_compensation_filter_state(swap)
    use commvar, only: im,jm,km
    use commarray, only: q
    use chemistry_compensation, only: air5_compensated,air5_carry,compensated_normalize
    logical, intent(in) :: swap
    integer :: i,j,k,m
    real(real64) :: saved
    if(.not.air5_compensated) return
    ! No boundary or EOS calls while q temporarily holds signed carry data.
    if(swap) then
      do m=1,11
        do k=0,km
          do j=0,jm
            do i=0,im
              saved=q(i,j,k,m)
              q(i,j,k,m)=air5_carry(i,j,k,m)
              air5_carry(i,j,k,m)=saved
            enddo
          enddo
        enddo
      enddo
    else
      call compensated_normalize(q(0:im,0:jm,0:km,:),air5_carry)
    endif
  end subroutine

  subroutine air5_save_filter_species_base()
    use commvar, only: im,jm,km
    use commarray, only: q,qrhs

    qrhs(0:im,0:jm,0:km,air5_idx_density)= &
      q(0:im,0:jm,0:km,air5_idx_density)
    qrhs(0:im,0:jm,0:km,air5_idx_species_first:air5_idx_species_last)= &
      q(0:im,0:jm,0:km,air5_idx_species_first:air5_idx_species_last)
  end subroutine air5_save_filter_species_base

  subroutine air5_limit_filtered_state()
    use commvar, only: im,jm,km
    use commarray, only: q,qrhs
    use chemistry_compensation, only: air5_compensated,air5_carry,compensated_filter_projection
    use ieee_arithmetic, only: ieee_is_finite
    real(real64) :: state(air5_num_conservative)
    real(real64) :: base_species(air5_num_species)
    real(real64) :: rho_species(air5_num_species)
    real(real64) :: theta
    logical :: limited
    integer :: i,j,k,status,closure(1)

    call configure_air5_vibrational_floor()
    do k=0,km
      do j=0,jm
        do i=0,im
          base_species=qrhs(i,j,k,air5_idx_species_first:air5_idx_species_last)
          rho_species=q(i,j,k,air5_idx_species_first:air5_idx_species_last)
          call air5_limit_filter_species(qrhs(i,j,k,air5_idx_density),base_species, &
            q(i,j,k,air5_idx_density),rho_species,limited,theta,status)
          if(status/=chemistry_status_ok) then
            write(*,'(a,3(1x,i0),3(1x,es24.16))') &
              'air5 explicit-filter species repair failed at',i,j,k, &
              minval(rho_species),sum(rho_species),q(i,j,k,air5_idx_density)
            error stop 'air5 parameter-free explicit-filter species limiter failed'
          endif
          if(air5_compensated) then
            closure=maxloc(base_species)
            call compensated_filter_projection(q(i,j,k,:),air5_carry(i,j,k,:),rho_species,closure(1))
            if(.not.all(ieee_is_finite(air5_carry(i,j,k,:)))) &
              error stop 'air5 filtered compensation is not finite'
            if(any(q(i,j,k,air5_idx_species_first:air5_idx_species_last)< &
                   air5_carry(i,j,k,air5_idx_species_first:air5_idx_species_last))) &
              error stop 'air5 filtered represented species is negative'
            state=q(i,j,k,:)-air5_carry(i,j,k,:)
          else
            q(i,j,k,air5_idx_species_first:air5_idx_species_last)=rho_species
            state=q(i,j,k,1:air5_num_conservative)
          endif
          if(.not.air5_state_is_admissible(state)) then
            write(*,'(a,3(1x,i0))') &
              'air5 explicit-filter thermodynamic state failed at',i,j,k
            error stop 'air5 explicit-filter state is not admissible'
          endif
        enddo
      enddo
    enddo
  end subroutine air5_limit_filtered_state

  pure real(real64) function air5_minmod2(first,second)
    real(real64), intent(in) :: first,second

    if(first>0.0_real64 .and. second>0.0_real64) then
      air5_minmod2=min(abs(first),abs(second))
    elseif(first<0.0_real64 .and. second<0.0_real64) then
      air5_minmod2=-min(abs(first),abs(second))
    else
      air5_minmod2=0.0_real64
    endif
  end function air5_minmod2

  pure real(real64) function air5_minmod4(first,second,third,fourth)
    real(real64), intent(in) :: first,second,third,fourth

    if(first>0.0_real64 .and. second>0.0_real64 .and. &
       third>0.0_real64 .and. fourth>0.0_real64) then
      air5_minmod4=min(abs(first),abs(second),abs(third),abs(fourth))
    elseif(first<0.0_real64 .and. second<0.0_real64 .and. &
           third<0.0_real64 .and. fourth<0.0_real64) then
      air5_minmod4=-min(abs(first),abs(second),abs(third),abs(fourth))
    else
      air5_minmod4=0.0_real64
    endif
  end function air5_minmod4

  pure real(real64) function air5_suw3(values)
    real(real64), intent(in) :: values(3)

    air5_suw3=(-values(1)+5.0_real64*values(2)+2.0_real64*values(3))/6.0_real64
  end function air5_suw3

  pure real(real64) function air5_mp5(values)
    real(real64), intent(in) :: values(5)
    real(real64) :: linear,mp,upper_limit,average,median,large_curvature
    real(real64) :: lower,upper,dm1,d0,d1,dhm1,dh0

    linear=(2.0_real64*values(1)-13.0_real64*values(2)+ &
      47.0_real64*values(3)+27.0_real64*values(4)-3.0_real64*values(5))/60.0_real64
    mp=values(3)+air5_minmod2(values(4)-values(3), &
      4.0_real64*(values(3)-values(2)))
    ! A scale-independent interval also avoids underflow in a product test.
    if(linear>=min(values(3),mp) .and. linear<=max(values(3),mp)) then
      air5_mp5=linear
      return
    endif
    dm1=values(1)-2.0_real64*values(2)+values(3)
    d0=values(2)-2.0_real64*values(3)+values(4)
    d1=values(3)-2.0_real64*values(4)+values(5)
    dhm1=air5_minmod4(4.0_real64*dm1-d0,4.0_real64*d0-dm1,dm1,d0)
    dh0=air5_minmod4(4.0_real64*d0-d1,4.0_real64*d1-d0,d0,d1)
    upper_limit=values(3)+4.0_real64*(values(3)-values(2))
    average=0.5_real64*(values(3)+values(4))
    median=average-0.5_real64*dh0
    large_curvature=values(3)+0.5_real64*(values(3)-values(2))+ &
      (4.0_real64/3.0_real64)*dhm1
    lower=max(min(values(3),values(4),median), &
      min(values(3),upper_limit,large_curvature))
    upper=min(max(values(3),values(4),median), &
      max(values(3),upper_limit,large_curvature))
    air5_mp5=linear+air5_minmod2(lower-linear,upper-linear)
  end function air5_mp5

  pure real(real64) function air5_mp7(values)
    real(real64), intent(in) :: values(7)
    real(real64) :: linear,mp,upper_limit,average,median,large_curvature
    real(real64) :: lower,upper,dm1,d0,d1,dhm1,dh0

    linear=(-3.0_real64*values(1)+25.0_real64*values(2)- &
      101.0_real64*values(3)+319.0_real64*values(4)+ &
      214.0_real64*values(5)-38.0_real64*values(6)+ &
      4.0_real64*values(7))/420.0_real64
    mp=values(4)+air5_minmod2(values(5)-values(4), &
      4.0_real64*(values(4)-values(3)))
    ! A scale-independent interval also avoids underflow in a product test.
    if(linear>=min(values(4),mp) .and. linear<=max(values(4),mp)) then
      air5_mp7=linear
      return
    endif
    dm1=values(2)-2.0_real64*values(3)+values(4)
    d0=values(3)-2.0_real64*values(4)+values(5)
    d1=values(4)-2.0_real64*values(5)+values(6)
    dhm1=air5_minmod4(4.0_real64*dm1-d0,4.0_real64*d0-dm1,dm1,d0)
    dh0=air5_minmod4(4.0_real64*d0-d1,4.0_real64*d1-d0,d0,d1)
    upper_limit=values(4)+4.0_real64*(values(4)-values(3))
    average=0.5_real64*(values(4)+values(5))
    median=average-0.5_real64*dh0
    large_curvature=values(4)+0.5_real64*(values(4)-values(3))+ &
      (4.0_real64/3.0_real64)*dhm1
    lower=max(min(values(4),values(5),median), &
      min(values(4),upper_limit,large_curvature))
    upper=min(max(values(4),values(5),median), &
      max(values(4),upper_limit,large_curvature))
    air5_mp7=linear+air5_minmod2(lower-linear,upper-linear)
  end function air5_mp7

  real(real64) function air5_frozen_spectral_radius(i,j,k,direction,index)
    use commarray, only: rho,vel,prs,spc,dxi
    integer, intent(in) :: i,j,k,direction,index
    integer :: ii,jj,kk,species
    real(real64) :: mixture_r,mixture_cv,gamma_tr,metric_norm,normal_velocity

    ii=i; jj=j; kk=k
    select case(direction)
    case(1); ii=index
    case(2); jj=index
    case(3); kk=index
    case default; error stop 'invalid air5 spectral-radius direction'
    end select
    if(rho(ii,jj,kk)<=0.0_real64 .or. prs(ii,jj,kk)<=0.0_real64) &
      error stop 'air5 LLF spectral radius requires positive density and pressure'
    mixture_r=0.0_real64
    mixture_cv=0.0_real64
    do species=1,air5_num_species
      mixture_r=mixture_r+spc(ii,jj,kk,species)*air5_species_gas_constant(species)
      mixture_cv=mixture_cv+spc(ii,jj,kk,species)*air5_species_cv_tr(species)
    enddo
    if(mixture_r<=0.0_real64 .or. mixture_cv<=0.0_real64) &
      error stop 'air5 LLF spectral radius requires a valid frozen mixture'
    gamma_tr=1.0_real64+mixture_r/mixture_cv
    metric_norm=sqrt(sum(dxi(ii,jj,kk,direction,:)**2))
    normal_velocity=sum(dxi(ii,jj,kk,direction,:)*vel(ii,jj,kk,:))
    air5_frozen_spectral_radius=abs(normal_velocity)+ &
      sqrt(gamma_tr*prs(ii,jj,kk)/rho(ii,jj,kk))*metric_norm
  end function air5_frozen_spectral_radius

  subroutine air5_llf_split_flux(i,j,k,direction,index,alpha,fplus,fminus)
    use commarray, only: q,jacob
    integer, intent(in) :: i,j,k,direction,index
    real(real64), intent(in) :: alpha
    real(real64), intent(out) :: fplus(air5_num_conservative)
    real(real64), intent(out) :: fminus(air5_num_conservative)
    real(real64) :: flux(air5_num_conservative),state(air5_num_conservative)
    real(real64) :: metric_jacobian
    integer :: ii,jj,kk

    ii=i; jj=j; kk=k
    select case(direction)
    case(1); ii=index
    case(2); jj=index
    case(3); kk=index
    end select
    call air5_projected_convective_flux(ii,jj,kk,direction,flux)
    state=q(ii,jj,kk,1:air5_num_conservative)
    metric_jacobian=jacob(ii,jj,kk)
    fplus=0.5_real64*(flux+alpha*metric_jacobian*state)
    fminus=0.5_real64*(flux-alpha*metric_jacobian*state)
  end subroutine air5_llf_split_flux

  logical function air5_shock_interface_active(i,j,k,direction,face,dim,ntype)
    use commarray, only: lshock
    integer, intent(in) :: i,j,k,direction,face,dim,ntype

    air5_shock_interface_active=.false.
    if(.not.allocated(lshock)) return
    select case(direction)
    case(1)
      if(face<0 .or. (face==0 .and. (ntype==2 .or. ntype==3))) then
        air5_shock_interface_active=lshock(0,j,k)
      elseif(face>=dim .or. (face==dim-1 .and. (ntype==1 .or. ntype==3))) then
        air5_shock_interface_active=lshock(dim,j,k)
      else
        air5_shock_interface_active=lshock(face,j,k) .or. lshock(face+1,j,k)
      endif
    case(2)
      if(face<0 .or. (face==0 .and. (ntype==2 .or. ntype==3))) then
        air5_shock_interface_active=lshock(i,0,k)
      elseif(face>=dim .or. (face==dim-1 .and. (ntype==1 .or. ntype==3))) then
        air5_shock_interface_active=lshock(i,dim,k)
      else
        air5_shock_interface_active=lshock(i,face,k) .or. lshock(i,face+1,k)
      endif
    case(3)
      if(face<0 .or. (face==0 .and. (ntype==2 .or. ntype==3))) then
        air5_shock_interface_active=lshock(i,j,0)
      elseif(face>=dim .or. (face==dim-1 .and. (ntype==1 .or. ntype==3))) then
        air5_shock_interface_active=lshock(i,j,dim)
      else
        air5_shock_interface_active=lshock(i,j,face) .or. lshock(i,j,face+1)
      endif
    end select
  end function air5_shock_interface_active

  subroutine air5_projected_convective_flux(i,j,k,direction,f)
    use commarray, only: q,vel,prs,dxi,jacob
    integer, intent(in) :: i,j,k,direction
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: normal_velocity,metric_jacobian
    integer :: component

    normal_velocity=sum(dxi(i,j,k,direction,:)*vel(i,j,k,:))
    metric_jacobian=jacob(i,j,k)
    f(air5_idx_density)=metric_jacobian*q(i,j,k,air5_idx_density)*normal_velocity
    do component=air5_idx_momentum_first,air5_idx_momentum_first+2
      f(component)=metric_jacobian*(q(i,j,k,component)*normal_velocity+ &
        dxi(i,j,k,direction,component-air5_idx_momentum_first+1)*prs(i,j,k))
    enddo
    f(air5_idx_total_energy)=metric_jacobian* &
      (q(i,j,k,air5_idx_total_energy)+prs(i,j,k))*normal_velocity
    do component=air5_idx_species_first,air5_idx_species_last
      f(component)=metric_jacobian*q(i,j,k,component)*normal_velocity
    enddo
    f(air5_idx_ev)=metric_jacobian*q(i,j,k,air5_idx_ev)*normal_velocity
  end subroutine air5_projected_convective_flux

  subroutine air5_projected_convective_line_flux(i,j,k,direction,index,f)
    integer, intent(in) :: i,j,k,direction,index
    real(real64), intent(out) :: f(air5_num_conservative)

    select case(direction)
    case(1)
      call air5_projected_convective_flux(index,j,k,direction,f)
    case(2)
      call air5_projected_convective_flux(i,index,k,direction,f)
    case(3)
      call air5_projected_convective_flux(i,j,index,direction,f)
    case default
      error stop 'invalid air5 convection direction'
    end select
  end subroutine air5_projected_convective_line_flux

  subroutine air5_centered_convective_face_flux(i,j,k,direction,face,f)
    integer, intent(in) :: i,j,k,direction,face
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fm2(air5_num_conservative),fm1(air5_num_conservative)
    real(real64) :: f0(air5_num_conservative),fp1(air5_num_conservative)
    real(real64) :: fp2(air5_num_conservative),fp3(air5_num_conservative)

    call air5_projected_convective_line_flux(i,j,k,direction,face-2,fm2)
    call air5_projected_convective_line_flux(i,j,k,direction,face-1,fm1)
    call air5_projected_convective_line_flux(i,j,k,direction,face,f0)
    call air5_projected_convective_line_flux(i,j,k,direction,face+1,fp1)
    call air5_projected_convective_line_flux(i,j,k,direction,face+2,fp2)
    call air5_projected_convective_line_flux(i,j,k,direction,face+3,fp3)
    f=(37.0_real64*num1d60)*(f0+fp1)-(2.0_real64/15.0_real64)*(fm1+fp2)+ &
      num1d60*(fm2+fp3)
  end subroutine air5_centered_convective_face_flux

  subroutine air5_shock_convective_face_flux(i,j,k,direction,face,dim,ntype,f)
    integer, intent(in) :: i,j,k,direction,face,dim,ntype
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fplus(air5_num_conservative,7)
    real(real64) :: fminus(air5_num_conservative,7)
    real(real64) :: unused(air5_num_conservative)
    real(real64) :: alpha
    integer :: order,first_node,last_node,node,n,component

    order=7
    if((ntype==1 .or. ntype==4) .and. face==0) then
      order=1
    elseif((ntype==1 .or. ntype==4) .and. face==1) then
      order=3
    elseif((ntype==1 .or. ntype==4) .and. face==2) then
      order=5
    elseif((ntype==2 .or. ntype==4) .and. face==dim-1) then
      order=1
    elseif((ntype==2 .or. ntype==4) .and. face==dim-2) then
      order=3
    elseif((ntype==2 .or. ntype==4) .and. face==dim-3) then
      order=5
    endif

    select case(order)
    case(1); first_node=face;   last_node=face+1
    case(3); first_node=face-1; last_node=face+2
    case(5); first_node=face-2; last_node=face+3
    case default; first_node=face-3; last_node=face+4
    end select
    alpha=0.0_real64
    do node=first_node,last_node
      alpha=max(alpha,air5_frozen_spectral_radius(i,j,k,direction,node))
    enddo
    if(alpha<=0.0_real64) error stop 'air5 LLF interface has non-positive spectral radius'

    if(order==1) then
      call air5_llf_split_flux(i,j,k,direction,face,alpha,fplus(:,1),unused)
      call air5_llf_split_flux(i,j,k,direction,face+1,alpha,unused,fminus(:,1))
      f=fplus(:,1)+fminus(:,1)
    else
      do n=1,order
        select case(order)
        case(3)
          call air5_llf_split_flux(i,j,k,direction,face+n-2,alpha, &
            fplus(:,n),unused)
          call air5_llf_split_flux(i,j,k,direction,face+3-n,alpha, &
            unused,fminus(:,n))
        case(5)
          call air5_llf_split_flux(i,j,k,direction,face+n-3,alpha, &
            fplus(:,n),unused)
          call air5_llf_split_flux(i,j,k,direction,face+4-n,alpha, &
            unused,fminus(:,n))
        case default
          call air5_llf_split_flux(i,j,k,direction,face+n-4,alpha, &
            fplus(:,n),unused)
          call air5_llf_split_flux(i,j,k,direction,face+5-n,alpha, &
            unused,fminus(:,n))
        end select
      enddo
      do component=1,air5_num_conservative
        select case(order)
        case(3)
          f(component)=air5_suw3(fplus(component,1:3))+ &
            air5_suw3(fminus(component,1:3))
        case(5)
          f(component)=air5_mp5(fplus(component,1:5))+ &
            air5_mp5(fminus(component,1:5))
        case default
          f(component)=air5_mp7(fplus(component,1:7))+ &
            air5_mp7(fminus(component,1:7))
        end select
      enddo
    endif
    if(.not.air5_symmetric_species_convection()) f(air5_idx_species_first)=f(air5_idx_density)- &
      sum(f(air5_idx_species_first+1:air5_idx_species_last))
  end subroutine air5_shock_convective_face_flux

  subroutine air5_high_order_convective_face_flux(i,j,k,direction,face,dim,ntype,f)
    integer, intent(in) :: i,j,k,direction,face,dim,ntype
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fn(0:5,air5_num_conservative)
    real(real64) :: anchor(air5_num_conservative),d0(air5_num_conservative)
    real(real64) :: d1(air5_num_conservative),d2(air5_num_conservative)
    integer :: offset

    if(dim<5) error stop 'air5 convection face reconstruction requires at least six points'
    if((ntype==1 .or. ntype==4) .and. face<=1) then
      do offset=0,5
        call air5_projected_convective_line_flux(i,j,k,direction,offset,fn(offset,:))
      enddo
      anchor=(37.0_real64*num1d60)*(fn(2,:)+fn(3,:))- &
        (2.0_real64/15.0_real64)*(fn(1,:)+fn(4,:))+num1d60*(fn(0,:)+fn(5,:))
      d0=-0.5_real64*fn(2,:)+2.0_real64*fn(1,:)-1.5_real64*fn(0,:)
      d1=0.5_real64*(fn(2,:)-fn(0,:))
      d2=num2d3*(fn(3,:)-fn(1,:))-num1d12*(fn(4,:)-fn(0,:))
      select case(face)
      case(1);  f=anchor-d2
      case(0);  f=anchor-d2-d1
      case(-1); f=anchor-d2-d1-d0
      case default; error stop 'invalid lower air5 convection face'
      end select
    elseif((ntype==2 .or. ntype==4) .and. face>=dim-2) then
      do offset=0,5
        call air5_projected_convective_line_flux(i,j,k,direction,dim-5+offset,fn(offset,:))
      enddo
      anchor=(37.0_real64*num1d60)*(fn(2,:)+fn(3,:))- &
        (2.0_real64/15.0_real64)*(fn(1,:)+fn(4,:))+num1d60*(fn(0,:)+fn(5,:))
      d0=num2d3*(fn(4,:)-fn(2,:))-num1d12*(fn(5,:)-fn(1,:))
      d1=0.5_real64*(fn(5,:)-fn(3,:))
      d2=0.5_real64*fn(3,:)-2.0_real64*fn(4,:)+1.5_real64*fn(5,:)
      select case(face-(dim-3))
      case(1); f=anchor+d0
      case(2); f=anchor+d0+d1
      case(3); f=anchor+d0+d1+d2
      case default; error stop 'invalid upper air5 convection face'
      end select
    else
      call air5_centered_convective_face_flux(i,j,k,direction,face,f)
    endif
    if(.not.air5_symmetric_species_convection()) f(air5_idx_species_first)=f(air5_idx_density)- &
      sum(f(air5_idx_species_first+1:air5_idx_species_last))
  end subroutine air5_high_order_convective_face_flux

  subroutine air5_selective_convective_face_flux(i,j,k,direction,face,dim,ntype,f)
    use chemistry_flow_runtime, only: air5_shock_capturing_enabled
    integer, intent(in) :: i,j,k,direction,face,dim,ntype
    real(real64), intent(out) :: f(air5_num_conservative)

    if(air5_shock_capturing_enabled() .and. &
       air5_shock_interface_active(i,j,k,direction,face,dim,ntype)) then
      call air5_shock_convective_face_flux(i,j,k,direction,face,dim,ntype,f)
    else
      call air5_high_order_convective_face_flux(i,j,k,direction,face,dim,ntype,f)
    endif
  end subroutine air5_selective_convective_face_flux

  subroutine air5_convection_rhs()
    use commvar, only: im,jm,km,hm,npdci,npdcj,npdck,is,ie,js,je,ks,ke
    use commarray, only: qrhs
    use chemistry_flow_runtime, only: air5_shock_capturing_enabled
    real(real64) :: left_flux(air5_num_conservative)
    real(real64) :: right_flux(air5_num_conservative)
    integer :: dims(3),ntypes(3),i,j,k,direction,index

    if(.not.air5_shock_capturing_enabled()) &
      error stop 'air5 selective convection called while shock capturing is disabled'
    if(hm<4) error stop 'air5 shock capturing requires hm>=4'
    dims=[im,jm,km]
    ntypes=[npdci,npdcj,npdck]
    do k=ks,ke
      do j=js,je
        do i=is,ie
          do direction=1,3
            select case(direction)
            case(1); index=i
            case(2); index=j
            case(3); index=k
            end select
            call air5_selective_convective_face_flux(i,j,k,direction,index-1, &
              dims(direction),ntypes(direction),left_flux)
            call air5_selective_convective_face_flux(i,j,k,direction,index, &
              dims(direction),ntypes(direction),right_flux)
            qrhs(i,j,k,1:air5_num_conservative)= &
              qrhs(i,j,k,1:air5_num_conservative)+right_flux-left_flux
          enddo
        enddo
      enddo
    enddo
  end subroutine air5_convection_rhs

  subroutine air5_low_order_convective_face_flux(i,j,k,direction,face,f)
    integer, intent(in) :: i,j,k,direction,face
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fplus(air5_num_conservative),fminus(air5_num_conservative)
    real(real64) :: unused(air5_num_conservative),alpha

    alpha=max(air5_frozen_spectral_radius(i,j,k,direction,face), &
      air5_frozen_spectral_radius(i,j,k,direction,face+1))
    if(alpha<=0.0_real64) error stop 'air5 low-order LLF face has non-positive spectral radius'
    call air5_llf_split_flux(i,j,k,direction,face,alpha,fplus,unused)
    call air5_llf_split_flux(i,j,k,direction,face+1,alpha,unused,fminus)
    f=fplus+fminus
    if(.not.air5_symmetric_species_convection()) f(air5_idx_species_first)=f(air5_idx_density)- &
      sum(f(air5_idx_species_first+1:air5_idx_species_last))
  end subroutine air5_low_order_convective_face_flux

  subroutine air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left, &
      high_right,low_left,low_right,top_only)
    integer, intent(in) :: i,j,k,dims(3),ntypes(3)
    real(real64), intent(out) :: high_left(3,air5_num_conservative)
    real(real64), intent(out) :: high_right(3,air5_num_conservative)
    real(real64), intent(out) :: low_left(3,air5_num_conservative)
    real(real64), intent(out) :: low_right(3,air5_num_conservative)
    logical, intent(in), optional :: top_only
    integer :: direction,index
    logical :: top

    top=.false.
    if(present(top_only)) top=top_only
    high_left=0.0_real64; high_right=0.0_real64
    low_left=0.0_real64; low_right=0.0_real64

    do direction=1,3
      if(top.and.direction==2) cycle
      select case(direction)
      case(1); index=i
      case(2); index=j
      case(3); index=k
      end select
      call air5_selective_convective_face_flux(i,j,k,direction,index-1, &
        dims(direction),ntypes(direction),high_left(direction,:))
      call air5_selective_convective_face_flux(i,j,k,direction,index, &
        dims(direction),ntypes(direction),high_right(direction,:))
      call air5_low_order_convective_face_flux(i,j,k,direction,index-1, &
        low_left(direction,:))
      if(top.and.direction==1.and.index==dims(1).and.(ntypes(1)==2.or.ntypes(1)==4)) then
        ! The exterior face has no ghost-cell metric contract or external RK budget.
        call air5_projected_convective_flux(i,j,k,direction,low_right(direction,:))
      else
        call air5_low_order_convective_face_flux(i,j,k,direction,index,low_right(direction,:))
      endif
    enddo
  end subroutine air5_full_state_node_face_fluxes

  subroutine air5_consistent_convective_face(high,low,theta,phase)
    real(real64), intent(inout) :: high(air5_num_conservative),low(air5_num_conservative)
    real(real64), intent(in) :: theta
    integer, intent(in) :: phase

    if(phase==1) then
      ! The fluid correction leaves the four independent species at their LF flux.
      high(air5_idx_species_first:air5_idx_species_last)= &
        low(air5_idx_species_first:air5_idx_species_last)
    else
      if(theta==1.0_real64) then
        low(1:5)=high(1:5)
        low(air5_idx_ev)=high(air5_idx_ev)
      else
        low(1:5)=low(1:5)+theta*(high(1:5)-low(1:5))
        low(air5_idx_ev)=low(air5_idx_ev)+theta*(high(air5_idx_ev)-low(air5_idx_ev))
      endif
      low(air5_idx_species_first)=low(air5_idx_density)- &
        sum(low(air5_idx_species_first+1:air5_idx_species_last))
      high(1:5)=low(1:5)
      high(air5_idx_ev)=low(air5_idx_ev)
    endif
    ! N2 is the existing dependent flux. Phase two redistributes species at fixed mass flux.
    high(air5_idx_species_first)=high(air5_idx_density)- &
      sum(high(air5_idx_species_first+1:air5_idx_species_last))
  end subroutine air5_consistent_convective_face

  subroutine air5_consistent_convective_faces(i,j,k,phase,high_left,high_right,low_left,low_right)
    integer, intent(in) :: i,j,k,phase
    real(real64), intent(inout) :: high_left(3,air5_num_conservative),high_right(3,air5_num_conservative)
    real(real64), intent(inout) :: low_left(3,air5_num_conservative),low_right(3,air5_num_conservative)
    real(real64) :: theta_left,theta_right
    integer :: direction,left(3),right(3)

    do direction=1,3
      theta_left=1.0_real64; theta_right=1.0_real64
      if(phase==2) then
        left=[i,j,k]; right=left
        left(direction)=left(direction)-1; right(direction)=right(direction)+1
        theta_left=min(convection_fluid_ratio(i,j,k),convection_fluid_ratio(left(1),left(2),left(3)))
        theta_right=min(convection_fluid_ratio(i,j,k),convection_fluid_ratio(right(1),right(2),right(3)))
      endif
      call air5_consistent_convective_face(high_left(direction,:),low_left(direction,:),theta_left,phase)
      call air5_consistent_convective_face(high_right(direction,:),low_right(direction,:),theta_right,phase)
    enddo
  end subroutine air5_consistent_convective_faces

  subroutine air5_symmetric_face_trial(high,low,base_left,base_right,ql,qr,cdt,flux,status,accepted_beta, &
      left_active,right_active)
    real(real64), intent(in) :: high(11),low(11),base_left(11),base_right(11),ql(11),qr(11),cdt
    real(real64), intent(out) :: flux(11)
    integer, intent(out) :: status
    real(real64), intent(out), optional :: accepted_beta
    logical, intent(in), optional :: left_active,right_active
    real(real64) :: density,velocity(3),temperature,y(5),tv,pressure
    real(real64) :: t_face,tv_face,u_face(3),gas(5),ev(5),energy(5),species(5)
    real(real64) :: lower(5),upper(5),trial(11),delta(5),left_state(11),right_state(11)
    real(real64) :: beta,beta_lo,beta_hi,best(11),reserve_left(5),reserve_right(5),bound_error
    integer :: s,iteration,projection_status
    logical :: admissible,check_left,check_right

    flux=high
    check_left=.true.; check_right=.true.
    if(present(left_active)) check_left=left_active
    if(present(right_active)) check_right=right_active
    if(.not.check_left .and. .not.check_right) error stop 'symmetric face has no active cell'
    if(present(accepted_beta)) accepted_beta=-1.0_real64
    call air5_conservative_to_primitive(ql,density,velocity,temperature,y,tv,pressure,status)
    if(status/=chemistry_status_ok) return
    t_face=0.5_real64*temperature; tv_face=0.5_real64*tv; u_face=0.5_real64*velocity
    call air5_conservative_to_primitive(qr,density,velocity,temperature,y,tv,pressure,status)
    if(status/=chemistry_status_ok) return
    t_face=t_face+0.5_real64*temperature; tv_face=tv_face+0.5_real64*tv
    u_face=u_face+0.5_real64*velocity
    do s=1,5
      gas(s)=air5_species_gas_constant(s)
      ev(s)=air5_species_vibrational_energy(s,tv_face)
      energy(s)=air5_formation_energy(s)+air5_species_cv_tr(s)*t_face+ev(s)+ &
        0.5_real64*sum(u_face**2)
    enddo
    reserve_left=128*epsilon(cdt)*(abs(base_left(6:10))+ &
      6*cdt*(2*abs(low(6:10))+abs(high(6:10))))
    reserve_right=128*epsilon(cdt)*(abs(base_right(6:10))+ &
      6*cdt*(2*abs(low(6:10))+abs(high(6:10))))
    lower=low(6:10)-max(0.0_real64,base_right(6:10)-reserve_right)/(6*cdt)
    upper=low(6:10)+max(0.0_real64,base_left(6:10)-reserve_left)/(6*cdt)
    beta_lo=0.0_real64; beta_hi=1.0_real64; beta=1.0_real64
    ! First try the high candidate, then prove the low endpoint before bisection.
    do iteration=0,air5_ratio_bisection_iterations+2
      trial=low+beta*(high-low)
      ! The missing side has no RK budget. Mass closure implies finite opposite
      ! bounds from the active side alone; outward rounding adds no constraint.
      if(.not.check_left) then
        bound_error=128*epsilon(cdt)*(abs(trial(1))+sum(abs(lower)))
        do s=1,5
          upper(s)=trial(1)-sum(lower,mask=[1,2,3,4,5]/=s)+bound_error
        enddo
      elseif(.not.check_right) then
        bound_error=128*epsilon(cdt)*(abs(trial(1))+sum(abs(upper)))
        do s=1,5
          lower(s)=trial(1)-sum(upper,mask=[1,2,3,4,5]/=s)-bound_error
        enddo
      endif
      call air5_preserve_zero_flux_support(high(6:10),low(6:10),base_left(6:10), &
        base_right(6:10),ql(6:10),qr(6:10),lower,upper)
      call air5_close_species_flux_moment(trial(6:10),lower,upper,trial(1), &
        gas,dot_product(gas,trial(6:10)),species,projection_status)
      admissible=projection_status==chemistry_status_ok
      if(admissible) then
        delta=species-trial(6:10)
        trial(6:10)=species
        trial(11)=trial(11)+dot_product(ev,delta)
        trial(5)=trial(5)+dot_product(energy,delta)
        left_state=base_left-6*cdt*(trial-low)
        right_state=base_right+6*cdt*(trial-low)
        if(check_left) admissible=admissible .and. air5_state_is_admissible(left_state)
        if(check_right) admissible=admissible .and. air5_state_is_admissible(right_state)
      endif
      if(iteration==air5_ratio_bisection_iterations+2) then
        status=201
        if(.not.admissible) return
        flux=trial; status=chemistry_status_ok
        if(present(accepted_beta)) accepted_beta=beta
        return
      endif
      if(iteration==0 .and. admissible) then
        flux=trial; status=chemistry_status_ok
        if(present(accepted_beta)) accepted_beta=beta
        return
      endif
      if(iteration==0) then
        beta=0.0_real64
        cycle
      endif
      if(iteration==1 .and. .not.admissible) then
        status=100+projection_status
        if(projection_status==chemistry_status_ok) status=200
        return
      endif
      if(admissible) then
        best=trial; beta_lo=beta
      else
        beta_hi=beta
      endif
      beta=0.5_real64*(beta_lo+beta_hi)
      ! Re-evaluation at the consumer must not start on a rounded energy boundary.
      if(iteration==air5_ratio_bisection_iterations+1) &
        beta=beta_lo*(1.0_real64-air5_transport_roundoff_gamma)
    enddo
    flux=best; status=chemistry_status_ok
    if(present(accepted_beta)) accepted_beta=beta_lo
  end subroutine air5_symmetric_face_trial

  subroutine air5_share_periodic_face(direction,record,top_only)
    use mpi
    use commvar, only: im,jm,km,nstep,rkstep,npdci,npdcj,npdck
    use parallel, only: isize,jsize,ksize,mpileft,mpiright,mpidown,mpiup,mpiback,mpifront,mpirank
    integer, intent(in) :: direction
    logical, intent(in) :: record
    logical, intent(in), optional :: top_only
    integer, save :: face_comm=MPI_COMM_NULL
    integer :: sizes(3),minus_rank(3),plus_rank(3),count,shape_face(3),ierr,unit,io_status,ntypes(3)
    logical :: receive_plus,receive_minus
    integer :: recv_status(MPI_STATUS_SIZE)
    character(len=1024) :: prefix
    character(len=1152) :: filename
    character(len=32) :: label

    sizes=[isize,jsize,ksize]
    ntypes=[npdci,npdcj,npdck]
    minus_rank=[mpileft,mpidown,mpiback]; plus_rank=[mpiright,mpiup,mpifront]
    ! Private context prevents tags 1..6 from matching other ASTR traffic.
    if(face_comm==MPI_COMM_NULL) then
      call MPI_Comm_dup(MPI_COMM_WORLD,face_comm,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    if(.not.allocated(convection_face_buffer)) &
      allocate(convection_face_buffer(12*max((im+1)*(jm+1),(im+1)*(km+1),(jm+1)*(km+1)),4))
    select case(direction)
    case(1); shape_face=[jm+1,km+1,12]
    case(2); shape_face=[im+1,km+1,12]
    case(3); shape_face=[im+1,jm+1,12]
    case default; error stop 'invalid symmetric face sharing direction'
    end select
    count=product(shape_face)
    select case(direction)
    case(1)
      convection_face_buffer(:count,1)=reshape(convection_face(0,0:jm,0:km,:),[count])
      convection_face_buffer(:count,2)=reshape(convection_face(im-1,0:jm,0:km,:),[count])
    case(2)
      convection_face_buffer(:count,1)=reshape(convection_face(0:im,0,0:km,:),[count])
      convection_face_buffer(:count,2)=reshape(convection_face(0:im,jm-1,0:km,:),[count])
    case(3)
      convection_face_buffer(:count,1)=reshape(convection_face(0:im,0:jm,0,:),[count])
      convection_face_buffer(:count,2)=reshape(convection_face(0:im,0:jm,km-1,:),[count])
    end select
    if(sizes(direction)==1 .and. ntypes(direction)==3) then
      receive_plus=.true.; receive_minus=.true.
      convection_face_buffer(:count,3)=convection_face_buffer(:count,1)
      convection_face_buffer(:count,4)=convection_face_buffer(:count,2)
    elseif(sizes(direction)==1) then
      receive_plus=.false.; receive_minus=.false.
      convection_face_buffer(:count,3:4)=0.0_real64
    else
      receive_plus=plus_rank(direction)/=MPI_PROC_NULL
      receive_minus=minus_rank(direction)/=MPI_PROC_NULL
      convection_face_buffer(:count,3:4)=0.0_real64
      call MPI_Sendrecv(convection_face_buffer(:,1),count,MPI_DOUBLE_PRECISION,minus_rank(direction), &
        2*direction-1,convection_face_buffer(:,3),count,MPI_DOUBLE_PRECISION,plus_rank(direction), &
        2*direction-1,face_comm,recv_status,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      call MPI_Sendrecv(convection_face_buffer(:,2),count,MPI_DOUBLE_PRECISION,plus_rank(direction), &
        2*direction,convection_face_buffer(:,4),count,MPI_DOUBLE_PRECISION,minus_rank(direction), &
        2*direction,face_comm,recv_status,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    ! Faces 0:dim-1 are locally owned. Face dim belongs to the next rank;
    ! face -1 belongs to the previous rank. No averaging or recomputation.
    select case(direction)
    case(1)
      if(receive_plus) convection_face(im,0:jm,0:km,:)=reshape(convection_face_buffer(:count,3),shape_face)
      if(receive_minus) convection_face(-1,0:jm,0:km,:)=reshape(convection_face_buffer(:count,4),shape_face)
    case(2)
      if(receive_plus) convection_face(0:im,jm,0:km,:)=reshape(convection_face_buffer(:count,3),shape_face)
      if(receive_minus) convection_face(0:im,-1,0:km,:)=reshape(convection_face_buffer(:count,4),shape_face)
    case(3)
      if(receive_plus) convection_face(0:im,0:jm,km,:)=reshape(convection_face_buffer(:count,3),shape_face)
      if(receive_minus) convection_face(0:im,0:jm,-1,:)=reshape(convection_face_buffer(:count,4),shape_face)
    end select
    if(record) then
      label='.shared_faces.axis'
      if(present(top_only)) then
        if(top_only) label='.top_shared_faces.axis'
      endif
      call get_environment_variable('ASTR_VALIDATION_RHS_PREFIX',prefix,status=io_status)
      if(io_status/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      write(filename,'(A,A,I1,A,I8.8,A,I2.2,A,I8.8,A)') trim(prefix),trim(label),direction, &
        '.step',nstep,'.rk',rkstep,'.rank',mpirank,'.bin'
      open(newunit=unit,file=trim(filename),status='replace',access='stream',form='unformatted', &
        action='write',iostat=io_status)
      if(io_status/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      write(unit) nstep,rkstep,mpirank,direction,shape_face
      write(unit) convection_face_buffer(:count,1:4)
      close(unit)
    endif
  end subroutine air5_share_periodic_face

  subroutine air5_limit_symmetric_convection(rk_a,rk_b,cdt,top_only)
    use mpi
    use commvar, only: im,jm,km,hm,is,ie,js,je,ks,ke,npdci,npdcj,npdck,nstep,rkstep
    use commarray, only: q,qrhs,jacob
    use parallel, only: dataswap,mpirank
    use validation_io, only: rhs_validation_requested
    real(real64), intent(in) :: rk_a,rk_b,cdt
    logical, intent(in), optional :: top_only
    real(real64) :: high_left(3,11),high_right(3,11),low_left(3,11),low_right(3,11)
    real(real64) :: final_left(11),final_right(11),rhs(11)
    real(real64) :: face_state(11)
    integer :: i,j,k,direction,neighbor_left(3),neighbor_right(3),node(3)
    integer :: dims(3),ntypes(3),status,failed,global_failed,ierr
    real(real64) :: beta_left,beta_right
    character(len=8) :: probe_value
    character(len=1024) :: probe_prefix
    character(len=1152) :: probe_file
    integer :: probe_unit
    logical :: probe,right_active,top

    top=.false.
    if(present(top_only)) top=top_only

    call get_environment_variable('ASTR_AIR5_SYMMETRIC_FACE_PROBE',probe_value,status=status)
    probe=status==0 .and. trim(probe_value)=='1' .and. rhs_validation_requested()
    if(.not.allocated(convection_low_state)) &
      allocate(convection_low_state(-hm:im+hm,-hm:jm+hm,-hm:km+hm,11))
    if(.not.allocated(convection_face)) &
      allocate(convection_face(-1:im,-1:jm,-1:km,12))
    dims=[im,jm,km]; ntypes=[npdci,npdcj,npdck]
    convection_low_state=0.0_real64; failed=0
    do k=0,km; do j=0,jm; do i=0,im
      if(.not.air5_convection_updated_node(i,j,k,top)) cycle
      call air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left,high_right,low_left,low_right,top)
      rhs=sum(low_left-low_right,dim=1)
      if(top) rhs=qrhs(i,j,k,:)+(low_left(1,:)-low_right(1,:))+(low_left(3,:)-low_right(3,:))
      convection_low_state(i,j,k,:)=rk_a*transport_origin_state(i,j,k,:)+ &
        rk_b*q(i,j,k,1:11)*jacob(i,j,k)+cdt*rhs
      if(.not.air5_state_is_admissible(convection_low_state(i,j,k,:))) then
        if(failed==0) write(*,'(A,L1,A,4(I0,1X),ES25.17)') &
          'symmetric low-order budget top=',top,' rank/i/j/k/min_species=', &
          mpirank,i,j,k,minval(convection_low_state(i,j,k,6:10))
        failed=1
      endif
    enddo; enddo; enddo
    call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS .or. global_failed/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    call dataswap(convection_low_state)
    if(top) then
      ! One normal correction and four tangential faces share the factor-six reserve.
      do k=0,km; do i=0,im
        if(.not.air5_convection_updated_node(i,jm,k,.true.)) cycle
        call air5_symmetric_face_trial(-top_normal_high_rhs(i,k,:),-qrhs(i,jm,k,:), &
          convection_low_state(i,jm,k,:),convection_low_state(i,jm,k,:), &
          q(i,jm,k,1:11),q(i,jm,k,1:11),cdt,final_right,status,beta_right,right_active=.false.)
        if(status/=chemistry_status_ok) then
          if(failed==0) write(*,'(A,4(I0,1X))') 'top normal correction rank/i/k/status=',mpirank,i,k,status
          failed=1
        endif
        face_state=convection_low_state(i,jm,k,:)+6*cdt*(-final_right-qrhs(i,jm,k,:))
        if(.not.air5_state_is_admissible(face_state)) failed=1
        qrhs(i,jm,k,:)=-final_right
      enddo; enddo
      call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS.or.global_failed/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    if(probe) then
      call get_environment_variable('ASTR_VALIDATION_RHS_PREFIX',probe_prefix,status=status)
      if(status/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      write(probe_file,'(A,A,I8.8,A)') trim(probe_prefix),'.symmetric_faces.rank',mpirank,'.txt'
      open(newunit=probe_unit,file=trim(probe_file),status='unknown',position='append', &
        action='write',iostat=status)
      if(status/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    if(.not.top) qrhs(is:ie,js:je,ks:ke,1:11)=0.0_real64
    do direction=1,3
      if(top.and.direction==2) cycle
      if(probe.and.top) write(*,'(A,3(I0,1X),ES25.17)') &
        'AIR5_TOP_FACE before rank/stage/axis/rho_rhs=',mpirank,rkstep,direction,qrhs(im,jm,km,1)
      convection_face=0.0_real64
      do k=0,km; do j=0,jm; do i=0,im
        if(.not.air5_convection_updated_node(i,j,k,top)) cycle
        node=[i,j,k]
        if(node(direction)==dims(direction)) then
          if(.not.(top.and.direction==1.and.(ntypes(1)==2.or.ntypes(1)==4))) cycle
        endif
        call air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left,high_right,low_left,low_right,top)
        neighbor_right=node
        neighbor_right(direction)=neighbor_right(direction)+1
        right_active=.not.(neighbor_right(direction)==dims(direction) .and. &
          (ntypes(direction)==2 .or. ntypes(direction)==4))
        if(top) right_active=.not.(direction==1.and.node(1)==im.and. &
          (ntypes(1)==2.or.ntypes(1)==4))
        call air5_symmetric_face_trial(high_right(direction,:),low_right(direction,:), &
          convection_low_state(i,j,k,:), &
          convection_low_state(neighbor_right(1),neighbor_right(2),neighbor_right(3),:), &
          q(i,j,k,1:11),q(neighbor_right(1),neighbor_right(2),neighbor_right(3),1:11), &
          cdt,final_right,status,beta_right,right_active=right_active)
        if(status/=chemistry_status_ok) then
          if(failed==0) write(*,'(A,5(I0,1X))') 'symmetric_species right i/j/k/axis/status=', &
            i,j,k,direction,status
          failed=1
        endif
        convection_face(i,j,k,1:11)=final_right
        convection_face(i,j,k,12)=beta_right
        if(node(direction)==1 .and. (ntypes(direction)==1 .or. ntypes(direction)==4)) then
          neighbor_left=node; neighbor_left(direction)=0
          call air5_symmetric_face_trial(high_left(direction,:),low_left(direction,:), &
            convection_low_state(neighbor_left(1),neighbor_left(2),neighbor_left(3),:), &
            convection_low_state(i,j,k,:),q(neighbor_left(1),neighbor_left(2),neighbor_left(3),1:11), &
            q(i,j,k,1:11),cdt,final_left,status,beta_left,left_active=.false.)
          if(status/=chemistry_status_ok) then
            if(failed==0) write(*,'(A,5(I0,1X))') 'symmetric physical left i/j/k/axis/status=', &
              i,j,k,direction,status
            failed=1
          endif
          convection_face(neighbor_left(1),neighbor_left(2),neighbor_left(3),1:11)=final_left
          convection_face(neighbor_left(1),neighbor_left(2),neighbor_left(3),12)=beta_left
        endif
      enddo; enddo; enddo
      call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS .or. global_failed/=0) call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      call air5_share_periodic_face(direction,probe,top)
      do k=0,km; do j=0,jm; do i=0,im
        if(.not.air5_convection_updated_node(i,j,k,top)) cycle
        node=[i,j,k]; neighbor_left=node
        neighbor_left(direction)=neighbor_left(direction)-1
        call air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left,high_right,low_left,low_right,top)
        final_left=convection_face(neighbor_left(1),neighbor_left(2),neighbor_left(3),1:11)
        final_right=convection_face(i,j,k,1:11)
        if(probe.and.top.and.i==im.and.j==jm.and.k==km) &
          write(*,'(A,3(I0,1X),3(ES25.17,1X))') &
            'AIR5_TOP_FACE flux rank/stage/axis/left/right/rhs=',mpirank,rkstep,direction, &
            final_left(1),final_right(1),qrhs(i,j,k,1)
        beta_left=convection_face(neighbor_left(1),neighbor_left(2),neighbor_left(3),12)
        beta_right=convection_face(i,j,k,12)
        face_state=convection_low_state(i,j,k,:)+6*cdt*(final_left-low_left(direction,:))
        if(.not.air5_state_is_admissible(face_state)) then
          if(failed==0) write(*,'(A,6(I0,1X),4(ES25.17,1X))') &
            'symmetric shared left rank/stage/i/j/k/axis beta/species/ev/tr=',mpirank,rkstep,i,j,k,direction, &
            beta_left,minval(face_state(6:10)),air5_vibrational_excess(face_state(11),face_state(6:10)), &
            air5_translational_margin(face_state)
          failed=1
        endif
        face_state=convection_low_state(i,j,k,:)-6*cdt*(final_right-low_right(direction,:))
        if(.not.air5_state_is_admissible(face_state)) then
          if(failed==0) write(*,'(A,6(I0,1X),4(ES25.17,1X))') &
            'symmetric shared right rank/stage/i/j/k/axis beta/species/ev/tr=',mpirank,rkstep,i,j,k,direction, &
            beta_right,minval(face_state(6:10)),air5_vibrational_excess(face_state(11),face_state(6:10)), &
            air5_translational_margin(face_state)
          failed=1
        endif
        if(probe .and. direction==1 .and. j==0 .and. k==0 .and. &
            (i<=1 .or. i>=im-1)) then
          write(probe_unit,'(A,5(I0,1X),56(ES25.17,1X))') 'AIR5_SYMMETRIC_FACE ', &
            nstep,rkstep,mpirank,i,0,beta_left,high_left(direction,:),low_left(direction,:),final_left, &
            convection_low_state(i-1,j,k,:),convection_low_state(i,j,k,:)
          write(probe_unit,'(A,5(I0,1X),56(ES25.17,1X))') 'AIR5_SYMMETRIC_FACE ', &
            nstep,rkstep,mpirank,i,1,beta_right,high_right(direction,:),low_right(direction,:),final_right, &
            convection_low_state(i,j,k,:),convection_low_state(i+1,j,k,:)
        endif
        qrhs(i,j,k,1:11)=qrhs(i,j,k,1:11)+final_left-final_right
      enddo; enddo; enddo
      call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS .or. global_failed/=0) then
        if(failed/=0) write(*,'(A,I0)') 'symmetric_species shared face budget failed, axis=',direction
        call MPI_Abort(MPI_COMM_WORLD,3,ierr)
      endif
    enddo
    do k=0,km; do j=0,jm; do i=0,im
      if(.not.air5_convection_updated_node(i,j,k,top)) cycle
      face_state=rk_a*transport_origin_state(i,j,k,:)+rk_b*q(i,j,k,1:11)*jacob(i,j,k)+ &
        cdt*qrhs(i,j,k,1:11)
      if(.not.air5_state_is_admissible(face_state)) failed=1
    enddo; enddo; enddo
    if(probe) close(probe_unit)
    call MPI_Allreduce(failed,global_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS .or. global_failed/=0) then
      if(failed/=0) write(*,'(A)') 'symmetric_species face feasibility failed'
      call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
  end subroutine air5_limit_symmetric_convection

  logical function air5_convection_updated_node(i,j,k,top) result(active)
    use mpi, only: MPI_PROC_NULL
    use commvar, only: im,jm,km,is,ie,js,je,ks,ke
    use parallel, only: mpiup,mpileft
    integer, intent(in) :: i,j,k
    logical, intent(in) :: top
    active=i>=is.and.i<=ie.and.j>=js.and.j<=je.and.k>=ks.and.k<=ke
    if(.not.top) return
    active=mpiup==MPI_PROC_NULL.and.j==jm.and.i>=0.and.i<=im.and.k>=0.and.k<=km
    if(mpileft==MPI_PROC_NULL.and.i==0) active=.false.
  end function air5_convection_updated_node

  subroutine air5_limit_full_state_convection()
    use validation_io, only: write_scalar_validation_snapshot,rhs_validation_requested
    use chemistry_flow_runtime, only: air5_convection_species_budget,air5_consistent_species_convection
    use mpi
    use commvar, only: im,jm,km,hm,npdci,npdcj,npdck,is,ie,js,je,ks,ke, &
      deltat,rkstep,rkscheme,nstep,feqchkpt
    use commarray, only: q,qrhs,jacob
    use parallel, only: dataswap,lio,mpirank
    real(real64) :: high_left(3,air5_num_conservative)
    real(real64) :: high_right(3,air5_num_conservative)
    real(real64) :: low_left(3,air5_num_conservative)
    real(real64) :: low_right(3,air5_num_conservative)
    real(real64) :: low_rhs(air5_num_conservative),pminus(air5_num_species+1)
    real(real64) :: correction_left,correction_right,base,ratio,candidate_ratio,cdt
    real(real64) :: roundoff_scale,flux_scale
    real(real64) :: face_correction(air5_num_conservative)
    real(real64) :: low_state(air5_num_conservative)
    real(real64) :: limited_rhs(air5_num_conservative)
    real(real64) :: theta_left,theta_right,rk_a,rk_b,rk_c
    real(real64) :: local_min_ratio,global_min_ratio
    real(real64) :: constraint_min_ratio(air5_limiter_constraint_count)
    real(real64) :: global_constraint_min_ratio(air5_limiter_constraint_count)
    real(real64) :: species_constraint_min_ratio(air5_num_species)
    real(real64) :: global_species_constraint_min_ratio(air5_num_species)
    integer :: dims(3),ntypes(3),i,j,k,species,component,direction,constraint
    integer :: constraint_mask,face_species_mask
    integer :: local_limited,global_limited,local_invalid,global_invalid,ierr
    integer :: constraint_active(air5_limiter_constraint_count)
    integer :: local_constraint_active(air5_limiter_constraint_count)
    integer :: global_constraint_active(air5_limiter_constraint_count)
    integer :: species_constraint_active(air5_num_species)
    integer :: local_species_constraint_active(air5_num_species)
    integer :: global_species_constraint_active(air5_num_species)
    logical :: report_diagnostics,species_budget,consistent_species
    integer :: phase,first_phase,last_phase
    logical :: probe_enabled,probe_point
    character(len=128) :: probe_value
    integer :: probe_node(4),probe_status,probe_ios,side
    real(real64) :: probe_species_ratio(air5_num_species),probe_scale(air5_num_species)
    real(real64) :: probe_thermal_ratio

    species_budget=air5_convection_species_budget()
    consistent_species=air5_consistent_species_convection()
    first_phase=merge(1,0,consistent_species); last_phase=merge(2,0,consistent_species)
    probe_enabled=.false.
    probe_node=-1
    if(rhs_validation_requested()) then
      call get_environment_variable('ASTR_AIR5_CONVECTION_PROBE_NODE',probe_value,status=probe_status)
      if(probe_status/=1) then
        if(probe_status/=0) error stop 'invalid AIR5 convection probe node length'
        if(consistent_species) error stop 'single-pass convection probe cannot describe consistent_species'
        read(probe_value,*,iostat=probe_ios) probe_node
        if(probe_ios/=0 .or. any(probe_node<0)) &
          error stop 'AIR5 convection probe requires rank,i,j,k >= 0'
        probe_enabled=probe_node(1)==mpirank
        if(probe_enabled .and. (probe_node(2)<is .or. probe_node(2)>ie .or. &
          probe_node(3)<js .or. probe_node(3)>je .or. &
          probe_node(4)<ks .or. probe_node(4)>ke)) &
          error stop 'AIR5 convection probe requires an updated interior node'
      endif
    endif
    if(trim(rkscheme)/='rk3') error stop 'air5 convection limiter requires SSPRK3'
    select case(rkstep)
    case(1); rk_a=1.0_real64; rk_b=0.0_real64; rk_c=1.0_real64
    case(2); rk_a=0.75_real64; rk_b=0.25_real64; rk_c=0.25_real64
    case(3); rk_a=1.0_real64/3.0_real64; rk_b=2.0_real64/3.0_real64; rk_c=2.0_real64/3.0_real64
    case default; error stop 'air5 convection limiter received an invalid RK stage'
    end select
    call allocate_air5_flux_workspace(im,jm,km,hm)
    if(consistent_species .and. .not.allocated(convection_fluid_ratio)) &
      allocate(convection_fluid_ratio(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
    dims=[im,jm,km]; ntypes=[npdci,npdcj,npdck]; cdt=rk_c*deltat
    report_diagnostics=nstep==0 .or. (feqchkpt>0 .and. mod(nstep,feqchkpt)==0)
    diffusion_ratio=1.0_real64
    if(rkstep==1) then
      do component=1,air5_num_conservative
        transport_origin_state(:,:,:,component)=q(0:im,0:jm,0:km,component)* &
          jacob(0:im,0:jm,0:km)
      enddo
      do species=1,air5_num_species
        component=air5_idx_species_first+species-1
        transport_origin_species(:,:,:,species)=q(0:im,0:jm,0:km,component)* &
          jacob(0:im,0:jm,0:km)
      enddo
      transport_origin_ev=q(0:im,0:jm,0:km,air5_idx_ev)* &
        jacob(0:im,0:jm,0:km)
    endif
    if(air5_symmetric_species_convection()) then
      call air5_limit_symmetric_convection(rk_a,rk_b,cdt)
      return
    endif
    do phase=first_phase,last_phase
    if(consistent_species) species_budget=phase==2
    diffusion_ratio=1.0_real64
    local_limited=0; local_invalid=0; local_min_ratio=1.0_real64
    local_constraint_active=0
    global_constraint_active=0
    global_constraint_min_ratio=1.0_real64
    local_species_constraint_active=0
    global_species_constraint_active=0
    global_species_constraint_min_ratio=1.0_real64

    do k=ks,ke; do j=js,je; do i=is,ie
      probe_point=probe_enabled .and. all(probe_node(2:4)==[i,j,k])
      ! Optimized conditional min operations may evaluate before selecting the result.
      probe_species_ratio=1.0_real64
      probe_scale=0.0_real64
      probe_thermal_ratio=1.0_real64
      call air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left,high_right, &
        low_left,low_right)
      if(consistent_species) call air5_consistent_convective_faces(i,j,k,phase, &
        high_left,high_right,low_left,low_right)
      low_rhs=0.0_real64; pminus=0.0_real64
      do component=1,air5_num_conservative
        do direction=1,3
          low_rhs(component)=low_rhs(component)+low_left(direction,component)- &
            low_right(direction,component)
        enddo
      enddo
      low_state=rk_a*transport_origin_state(i,j,k,:)+ &
        rk_b*q(i,j,k,1:air5_num_conservative)*jacob(i,j,k)+cdt*low_rhs
      ratio=1.0_real64
      constraint_active=0
      constraint_min_ratio=1.0_real64
      species_constraint_active=0
      species_constraint_min_ratio=1.0_real64
      if(.not.air5_state_is_admissible(low_state)) local_invalid=1
      do species=1,air5_num_species
        component=air5_idx_species_first+species-1
        do direction=1,3
          correction_left=cdt*(high_left(direction,component)- &
            low_left(direction,component))
          correction_right=-cdt*(high_right(direction,component)- &
            low_right(direction,component))
          pminus(species)=pminus(species)+min(0.0_real64,correction_left)+ &
            min(0.0_real64,correction_right)
        enddo
        base=low_state(component)
        if(base<0.0_real64) then
          local_invalid=1
        elseif(pminus(species)<0.0_real64) then
          flux_scale=0.0_real64
          do direction=1,3
            flux_scale=flux_scale+2.0_real64*(abs(low_left(direction,component))+ &
              abs(low_right(direction,component)))+abs(high_left(direction,component))+ &
              abs(high_right(direction,component))
            if(consistent_species .and. species==1) then
              ! Include the operands of the dependent N2 flux, not only its residual.
              flux_scale=flux_scale+abs(low_left(direction,1))+abs(low_right(direction,1))+ &
                abs(high_left(direction,1))+abs(high_right(direction,1))+ &
                sum(abs(low_left(direction,7:10)))+sum(abs(low_right(direction,7:10)))+ &
                sum(abs(high_left(direction,7:10)))+sum(abs(high_right(direction,7:10)))
            endif
          enddo
          roundoff_scale=abs(rk_a*transport_origin_state(i,j,k,component))+ &
            abs(rk_b*q(i,j,k,component)*jacob(i,j,k))+cdt*flux_scale
          ! Two sequential blends: three gamma_128 budgets also bound gamma_256.
          if(consistent_species) roundoff_scale=3.0_real64*roundoff_scale
          candidate_ratio=air5_transport_species_ratio(base,pminus(species),roundoff_scale)
          if(probe_point) then
            probe_species_ratio(species)=candidate_ratio
            probe_scale(species)=roundoff_scale
          endif
          ratio=min(ratio,candidate_ratio)
          if(report_diagnostics .and. candidate_ratio<1.0_real64) then
            constraint_active(air5_limiter_constraint_species)=1
            constraint_min_ratio(air5_limiter_constraint_species)=min( &
              constraint_min_ratio(air5_limiter_constraint_species),candidate_ratio)
            species_constraint_active(species)=1
            species_constraint_min_ratio(species)=min( &
              species_constraint_min_ratio(species),candidate_ratio)
          endif
        endif
      enddo
      do direction=1,3
        correction_left=cdt*((high_left(direction,air5_idx_ev)- &
          dot_product(vibrational_floor_energy, &
          high_left(direction,air5_idx_species_first:air5_idx_species_last)))- &
          (low_left(direction,air5_idx_ev)-dot_product(vibrational_floor_energy, &
          low_left(direction,air5_idx_species_first:air5_idx_species_last))))
        correction_right=-cdt*((high_right(direction,air5_idx_ev)- &
          dot_product(vibrational_floor_energy, &
          high_right(direction,air5_idx_species_first:air5_idx_species_last)))- &
          (low_right(direction,air5_idx_ev)-dot_product(vibrational_floor_energy, &
          low_right(direction,air5_idx_species_first:air5_idx_species_last))))
        pminus(air5_num_species+1)=pminus(air5_num_species+1)+ &
          min(0.0_real64,correction_left)+min(0.0_real64,correction_right)
      enddo
      base=air5_vibrational_excess(low_state(air5_idx_ev), &
        low_state(air5_idx_species_first:air5_idx_species_last))
      if(base<0.0_real64) then
        local_invalid=1
      elseif(pminus(air5_num_species+1)<0.0_real64) then
        candidate_ratio=air5_interior_ratio(base/(-pminus(air5_num_species+1)))
        if(probe_point) probe_thermal_ratio=min(probe_thermal_ratio,candidate_ratio)
        ratio=min(ratio,candidate_ratio)
        if(report_diagnostics .and. candidate_ratio<1.0_real64) then
          constraint_active(air5_limiter_constraint_vibrational)=1
          constraint_min_ratio(air5_limiter_constraint_vibrational)=min( &
            constraint_min_ratio(air5_limiter_constraint_vibrational),candidate_ratio)
        endif
      endif
      do direction=1,3
        face_correction=cdt*(high_left(direction,:)-low_left(direction,:))
        candidate_ratio=air5_admissible_face_ratio(low_state,face_correction, &
          report_diagnostics,constraint_mask,face_species_mask,species_budget)
        if(probe_point) probe_thermal_ratio=min(probe_thermal_ratio,candidate_ratio)
        ratio=min(ratio,candidate_ratio)
        if(report_diagnostics .and. candidate_ratio<1.0_real64) then
          do constraint=1,air5_limiter_constraint_count
            if(btest(constraint_mask,constraint-1)) then
              constraint_active(constraint)=1
              constraint_min_ratio(constraint)=min( &
                constraint_min_ratio(constraint),candidate_ratio)
            endif
          enddo
          do species=1,air5_num_species
            if(btest(face_species_mask,species-1)) then
              species_constraint_active(species)=1
              species_constraint_min_ratio(species)=min( &
                species_constraint_min_ratio(species),candidate_ratio)
            endif
          enddo
        endif
        face_correction=-cdt*(high_right(direction,:)-low_right(direction,:))
        candidate_ratio=air5_admissible_face_ratio(low_state,face_correction, &
          report_diagnostics,constraint_mask,face_species_mask,species_budget)
        if(probe_point) probe_thermal_ratio=min(probe_thermal_ratio,candidate_ratio)
        ratio=min(ratio,candidate_ratio)
        if(report_diagnostics .and. candidate_ratio<1.0_real64) then
          do constraint=1,air5_limiter_constraint_count
            if(btest(constraint_mask,constraint-1)) then
              constraint_active(constraint)=1
              constraint_min_ratio(constraint)=min( &
                constraint_min_ratio(constraint),candidate_ratio)
            endif
          enddo
          do species=1,air5_num_species
            if(btest(face_species_mask,species-1)) then
              species_constraint_active(species)=1
              species_constraint_min_ratio(species)=min( &
                species_constraint_min_ratio(species),candidate_ratio)
            endif
          enddo
        endif
      enddo
      ratio=max(0.0_real64,min(1.0_real64,ratio))
      if(probe_point) then
        ! Read-only operands of the accepted limiter; no alternative flux is applied.
        write(*,'(A,6(I0,1X))') 'AIR5_CONVECTION_PROBE step/stage/rank/i/j/k=', &
          nstep,rkstep,probe_node
        write(*,'(A,11(ES24.16,1X))') 'AIR5_CONVECTION_PROBE base_SI=',low_state/jacob(i,j,k)
        write(*,'(A,6(ES24.16,1X))') 'AIR5_CONVECTION_PROBE negative_budget_SI=',pminus/jacob(i,j,k)
        write(*,'(A,5(ES24.16,1X))') 'AIR5_CONVECTION_PROBE species_ratio=',probe_species_ratio
        write(*,'(A,5(ES24.16,1X))') 'AIR5_CONVECTION_PROBE roundoff_scale_SI=',probe_scale/jacob(i,j,k)
        write(*,'(A,2(ES24.16,1X))') 'AIR5_CONVECTION_PROBE face_other_and_actual_ratio=', &
          probe_thermal_ratio,ratio
        do direction=1,3
          do side=1,2
            write(*,'(A,2(I0,1X))') 'AIR5_CONVECTION_PROBE face axis/side=',direction,side
            if(side==1) then
              face_correction=cdt*(high_left(direction,:)-low_left(direction,:))/jacob(i,j,k)
            else
              face_correction=-cdt*(high_right(direction,:)-low_right(direction,:))/jacob(i,j,k)
            endif
            write(*,'(A,11(ES24.16,1X))') 'AIR5_CONVECTION_PROBE correction_SI=',face_correction
          enddo
        enddo
      endif
      diffusion_ratio(i,j,k)=ratio
      local_min_ratio=min(local_min_ratio,ratio)
      if(ratio<1.0_real64-1.0e-14_real64) local_limited=local_limited+1
      if(report_diagnostics) then
        local_constraint_active=local_constraint_active+constraint_active
        do constraint=1,air5_limiter_constraint_count
          if(constraint_active(constraint)/=0) &
            global_constraint_min_ratio(constraint)=min( &
              global_constraint_min_ratio(constraint),constraint_min_ratio(constraint))
        enddo
        local_species_constraint_active=local_species_constraint_active+ &
          species_constraint_active
        do species=1,air5_num_species
          if(species_constraint_active(species)/=0) &
            global_species_constraint_min_ratio(species)=min( &
              global_species_constraint_min_ratio(species), &
              species_constraint_min_ratio(species))
        enddo
      endif
    enddo; enddo; enddo

    call MPI_Allreduce(local_invalid,global_invalid,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_invalid)
    if(global_invalid/=0) then
      if(local_invalid/=0) write(*,'(A,I0)') &
        'air5 low-order full-state convection baseline failed at RK stage ',rkstep
      call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    call dataswap(diffusion_ratio)

    if(phase==1) then
      convection_fluid_ratio=diffusion_ratio
      call write_scalar_validation_snapshot('convection_fluid_ratio',convection_fluid_ratio)
      cycle
    endif
    call write_scalar_validation_snapshot('convection_ratio',diffusion_ratio)
    if(phase==2) call write_scalar_validation_snapshot('convection_species_ratio',diffusion_ratio)

    do k=ks,ke; do j=js,je; do i=is,ie
      call air5_full_state_node_face_fluxes(i,j,k,dims,ntypes,high_left,high_right, &
        low_left,low_right)
      if(consistent_species) call air5_consistent_convective_faces(i,j,k,phase, &
        high_left,high_right,low_left,low_right)
      limited_rhs=0.0_real64
      do component=1,air5_num_conservative
        do direction=1,3
          select case(direction)
          case(1)
            theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i-1,j,k))
            theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i+1,j,k))
          case(2)
            theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j-1,k))
            theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j+1,k))
          case(3)
            theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j,k-1))
            theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j,k+1))
          end select
          if(probe_enabled .and. component==1 .and. all(probe_node(2:4)==[i,j,k])) &
            write(*,'(A,3(I0,1X),2(ES24.16,1X))') &
              'AIR5_CONVECTION_PROBE shared step/stage/axis/theta=',nstep,rkstep, &
              direction,theta_left,theta_right
          limited_rhs(component)=limited_rhs(component)+low_left(direction,component)- &
            low_right(direction,component)+theta_left*(high_left(direction,component)- &
            low_left(direction,component))-theta_right*(high_right(direction,component)- &
            low_right(direction,component))
        enddo
      enddo
      qrhs(i,j,k,1:air5_num_conservative)=limited_rhs
    enddo; enddo; enddo

    if(report_diagnostics) then
      call MPI_Allreduce(local_limited,global_limited,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      call MPI_Allreduce(local_min_ratio,global_min_ratio,1,MPI_DOUBLE_PRECISION,MPI_MIN, &
        MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      call MPI_Allreduce(local_constraint_active,global_constraint_active, &
        air5_limiter_constraint_count,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      constraint_min_ratio=global_constraint_min_ratio
      call MPI_Allreduce(constraint_min_ratio,global_constraint_min_ratio, &
        air5_limiter_constraint_count,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      call MPI_Allreduce(local_species_constraint_active, &
        global_species_constraint_active,air5_num_species,MPI_INTEGER,MPI_SUM, &
        MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      species_constraint_min_ratio=global_species_constraint_min_ratio
      call MPI_Allreduce(species_constraint_min_ratio, &
        global_species_constraint_min_ratio,air5_num_species, &
        MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      if(lio .and. global_limited>0) write(*,'(A,I0,A,I0,A,ES12.4)') &
        'AIR5_FULL_STATE_CONVECTION_LIMITER stage=',rkstep, &
        ' limited_points=',global_limited, &
        ' min_ratio=',global_min_ratio
      if(lio) then
        do constraint=1,air5_limiter_constraint_count
          if(global_constraint_active(constraint)<=0) cycle
          select case(constraint)
          case(air5_limiter_constraint_species)
            write(*,'(A,I0,A,A,A,I0,A,ES12.4)') &
              'AIR5_FULL_STATE_CONVECTION_CONSTRAINT stage=',rkstep, &
              ' constraint=','species',' active_points=', &
              global_constraint_active(constraint),' min_ratio=', &
              global_constraint_min_ratio(constraint)
          case(air5_limiter_constraint_vibrational)
            write(*,'(A,I0,A,A,A,I0,A,ES12.4)') &
              'AIR5_FULL_STATE_CONVECTION_CONSTRAINT stage=',rkstep, &
              ' constraint=','vibrational',' active_points=', &
              global_constraint_active(constraint),' min_ratio=', &
              global_constraint_min_ratio(constraint)
          case(air5_limiter_constraint_density)
            write(*,'(A,I0,A,A,A,I0,A,ES12.4)') &
              'AIR5_FULL_STATE_CONVECTION_CONSTRAINT stage=',rkstep, &
              ' constraint=','density',' active_points=', &
              global_constraint_active(constraint),' min_ratio=', &
              global_constraint_min_ratio(constraint)
          case(air5_limiter_constraint_translational)
            write(*,'(A,I0,A,A,A,I0,A,ES12.4)') &
              'AIR5_FULL_STATE_CONVECTION_CONSTRAINT stage=',rkstep, &
              ' constraint=','translational',' active_points=', &
              global_constraint_active(constraint),' min_ratio=', &
              global_constraint_min_ratio(constraint)
          end select
        enddo
        do species=1,air5_num_species
          if(global_species_constraint_active(species)<=0) cycle
          write(*,'(A,I0,A,A,A,I0,A,ES12.4)') &
            'AIR5_FULL_STATE_CONVECTION_SPECIES_CONSTRAINT stage=',rkstep, &
            ' species=',trim(air5_species_name(species)),' active_points=', &
            global_species_constraint_active(species),' min_ratio=', &
            global_species_constraint_min_ratio(species)
        enddo
      endif
    endif
    enddo
  end subroutine air5_limit_full_state_convection

  subroutine air5_chemistry_half_step(duration,half_index)
    use chemistry_compensation, only: air5_compensated,air5_carry
    use chemistry_flow_runtime, only: air5_chemistry_rtol,air5_chemistry_atol_factor,air5_chemistry_ev_atol_factor, &
      air5_history_enabled,air5_step_history,air5_activity_threshold
    use mpi
    use commvar, only: is,ie,js,je,ks,ke,nstep,feqchkpt,im,jm,km
    use commarray, only: q
    use parallel, only: lio,mpiup,mpileft
    use chemistry_hbl_boundary, only: air5_dynamic_top
    real(real64), intent(in) :: duration
    integer, intent(in) :: half_index
    integer, parameter :: max_attempts=200000
    real(real64) :: state(6),final_state(6),atol(6),suggested_step,trial_carry(6)
    real(real64) :: local_q(air5_num_conservative),velocity(3),mass_fraction(air5_num_species)
    real(real64) :: density,temperature,tv,pressure
    real(real64) :: trial_history
    real(real64) :: local_minimums(3),global_minimums(3)
    real(real64) :: local_maximums(2),global_maximums(2)
    integer :: i,j,k,status,global_status,ierr,source_mode
    integer :: accepted,rejected,rhs_evaluations,jacobian_evaluations
    integer :: jlast,ifirst,ilast
    integer :: local_counts(4),global_counts(4),failed_index(3)
    integer(int64) :: local_activity(2),global_activity(2)
    logical :: skipped,report_step

    if(duration<=0.0_real64) error stop 'air5 chemistry half-step requires positive duration'
    if(half_index<1 .or. half_index>2) &
      error stop 'air5 chemistry half-step index must be one or two'
    call configure_air5_source_mode()
    source_mode=air5_active_source_mode()
    status=chemistry_status_ok
    failed_index=-1
    local_minimums=huge(1.0_real64)
    local_maximums=-huge(1.0_real64)
    local_counts=0
    local_activity=0
    report_step=nstep==0
    if(feqchkpt>0) report_step=report_step.or.mod(nstep,feqchkpt)==0

    jlast=je
    if(air5_dynamic_top().and.mpiup==MPI_PROC_NULL) jlast=jm
    do k=ks,ke
      do j=js,jlast
        ifirst=is
        ilast=ie
        if(j>je) then
          ifirst=0
          if(mpileft==MPI_PROC_NULL) ifirst=1
          ilast=im
        endif
        do i=ifirst,ilast
          density=q(i,j,k,air5_idx_density)
          state=q(i,j,k,air5_idx_species_first:air5_idx_ev)
          atol(1:air5_num_species)=air5_chemistry_atol_factor*density
          atol(6)=air5_chemistry_ev_atol_factor*max(abs(state(6)),1.0_real64)
          if(air5_history_enabled) trial_history=air5_step_history(i,j,k)
          if(air5_compensated) then
            trial_carry=air5_carry(i,j,k,air5_idx_species_first:air5_idx_ev)
            if(air5_history_enabled) then
              call air5_ros2_advance(density, &
                q(i,j,k,air5_idx_momentum_first:air5_idx_momentum_first+2), &
                q(i,j,k,air5_idx_total_energy),state,duration,duration,air5_chemistry_rtol,atol, &
                max_attempts,final_state,suggested_step,accepted,rejected, &
                rhs_evaluations,jacobian_evaluations,status,source_mode,trial_carry,trial_history, &
                air5_activity_threshold,skipped)
            else
            call air5_ros2_advance(density, &
              q(i,j,k,air5_idx_momentum_first:air5_idx_momentum_first+2), &
              q(i,j,k,air5_idx_total_energy),state,duration,duration,air5_chemistry_rtol,atol, &
              max_attempts,final_state,suggested_step,accepted,rejected, &
              rhs_evaluations,jacobian_evaluations,status,source_mode,trial_carry, &
              activity_threshold=air5_activity_threshold,skipped=skipped)
            endif
          else
          if(air5_history_enabled) then
            call air5_ros2_advance(density, &
              q(i,j,k,air5_idx_momentum_first:air5_idx_momentum_first+2), &
              q(i,j,k,air5_idx_total_energy),state,duration,duration,air5_chemistry_rtol,atol, &
              max_attempts,final_state,suggested_step,accepted,rejected, &
              rhs_evaluations,jacobian_evaluations,status,source_mode,step_history=trial_history, &
              activity_threshold=air5_activity_threshold,skipped=skipped)
          else
          call air5_ros2_advance(density, &
            q(i,j,k,air5_idx_momentum_first:air5_idx_momentum_first+2), &
            q(i,j,k,air5_idx_total_energy),state,duration,duration,air5_chemistry_rtol,atol, &
            max_attempts,final_state,suggested_step,accepted,rejected, &
            rhs_evaluations,jacobian_evaluations,status,source_mode, &
            activity_threshold=air5_activity_threshold,skipped=skipped)
          endif
          endif
          if(status/=chemistry_status_ok) then
            failed_index=[i,j,k]
            exit
          endif
          local_q=q(i,j,k,1:air5_num_conservative)
          local_q(air5_idx_species_first:air5_idx_ev)=final_state
          call air5_conservative_to_primitive(local_q,density,velocity,temperature, &
            mass_fraction,tv,pressure,status)
          if(status/=chemistry_status_ok) then
            failed_index=[i,j,k]
            exit
          endif
          q(i,j,k,air5_idx_species_first:air5_idx_ev)=final_state
          if(air5_compensated) air5_carry(i,j,k,air5_idx_species_first:air5_idx_ev)=trial_carry
          if(air5_history_enabled) air5_step_history(i,j,k)=trial_history
          local_activity(2)=local_activity(2)+1
          if(skipped) local_activity(1)=local_activity(1)+1
          local_minimums=min(local_minimums, &
            [minval(final_state(1:air5_num_species)),temperature,tv])
          local_maximums=max(local_maximums,[temperature,tv])
          local_counts=max(local_counts, &
            [accepted,rejected,rhs_evaluations,jacobian_evaluations])
        enddo
        if(status/=chemistry_status_ok) exit
      enddo
      if(status/=chemistry_status_ok) exit
    enddo

    call MPI_Allreduce(status,global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    if(global_status/=chemistry_status_ok) then
      write(*,'(A,I0,A,I0,A,3(I0,1X))') 'air5 CPU chemistry half ',half_index, &
        ' failed, status=',global_status,', local i/j/k=',failed_index
      call MPI_Abort(MPI_COMM_WORLD,global_status,ierr)
    endif
    call MPI_Allreduce(local_minimums,global_minimums,3,MPI_DOUBLE_PRECISION, &
      MPI_MIN,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Allreduce(local_maximums,global_maximums,2,MPI_DOUBLE_PRECISION, &
      MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    call MPI_Allreduce(local_counts,global_counts,4,MPI_INTEGER,MPI_MAX, &
      MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    if(air5_activity_threshold>0.0_real64.and.report_step) then
      call MPI_Allreduce(local_activity,global_activity,2,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
      if(lio) write(*,'(A,I0,A,I0,A,I0)') 'AIR5_ACTIVITY half=',half_index, &
        ' skipped_calls=',global_activity(1),' total_calls=',global_activity(2)
    endif
    if(lio .and. (nstep==0 .or. (feqchkpt>0 .and. mod(nstep,feqchkpt)==0))) then
      write(*,'(A,I0,A,5(ES12.4,1X),A,4(I0,1X))') 'AIR5_CHEMISTRY half=', &
        half_index,' min_rhos/min_T/max_T/min_Tv/max_Tv=',global_minimums(1), &
        global_minimums(2),global_maximums(1),global_minimums(3), &
        global_maximums(2),' max_acc/rej/rhs/jac=',global_counts
    endif
  end subroutine air5_chemistry_half_step

  subroutine air5_diffusion_rhs()
    use mpi
    use commvar, only: im,jm,km,hm,difschm,npdci,npdcj,npdck,flowtype, &
      nstep,rkstep,rkscheme,deltat,is,ie,js,je,ks,ke
    use commarray, only: rho,vel,tmp,tve,prs,spc,dvel,dtmp,dspc,dtve, &
      dxi,jacob,qrhs,q
    use comsolver, only: grad
    use parallel, only: dataswap,mpidown
    integer :: i,j,k,component,status,global_status,ierr,species,direction
    real(real64) :: local_momentum_flux(3,3)
    real(real64) :: local_species_flux(air5_num_species,3)
    real(real64) :: local_energy_flux(3),local_vibrational_flux(3)
    real(real64) :: rk_a,rk_b,rk_c
    real(real64) :: enthalpy(air5_num_species),ev_species(air5_num_species)
    logical :: layered

    if(trim(difschm)/='643e') &
      error stop 'fixed air5 CPU diffusion requires explicit 643e'
    if(any([npdci,npdcj,npdck]<1) .or. any([npdci,npdcj,npdck]>4)) &
      error stop 'fixed air5 CPU diffusion has an invalid boundary closure'
    call allocate_air5_flux_workspace(im,jm,km,hm)
    layered=air5_layered_diffusion()
    if(layered) then
      if(.not.allocated(species_energy_flux)) &
        allocate(species_energy_flux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,6))
      if(.not.allocated(diffusion_energy_ratio)) &
        allocate(diffusion_energy_ratio(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
      species_energy_flux=0.0_real64
    endif
    momentum_flux=0.0_real64
    energy_flux=0.0_real64
    species_flux=0.0_real64
    vibrational_flux=0.0_real64
    dtve=grad(tve)
    if((trim(flowtype)=='air5hbl' .or. trim(flowtype)=='air5sbli') .and. &
       mpidown==MPI_PROC_NULL) &
      dspc(:,0,:,:,2)=0.0_real64

    status=chemistry_status_ok
    do k=0,km
      do j=0,jm
        do i=0,im
          call air5_diffusive_flux(rho(i,j,k),vel(i,j,k,:),tmp(i,j,k), &
            tve(i,j,k),prs(i,j,k),spc(i,j,k,:),dvel(i,j,k,:,:), &
            dtmp(i,j,k,:),dtve(i,j,k,:),dspc(i,j,k,:,:), &
            local_momentum_flux,local_species_flux,local_energy_flux, &
            local_vibrational_flux,status)
          if(status/=chemistry_status_ok) exit
          momentum_flux(i,j,k,1)=local_momentum_flux(1,1)
          momentum_flux(i,j,k,2)=local_momentum_flux(1,2)
          momentum_flux(i,j,k,3)=local_momentum_flux(1,3)
          momentum_flux(i,j,k,4)=local_momentum_flux(2,2)
          momentum_flux(i,j,k,5)=local_momentum_flux(2,3)
          momentum_flux(i,j,k,6)=local_momentum_flux(3,3)
          energy_flux(i,j,k,:)=local_energy_flux
          species_flux(i,j,k,:,:)=local_species_flux
          vibrational_flux(i,j,k,:)=local_vibrational_flux
          if(layered) then
            do species=1,air5_num_species
              ev_species(species)=air5_species_vibrational_energy(species,tve(i,j,k))
              enthalpy(species)=air5_species_cv_tr(species)*tmp(i,j,k)+ &
                ev_species(species)+air5_formation_energy(species)+ &
                air5_species_gas_constant(species)*tmp(i,j,k)
            enddo
            do direction=1,3
              species_energy_flux(i,j,k,direction)= &
                -dot_product(enthalpy,local_species_flux(:,direction))
              species_energy_flux(i,j,k,direction+3)= &
                -dot_product(ev_species,local_species_flux(:,direction))
            enddo
          endif
        enddo
        if(status/=chemistry_status_ok) exit
      enddo
      if(status/=chemistry_status_ok) exit
    enddo
    call MPI_Allreduce(status,global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,status)
    if(global_status/=chemistry_status_ok) then
      write(*,'(A,I0,A,3(I0,1X))') 'fixed air5 CPU diffusion failed, status=', &
        global_status,', local i/j/k=',i,j,k
      call MPI_Abort(MPI_COMM_WORLD,global_status,ierr)
    endif

    call dataswap(momentum_flux)
    call dataswap(energy_flux)
    call dataswap(species_flux)
    call dataswap(vibrational_flux)
    if(layered) call dataswap(species_energy_flux)

    if(trim(rkscheme)/='rk3') &
      error stop 'fixed air5 diffusion limiter requires SSPRK3'
    select case(rkstep)
    case(1)
      rk_a=1.0_real64
      rk_b=0.0_real64
      rk_c=1.0_real64
    case(2)
      rk_a=0.75_real64
      rk_b=0.25_real64
      rk_c=0.25_real64
    case(3)
      rk_a=1.0_real64/3.0_real64
      rk_b=2.0_real64/3.0_real64
      rk_c=2.0_real64/3.0_real64
    case default
      error stop 'fixed air5 diffusion limiter received an invalid RK stage'
    end select
    call limit_air5_diffusive_fluxes(q,qrhs,jacob,deltat,rk_a,rk_b,rk_c, &
      rkstep,im,jm,km,hm,npdci,npdcj,npdck,is,ie,js,je,ks,ke)
  end subroutine air5_diffusion_rhs

  subroutine allocate_air5_flux_workspace(im,jm,km,hm)
    integer, intent(in) :: im,jm,km,hm

    call configure_air5_vibrational_floor()
    if(.not.allocated(momentum_flux)) &
      allocate(momentum_flux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,6))
    if(.not.allocated(energy_flux)) &
      allocate(energy_flux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,3))
    if(.not.allocated(species_flux)) &
      allocate(species_flux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,air5_num_species,3))
    if(.not.allocated(vibrational_flux)) &
      allocate(vibrational_flux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,3))
    if(.not.allocated(diffusion_ratio)) &
      allocate(diffusion_ratio(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
    if(.not.allocated(transport_origin_species)) &
      allocate(transport_origin_species(0:im,0:jm,0:km,air5_num_species))
    if(.not.allocated(transport_origin_ev)) &
      allocate(transport_origin_ev(0:im,0:jm,0:km))
    if(.not.allocated(transport_origin_state)) &
      allocate(transport_origin_state(0:im,0:jm,0:km,air5_num_conservative))
  end subroutine allocate_air5_flux_workspace

  subroutine projected_air5_diffusive_flux(i,j,k,direction,f,channel)
    use commarray, only: dxi,jacob
    integer, intent(in) :: i,j,k,direction,channel
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: metric(3),metric_jacobian
    integer :: species

    metric=dxi(i,j,k,direction,:)
    metric_jacobian=jacob(i,j,k)
    f=0.0_real64
    f(air5_idx_momentum_first)=metric_jacobian* &
      (momentum_flux(i,j,k,1)*metric(1)+momentum_flux(i,j,k,2)*metric(2)+ &
       momentum_flux(i,j,k,3)*metric(3))
    f(air5_idx_momentum_first+1)=metric_jacobian* &
      (momentum_flux(i,j,k,2)*metric(1)+momentum_flux(i,j,k,4)*metric(2)+ &
       momentum_flux(i,j,k,5)*metric(3))
    f(air5_idx_momentum_first+2)=metric_jacobian* &
      (momentum_flux(i,j,k,3)*metric(1)+momentum_flux(i,j,k,5)*metric(2)+ &
       momentum_flux(i,j,k,6)*metric(3))
    f(air5_idx_total_energy)=metric_jacobian*sum(energy_flux(i,j,k,:)*metric)
    do species=1,air5_num_species
      f(air5_idx_species_first+species-1)=metric_jacobian* &
        sum(species_flux(i,j,k,species,:)*metric)
    enddo
    f(air5_idx_ev)=metric_jacobian*sum(vibrational_flux(i,j,k,:)*metric)
    if(channel==1) then
      f(2:4)=0.0_real64
      f(air5_idx_total_energy)=metric_jacobian*sum(species_energy_flux(i,j,k,1:3)*metric)
      f(air5_idx_ev)=metric_jacobian*sum(species_energy_flux(i,j,k,4:6)*metric)
    endif
  end subroutine projected_air5_diffusive_flux

  subroutine projected_air5_line_flux(i,j,k,direction,index,f,channel)
    integer, intent(in) :: i,j,k,direction,index,channel
    real(real64), intent(out) :: f(air5_num_conservative)

    select case(direction)
    case(1)
      call projected_air5_diffusive_flux(index,j,k,direction,f,channel)
    case(2)
      call projected_air5_diffusive_flux(i,index,k,direction,f,channel)
    case(3)
      call projected_air5_diffusive_flux(i,j,index,direction,f,channel)
    case default
      error stop 'invalid air5 diffusion direction'
    end select
  end subroutine projected_air5_line_flux

  subroutine projected_air5_centered_face_flux(i,j,k,direction,face,f,channel)
    integer, intent(in) :: i,j,k,direction,face,channel
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fm2(air5_num_conservative),fm1(air5_num_conservative)
    real(real64) :: f0(air5_num_conservative),fp1(air5_num_conservative)
    real(real64) :: fp2(air5_num_conservative),fp3(air5_num_conservative)

    call projected_air5_line_flux(i,j,k,direction,face-2,fm2,channel)
    call projected_air5_line_flux(i,j,k,direction,face-1,fm1,channel)
    call projected_air5_line_flux(i,j,k,direction,face,f0,channel)
    call projected_air5_line_flux(i,j,k,direction,face+1,fp1,channel)
    call projected_air5_line_flux(i,j,k,direction,face+2,fp2,channel)
    call projected_air5_line_flux(i,j,k,direction,face+3,fp3,channel)
    f=(37.0_real64*num1d60)*(f0+fp1)-(2.0_real64/15.0_real64)*(fm1+fp2)+ &
      num1d60*(fm2+fp3)
  end subroutine projected_air5_centered_face_flux

  subroutine projected_air5_face_flux(i,j,k,direction,face,dim,ntype,f,channel)
    integer, intent(in) :: i,j,k,direction,face,dim,ntype
    integer, intent(in), optional :: channel
    real(real64), intent(out) :: f(air5_num_conservative)
    real(real64) :: fn(0:5,air5_num_conservative)
    real(real64) :: anchor(air5_num_conservative),d0(air5_num_conservative)
    real(real64) :: d1(air5_num_conservative),d2(air5_num_conservative)
    integer :: offset,selected

    selected=0
    if(present(channel)) selected=channel
    if(dim<5) error stop 'air5 diffusion face reconstruction requires at least six points'
    if((ntype==1 .or. ntype==4) .and. face<=1) then
      do offset=0,5
        call projected_air5_line_flux(i,j,k,direction,offset,fn(offset,:),selected)
      enddo
      anchor=(37.0_real64*num1d60)*(fn(2,:)+fn(3,:))- &
        (2.0_real64/15.0_real64)*(fn(1,:)+fn(4,:))+ &
        num1d60*(fn(0,:)+fn(5,:))
      d0=-0.5_real64*fn(2,:)+2.0_real64*fn(1,:)-1.5_real64*fn(0,:)
      d1=0.5_real64*(fn(2,:)-fn(0,:))
      d2=num2d3*(fn(3,:)-fn(1,:))-num1d12*(fn(4,:)-fn(0,:))
      select case(face)
      case(1)
        f=anchor-d2
      case(0)
        f=anchor-d2-d1
      case(-1)
        f=anchor-d2-d1-d0
      case default
        error stop 'invalid lower air5 diffusion face'
      end select
    elseif((ntype==2 .or. ntype==4) .and. face>=dim-2) then
      do offset=0,5
        call projected_air5_line_flux(i,j,k,direction,dim-5+offset,fn(offset,:),selected)
      enddo
      anchor=(37.0_real64*num1d60)*(fn(2,:)+fn(3,:))- &
        (2.0_real64/15.0_real64)*(fn(1,:)+fn(4,:))+ &
        num1d60*(fn(0,:)+fn(5,:))
      d0=num2d3*(fn(4,:)-fn(2,:))-num1d12*(fn(5,:)-fn(1,:))
      d1=0.5_real64*(fn(5,:)-fn(3,:))
      d2=0.5_real64*fn(3,:)-2.0_real64*fn(4,:)+1.5_real64*fn(5,:)
      select case(face-(dim-3))
      case(1)
        f=anchor+d0
      case(2)
        f=anchor+d0+d1
      case(3)
        f=anchor+d0+d1+d2
      case default
        error stop 'invalid upper air5 diffusion face'
      end select
    else
      call projected_air5_centered_face_flux(i,j,k,direction,face,f,selected)
    endif
  end subroutine projected_air5_face_flux

  subroutine air5_node_face_fluxes(i,j,k,dims,ntypes,left_flux,right_flux)
    integer, intent(in) :: i,j,k,dims(3),ntypes(3)
    real(real64), intent(out) :: left_flux(3,air5_num_conservative)
    real(real64), intent(out) :: right_flux(3,air5_num_conservative)
    integer :: direction,index

    do direction=1,3
      select case(direction)
      case(1)
        index=i
      case(2)
        index=j
      case(3)
        index=k
      end select
      call projected_air5_face_flux(i,j,k,direction,index-1,dims(direction), &
        ntypes(direction),left_flux(direction,:))
      call projected_air5_face_flux(i,j,k,direction,index,dims(direction), &
        ntypes(direction),right_flux(direction,:))
    enddo
  end subroutine air5_node_face_fluxes

  subroutine layered_air5_node_faces(i,j,k,dims,ntypes,left_flux,right_flux)
    integer, intent(in) :: i,j,k,dims(3),ntypes(3)
    real(real64), intent(out) :: left_flux(3,air5_num_conservative)
    real(real64), intent(out) :: right_flux(3,air5_num_conservative)
    real(real64) :: carried(air5_num_conservative),theta
    integer :: direction,side,index,node(3),neighbor(3)

    call air5_node_face_fluxes(i,j,k,dims,ntypes,left_flux,right_flux)
    do direction=1,3
      node=[i,j,k]
      do side=1,2
        neighbor=node
        neighbor(direction)=node(direction)+2*side-3
        theta=min(diffusion_ratio(i,j,k),diffusion_ratio(neighbor(1),neighbor(2),neighbor(3)))
        index=node(direction)+side-2
        call projected_air5_face_flux(i,j,k,direction,index,dims(direction), &
          ntypes(direction),carried,1)
        if(side==1) then
          call mix_air5_diffusive_face(left_flux(direction,:),carried,theta)
        else
          call mix_air5_diffusive_face(right_flux(direction,:),carried,theta)
        endif
      enddo
    enddo
  end subroutine layered_air5_node_faces

  subroutine mix_air5_diffusive_face(flux,carried,theta)
    real(real64), intent(inout) :: flux(air5_num_conservative)
    real(real64), intent(in) :: carried(air5_num_conservative),theta

    ! Reconstruct h_s*J_s and e_vs*J_s before limiting, using the same face stencil.
    flux(air5_idx_species_first:air5_idx_species_last)= &
      theta*flux(air5_idx_species_first:air5_idx_species_last)
    if(theta==1.0_real64) return
    flux(air5_idx_total_energy)=flux(air5_idx_total_energy)+(theta-1.0_real64)*carried(air5_idx_total_energy)
    flux(air5_idx_ev)=flux(air5_idx_ev)+(theta-1.0_real64)*carried(air5_idx_ev)
  end subroutine mix_air5_diffusive_face

  logical function air5_diffusion_updated_node(i,j,k,is,ie,js,je,ks,ke)
    use mpi, only: MPI_PROC_NULL
    use commvar, only: im,jm,km
    use parallel, only: mpiup,mpileft
    use chemistry_hbl_boundary, only: air5_dynamic_top
    integer, intent(in) :: i,j,k,is,ie,js,je,ks,ke

    air5_diffusion_updated_node=i>=is.and.i<=ie.and.j>=js.and.j<=je.and.k>=ks.and.k<=ke
    if(air5_diffusion_updated_node) return
    if(.not.air5_dynamic_top().or.mpiup/=MPI_PROC_NULL.or.j/=jm) return
    if(mpileft==MPI_PROC_NULL.and.i==0) return
    air5_diffusion_updated_node=i>=0.and.i<=im.and.k>=0.and.k<=km
  end function air5_diffusion_updated_node

  subroutine limit_air5_diffusion_energy(q,qrhs,jacob,a,b,cdt,im,jm,km,hm, &
      dims,ntypes,is,ie,js,je,ks,ke)
    use parallel, only: dataswap
    integer, intent(in) :: im,jm,km,hm,dims(3),ntypes(3),is,ie,js,je,ks,ke
    real(real64), intent(in) :: q(-hm:,-hm:,-hm:,:),qrhs(0:,0:,0:,:), &
      jacob(-hm:,-hm:,-hm:),a,b,cdt
    real(real64) :: left(3,air5_num_conservative),right(3,air5_num_conservative)
    real(real64) :: base(air5_num_conservative),correction(air5_num_conservative),ratio,sign_value
    integer :: i,j,k,direction,side,component,mask,species_mask

    diffusion_energy_ratio=1.0_real64
    do k=0,km
      do j=0,jm
        do i=0,im
          if(.not.air5_diffusion_updated_node(i,j,k,is,ie,js,je,ks,ke)) cycle
          call layered_air5_node_faces(i,j,k,dims,ntypes,left,right)
          base=a*transport_origin_state(i,j,k,:)+b*q(i,j,k,:)*jacob(i,j,k)+cdt*qrhs(i,j,k,:)
          ratio=1.0_real64
          do direction=1,3
            do side=1,2
              correction=0.0_real64
              do component=2,air5_num_conservative
                sign_value=1.0_real64
                if(component>=air5_idx_species_first .and. component<=air5_idx_species_last) sign_value=-1.0_real64
                if(side==1) then
                  correction(component)=-cdt*sign_value*left(direction,component)
                else
                  correction(component)=cdt*sign_value*right(direction,component)
                endif
              enddo
              ratio=min(ratio,air5_admissible_face_ratio(base,correction,.false.,mask,species_mask,.true.))
            enddo
          enddo
          diffusion_energy_ratio(i,j,k)=ratio
        enddo
      enddo
    enddo
    call dataswap(diffusion_energy_ratio)
  end subroutine limit_air5_diffusion_energy

  subroutine limit_air5_diffusive_fluxes(q,qrhs,jacob,deltat,rk_a,rk_b,rk_c, &
      rkstep,im,jm,km,hm,npdci,npdcj,npdck,is,ie,js,je,ks,ke)
    use mpi
    use validation_io, only: rhs_validation_requested,write_scalar_validation_snapshot
    use commvar, only: nstep,feqchkpt
    use parallel, only: dataswap,lio,mpirank
    integer, intent(in) :: rkstep,im,jm,km,hm,npdci,npdcj,npdck
    integer, intent(in) :: is,ie,js,je,ks,ke
    real(real64), intent(in) :: q(-hm:,-hm:,-hm:,:),jacob(-hm:,-hm:,-hm:)
    real(real64), intent(inout) :: qrhs(0:,0:,0:,:)
    real(real64), intent(in) :: deltat,rk_a,rk_b,rk_c
    real(real64) :: left_flux(3,air5_num_conservative)
    real(real64) :: right_flux(3,air5_num_conservative)
    real(real64) :: pminus(air5_num_species+1),base,ratio,cdt
    real(real64) :: theta_left,theta_right,df
    real(real64) :: base_state(air5_num_conservative)
    real(real64) :: face_correction(air5_num_conservative),rhs_sign
    real(real64) :: left_excess_flux,right_excess_flux
    real(real64) :: origin_excess,current_excess,rhs_excess
    real(real64) :: local_min_ratio,global_min_ratio,budget_ratio,roundoff_scale,flux_scale
    character(len=128) :: probe_value
    integer :: probe_node(4),probe_status,probe_ios
    integer :: dims(3),ntypes(3),i,j,k,species,component,direction,constraint_mask
    integer :: species_mask
    integer :: local_limited,global_limited,local_invalid,global_invalid,ierr
    logical :: report_diagnostics,probe_enabled,probe_point,layered

    dims=[im,jm,km]
    ntypes=[npdci,npdcj,npdck]
    cdt=rk_c*deltat
    layered=air5_layered_diffusion()
    report_diagnostics=nstep==0 .or. (feqchkpt>0 .and. mod(nstep,feqchkpt)==0)
    probe_enabled=.false.
    probe_node=-1
    if(rhs_validation_requested()) then
      call get_environment_variable('ASTR_AIR5_DIFFUSION_PROBE_NODE',probe_value,status=probe_status)
      if(probe_status/=1) then
        if(probe_status/=0) error stop 'invalid AIR5 diffusion probe node length'
        read(probe_value,*,iostat=probe_ios) probe_node
        if(probe_ios/=0 .or. any(probe_node<0)) &
          error stop 'AIR5 diffusion probe requires rank,i,j,k >= 0'
        probe_enabled=probe_node(1)==mpirank
        if(layered) error stop 'full-state diffusion probe is not valid for layered diffusion'
        if(probe_enabled .and. (probe_node(2)<is .or. probe_node(2)>ie .or. &
          probe_node(3)<js .or. probe_node(3)>je .or. &
          probe_node(4)<ks .or. probe_node(4)>ke)) &
          error stop 'AIR5 diffusion probe must select an updated local point'
      endif
    endif
    diffusion_ratio=1.0_real64
    if(rkstep==1) then
      do component=1,air5_num_conservative
        transport_origin_state(:,:,:,component)=q(0:im,0:jm,0:km,component)* &
          jacob(0:im,0:jm,0:km)
      enddo
      do species=1,air5_num_species
        transport_origin_species(:,:,:,species)= &
          q(0:im,0:jm,0:km,air5_idx_species_first+species-1)* &
          jacob(0:im,0:jm,0:km)
      enddo
      transport_origin_ev=q(0:im,0:jm,0:km,air5_idx_ev)* &
        jacob(0:im,0:jm,0:km)
    endif

    local_limited=0
    local_invalid=0
    local_min_ratio=1.0_real64
    do k=0,km
      do j=0,jm
        do i=0,im
          if(.not.air5_diffusion_updated_node(i,j,k,is,ie,js,je,ks,ke)) cycle
          call air5_node_face_fluxes(i,j,k,dims,ntypes,left_flux,right_flux)
          do component=1,air5_num_conservative
            base_state(component)=rk_a*transport_origin_state(i,j,k,component)+ &
              rk_b*q(i,j,k,component)*jacob(i,j,k)+cdt*qrhs(i,j,k,component)
          enddo
          pminus=0.0_real64
          do species=1,air5_num_species
            component=air5_idx_species_first+species-1
            do direction=1,3
              pminus(species)=pminus(species)+ &
                min(0.0_real64,cdt*left_flux(direction,component))+ &
                min(0.0_real64,-cdt*right_flux(direction,component))
            enddo
          enddo
          do direction=1,3
            left_excess_flux=left_flux(direction,air5_idx_ev)+ &
              dot_product(vibrational_floor_energy, &
                left_flux(direction,air5_idx_species_first:air5_idx_species_last))
            right_excess_flux=right_flux(direction,air5_idx_ev)+ &
              dot_product(vibrational_floor_energy, &
                right_flux(direction,air5_idx_species_first:air5_idx_species_last))
            pminus(air5_num_species+1)=pminus(air5_num_species+1)+ &
              min(0.0_real64,-cdt*left_excess_flux)+ &
              min(0.0_real64,cdt*right_excess_flux)
          enddo
          ratio=1.0_real64
          if(.not.air5_state_is_admissible(base_state)) local_invalid=1
          do species=1,air5_num_species
            component=air5_idx_species_first+species-1
            base=rk_a*transport_origin_species(i,j,k,species)+ &
              rk_b*q(i,j,k,component)*jacob(i,j,k)+cdt*qrhs(i,j,k,component)
            if(base<0.0_real64) then
              local_invalid=1
            elseif(pminus(species)<0.0_real64) then
              flux_scale=0.0_real64
              do direction=1,3
                flux_scale=flux_scale+abs(left_flux(direction,component))+ &
                  abs(right_flux(direction,component))
              enddo
              roundoff_scale=abs(rk_a*transport_origin_state(i,j,k,component))+ &
                abs(rk_b*q(i,j,k,component)*jacob(i,j,k))+ &
                cdt*(abs(qrhs(i,j,k,component))+flux_scale)
              ratio=min(ratio,air5_transport_species_ratio(base,pminus(species),roundoff_scale))
            endif
          enddo
          if(.not.layered) then
          origin_excess=transport_origin_ev(i,j,k)- &
            dot_product(vibrational_floor_energy,transport_origin_species(i,j,k,:))
          current_excess=air5_vibrational_excess(q(i,j,k,air5_idx_ev), &
            q(i,j,k,air5_idx_species_first:air5_idx_species_last))*jacob(i,j,k)
          rhs_excess=qrhs(i,j,k,air5_idx_ev)- &
            dot_product(vibrational_floor_energy, &
              qrhs(i,j,k,air5_idx_species_first:air5_idx_species_last))
          base=rk_a*origin_excess+rk_b*current_excess+cdt*rhs_excess
          if(base<0.0_real64) then
            local_invalid=1
          elseif(pminus(air5_num_species+1)<0.0_real64) then
            ratio=min(ratio,air5_interior_ratio(base/(-pminus(air5_num_species+1))))
          endif
          budget_ratio=ratio
          do direction=1,3
            face_correction=0.0_real64
            do component=2,air5_num_conservative
              rhs_sign=1.0_real64
              if(component>=air5_idx_species_first .and. &
                 component<=air5_idx_species_last) rhs_sign=-1.0_real64
              face_correction(component)=-cdt*rhs_sign*left_flux(direction,component)
            enddo
            ratio=min(ratio,air5_admissible_face_ratio(base_state,face_correction, &
              .false.,constraint_mask,species_mask))
            face_correction=0.0_real64
            do component=2,air5_num_conservative
              rhs_sign=1.0_real64
              if(component>=air5_idx_species_first .and. &
                 component<=air5_idx_species_last) rhs_sign=-1.0_real64
              face_correction(component)=cdt*rhs_sign*right_flux(direction,component)
            enddo
            ratio=min(ratio,air5_admissible_face_ratio(base_state,face_correction, &
              .false.,constraint_mask,species_mask))
          enddo
          endif
          ratio=max(0.0_real64,min(1.0_real64,ratio))
          probe_point=probe_enabled .and. all(probe_node(2:4)==[i,j,k])
          if(probe_point) call write_air5_diffusion_probe(base_state,left_flux,right_flux, &
            pminus,cdt,jacob(i,j,k),budget_ratio,ratio,probe_node,rkstep)
          diffusion_ratio(i,j,k)=ratio
          local_min_ratio=min(local_min_ratio,ratio)
          if(ratio<1.0_real64-1.0e-14_real64) local_limited=local_limited+1
        enddo
      enddo
    enddo
    call MPI_Allreduce(local_invalid,global_invalid,1,MPI_INTEGER,MPI_MAX, &
      MPI_COMM_WORLD,ierr)
    if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_invalid)
    if(global_invalid/=0) then
      if(local_invalid/=0) write(*,'(A,I0)') &
        'air5 transport baseline is outside the admissible domain at RK stage ',rkstep
      call MPI_Abort(MPI_COMM_WORLD,3,ierr)
    endif
    call dataswap(diffusion_ratio)

    if(layered) then
      call limit_air5_diffusion_energy(q,qrhs,jacob,rk_a,rk_b,cdt,im,jm,km,hm, &
        dims,ntypes,is,ie,js,je,ks,ke)
      call write_scalar_validation_snapshot('diffusion_species_ratio',diffusion_ratio)
      call write_scalar_validation_snapshot('diffusion_energy_ratio',diffusion_energy_ratio)
    endif

    do k=0,km
      do j=0,jm
        do i=0,im
          if(.not.air5_diffusion_updated_node(i,j,k,is,ie,js,je,ks,ke)) cycle
          call air5_node_face_fluxes(i,j,k,dims,ntypes,left_flux,right_flux)
          if(layered) call layered_air5_node_faces(i,j,k,dims,ntypes,left_flux,right_flux)
          do direction=1,3
            select case(direction)
            case(1)
              theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i-1,j,k))
              theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i+1,j,k))
            case(2)
              theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j-1,k))
              theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j+1,k))
            case(3)
              theta_left=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j,k-1))
              theta_right=min(diffusion_ratio(i,j,k),diffusion_ratio(i,j,k+1))
            end select
            if(layered) then
              select case(direction)
              case(1)
                theta_left=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i-1,j,k))
                theta_right=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i+1,j,k))
              case(2)
                theta_left=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i,j-1,k))
                theta_right=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i,j+1,k))
              case(3)
                theta_left=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i,j,k-1))
                theta_right=min(diffusion_energy_ratio(i,j,k),diffusion_energy_ratio(i,j,k+1))
              end select
            endif
            if(probe_enabled .and. all(probe_node(2:4)==[i,j,k])) &
              write(*,'(A,3(I0,1X),2(ES24.16,1X))') &
                'AIR5_DIFFUSION_PROBE shared step/stage/axis/theta=',nstep,rkstep, &
                direction,theta_left,theta_right
            do component=2,air5_num_conservative
              df=theta_right*right_flux(direction,component)- &
                theta_left*left_flux(direction,component)
              if(component>=air5_idx_species_first .and. &
                 component<=air5_idx_species_last) df=-df
              qrhs(i,j,k,component)=qrhs(i,j,k,component)+df
            enddo
          enddo
        enddo
      enddo
    enddo

    if(report_diagnostics) then
      call MPI_Allreduce(local_limited,global_limited,1,MPI_INTEGER,MPI_SUM, &
        MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      call MPI_Allreduce(local_min_ratio,global_min_ratio,1,MPI_DOUBLE_PRECISION, &
        MPI_MIN,MPI_COMM_WORLD,ierr)
      if(ierr/=MPI_SUCCESS) call MPI_Abort(MPI_COMM_WORLD,ierr,local_limited)
      if(lio .and. global_limited>0) write(*,'(A,I0,A,I0,A,ES12.4)') &
        'AIR5_DIFFUSION_LIMITER stage=',rkstep,' limited_points=',global_limited, &
        ' min_ratio=',global_min_ratio
    endif
  end subroutine limit_air5_diffusive_fluxes

  subroutine write_air5_diffusion_probe(base_state,left_flux,right_flux,pminus, &
      cdt,jacobian,budget_ratio,ratio,node,stage)
    use commvar, only: nstep
    real(real64), intent(in) :: base_state(air5_num_conservative)
    real(real64), intent(in) :: left_flux(3,air5_num_conservative),right_flux(3,air5_num_conservative)
    real(real64), intent(in) :: pminus(air5_num_species+1),cdt,jacobian,budget_ratio,ratio
    integer, intent(in) :: node(4),stage
    real(real64) :: correction(air5_num_conservative),trial(air5_num_conservative)
    real(real64) :: face_ratio,thermal_ratio,relaxed_ratio,sign_value
    integer :: direction,side,component,mask,species_mask,dummy_mask,dummy_species

    ! Read-only, single-node replay evidence; no trial is accepted by the solver.
    write(*,'(A,6(I0,1X))') 'AIR5_DIFFUSION_PROBE step/stage/rank/i/j/k=',nstep,stage,node
    write(*,'(A,11(ES24.16,1X))') 'AIR5_DIFFUSION_PROBE base_SI=',base_state/jacobian
    write(*,'(A,6(ES24.16,1X))') 'AIR5_DIFFUSION_PROBE negative_budget_SI=',pminus/jacobian
    trial=base_state
    relaxed_ratio=budget_ratio
    do direction=1,3
      do side=1,2
        correction=0.0_real64
        do component=2,air5_num_conservative
          sign_value=1.0_real64
          if(component>=air5_idx_species_first .and. component<=air5_idx_species_last) &
            sign_value=-1.0_real64
          if(side==1) then
            correction(component)=-cdt*sign_value*left_flux(direction,component)
          else
            correction(component)=cdt*sign_value*right_flux(direction,component)
          endif
        enddo
        face_ratio=air5_admissible_face_ratio(base_state,correction,.true.,mask,species_mask)
        thermal_ratio=air5_admissible_face_ratio(base_state,correction,.false., &
          dummy_mask,dummy_species,.true.)
        relaxed_ratio=min(relaxed_ratio,thermal_ratio)
        write(*,'(A,4(I0,1X),2(ES24.16,1X))') &
          'AIR5_DIFFUSION_PROBE face axis/side/mask/species/ratio/thermal=', &
          direction,side,mask,species_mask,face_ratio,thermal_ratio
        write(*,'(A,11(ES24.16,1X))') 'AIR5_DIFFUSION_PROBE correction_SI=',correction/jacobian
        trial=trial+correction
      enddo
    enddo
    write(*,'(A,3(ES24.16,1X))') 'AIR5_DIFFUSION_PROBE ratio budget/actual/relaxed=', &
      budget_ratio,ratio,relaxed_ratio
    write(*,'(A,11(ES24.16,1X))') 'AIR5_DIFFUSION_PROBE raw_trial_SI=',trial/jacobian
    write(*,'(A,L1)') 'AIR5_DIFFUSION_PROBE raw_trial_admissible=',air5_state_is_admissible(trial)
  end subroutine write_air5_diffusion_probe

  pure subroutine differentiate_air5_flux(f,df,dim,hm,ntype)
    integer, intent(in) :: dim,hm,ntype
    real(real64), intent(in) :: f(-hm:dim+hm,air5_num_conservative)
    real(real64), intent(out) :: df(0:dim,air5_num_conservative)
    integer :: i,component

    df=0.0_real64
    do component=2,air5_num_conservative
      select case(ntype)
      case(1)
        df(0,component)=-0.5_real64*f(2,component)+ &
          2.0_real64*f(1,component)-1.5_real64*f(0,component)
        df(1,component)=0.5_real64*(f(2,component)-f(0,component))
        df(2,component)=num2d3*(f(3,component)-f(1,component))- &
          num1d12*(f(4,component)-f(0,component))
        do i=3,dim
          df(i,component)=0.75_real64*(f(i+1,component)-f(i-1,component))- &
            0.15_real64*(f(i+2,component)-f(i-2,component))+ &
            num1d60*(f(i+3,component)-f(i-3,component))
        enddo
      case(2)
        do i=0,dim-3
          df(i,component)=0.75_real64*(f(i+1,component)-f(i-1,component))- &
            0.15_real64*(f(i+2,component)-f(i-2,component))+ &
            num1d60*(f(i+3,component)-f(i-3,component))
        enddo
        df(dim-2,component)=num2d3*(f(dim-1,component)-f(dim-3,component))- &
          num1d12*(f(dim,component)-f(dim-4,component))
        df(dim-1,component)=0.5_real64*(f(dim,component)-f(dim-2,component))
        df(dim,component)=0.5_real64*f(dim-2,component)- &
          2.0_real64*f(dim-1,component)+1.5_real64*f(dim,component)
      case(3)
        do i=0,dim
          df(i,component)=0.75_real64*(f(i+1,component)-f(i-1,component))- &
            0.15_real64*(f(i+2,component)-f(i-2,component))+ &
            num1d60*(f(i+3,component)-f(i-3,component))
        enddo
      case(4)
        df(0,component)=-0.5_real64*f(2,component)+ &
          2.0_real64*f(1,component)-1.5_real64*f(0,component)
        df(1,component)=0.5_real64*(f(2,component)-f(0,component))
        df(2,component)=num2d3*(f(3,component)-f(1,component))- &
          num1d12*(f(4,component)-f(0,component))
        do i=3,dim-3
          df(i,component)=0.75_real64*(f(i+1,component)-f(i-1,component))- &
            0.15_real64*(f(i+2,component)-f(i-2,component))+ &
            num1d60*(f(i+3,component)-f(i-3,component))
        enddo
        df(dim-2,component)=num2d3*(f(dim-1,component)-f(dim-3,component))- &
          num1d12*(f(dim,component)-f(dim-4,component))
        df(dim-1,component)=0.5_real64*(f(dim,component)-f(dim-2,component))
        df(dim,component)=0.5_real64*f(dim-2,component)- &
          2.0_real64*f(dim-1,component)+1.5_real64*f(dim,component)
      end select
    enddo
  end subroutine differentiate_air5_flux

  pure subroutine add_air5_diffusive_divergence(qrhs,df)
    real(real64), intent(inout) :: qrhs(:,:)
    real(real64), intent(in) :: df(:,:)

    ! air5_diffusive_flux returns Js=-rho*Ds*grad(Ys), so species RHS uses -div(Js).
    qrhs(:,air5_idx_momentum_first:air5_idx_total_energy)= &
      qrhs(:,air5_idx_momentum_first:air5_idx_total_energy)+ &
      df(:,air5_idx_momentum_first:air5_idx_total_energy)
    qrhs(:,air5_idx_species_first:air5_idx_species_last)= &
      qrhs(:,air5_idx_species_first:air5_idx_species_last)- &
      df(:,air5_idx_species_first:air5_idx_species_last)
    qrhs(:,air5_idx_ev)=qrhs(:,air5_idx_ev)+df(:,air5_idx_ev)
  end subroutine add_air5_diffusive_divergence

end module chemistry_flow_solver
