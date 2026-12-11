!+---------------------------------------------------------------------+
!| This module contains subroutines of applying boundary conditions.   |
!| ==============                                                      |
!| CHANGE RECORD                                                       |
!| -------------                                                       |
!| 13-02-2021: Created by J. Fang @ Warrington                         |
!+---------------------------------------------------------------------+
module bc
  use iso_fortran_env, only: int64
  use case_model_options, only: get_case_option
  use astr_precision, only: real_kind,clock_kind
  use boundary_high_order, only: high_order_boundary_enabled,boundary_derivative6, &
    boundary_neumann7,boundary_incoming_rate7,boundary_normal_terms6,high_order_wall_enabled, &
    high_order_adiabatic_wall_enabled,high_order_slip_wall_enabled,high_order_wall_axis, &
    boundary_temperature5,boundary_temperature_rhs5,boundary_wall_temperature7,boundary_noslip_rhs7
  !
  use constdef
  use parallel,only: lio,mpistop,mpirank,mpirankname,irk,jrk,krk,      &
                     irkm,jrkm,krkm,ig0,kg0,pmax,ptime,bcast
  use commvar, only: hm,im,jm,km,ka,uinf,vinf,winf,pinf,roinf,tinf,ndims, &
                     num_species,flowtype,gamma,numq,npdci,npdcj,      &
                     npdck,is,ie,js,je,ks,ke,xmin,xmax,ymin,ymax,      &
                     zmin,zmax,time,num_modequ,ltimrpt,spcinf,const2,  &
                     const6
  use commarray, only : x,dxi,jacob,prs,vel,tmp,rho,spc,q,qrhs,        &
                        bnorm_i0,bnorm_im,bnorm_j0,bnorm_jm,           &
                        bnorm_k0,bnorm_km
  use tecio
  use stlaio,  only: get_unit
  !
  implicit none
  private :: real_kind,clock_kind
  private :: high_order_boundary_enabled,boundary_derivative6,boundary_neumann7,boundary_incoming_rate7
  !
  integer :: ninflowslice
  real(real_kind) :: pout
  real(real_kind) :: uinf_j0,uinf_jm
  integer :: bctype(6)
  real(real_kind) :: twall(6),xrhjump,angshk,xslip
  character(len=4) :: turbinf='none'
  integer,parameter :: NSCBC_FARFIELD_POLICY_COMPATIBILITY=0
  integer,parameter :: NSCBC_FARFIELD_POLICY_TARGET_RELAXATION=1
  integer,parameter :: NSCBC_FARFIELD_POLICY_NONREFLECTING=2
  integer,parameter :: NSCBC_FARFIELD_POLICY_GRCBC=3
  integer,save :: nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_COMPATIBILITY
  logical,save :: nscbc_farfield_configured=.false.
  logical,save :: nscbc_farfield_incoming_only=.false.
  logical,save :: nscbc_farfield_sbli_shock=.false.
  logical,save :: nscbc52_prediff_rhs_ready=.false.
  real(real_kind),save :: nscbc_farfield_rho_target,nscbc_farfield_u_target,   &
                  nscbc_farfield_v_target,nscbc_farfield_w_target,     &
                  nscbc_farfield_t_target
  real(real_kind),save :: nscbc_farfield_shock_x=0.e0_real_kind,                         &
                  nscbc_farfield_shock_angle=0.e0_real_kind
  logical,save :: wall_blowing_configured=.false.
  logical,save :: wall_blowing_legacy_random=.false.
  logical,save :: profile_inflow_configured=.false.
  logical,save :: profile_inflow_mach_pressure=.false.
  real(real_kind),save :: wall_blowing_amplitude=0.e0_real_kind,wall_blowing_beta=1.e0_real_kind,  &
                  wall_blowing_xa=0.e0_real_kind,wall_blowing_xb=0.e0_real_kind,           &
                  wall_blowing_xc=0.e0_real_kind
  real(real_kind),save :: wall_blowing_phase(15)=0.e0_real_kind
  integer,save :: wall_blowing_nmod_t=0,wall_blowing_nmod_z=0
  real(real_kind),allocatable,private :: compact_stage_wall_velocity(:,:)
#ifdef ASTR_BUILD_TESTING
  real(real_kind),allocatable,private :: h1_outlet_filter_theta(:,:)
#endif
  !+---------------------+---------------------------------------------+
  !|              bctype | define type of boundary condition.          |
  !|               twall | wall temperature.                           |
  !|             turbinf | method of generating inflow turbulence.     |
  !+---------------------+---------------------------------------------+
  real(real_kind),allocatable :: rho_in(:,:),vel_in(:,:,:),tmp_in(:,:),        &
                         prs_in(:,:),spc_in(:,:,:)
  real(real_kind),allocatable :: nscbc52_prediff_rhs(:,:,:)
  real(real_kind),allocatable :: rho_prof(:),vel_prof(:,:),tmp_prof(:),        &
                         prs_prof(:),spc_prof(:,:)
  real(real_kind),allocatable :: rho_far(:),vel_far(:,:),tmp_far(:),           & 
                         prs_far(:),spc_far(:,:)
  real(real_kind),allocatable,dimension(:,:,:) :: bvec_i0,bvec_im,             &
                                          bvec_j0,bvec_jm,             &
                                          bvec_k0,bvec_km
  real(real_kind),allocatable,target :: flowvarins(:,:,:,:),timeins(:)
  integer(int64),private,save :: inflow_last_step=-1
  logical,private,save :: inflow_load_initial=.true.
  logical,private,save :: inflow_first_call=.true.
  !
  contains
  !
  subroutine configure_high_order_boundary()
    use astr_precision, only: numerical_precision
    use boundary_high_order, only: high_order_boundary_enabled
#ifdef ASTR_BUILD_TESTING
    use boundary_high_order, only: h1_internal_candidate,h1_near_candidate,h1_blend_candidate,h1_stage_budget_candidate, &
      h1_outlet_filter_candidate,h1_inlet_limited_candidate,h1_inlet_compatible_candidate,h1_compression_sensor_candidate, &
      h1_metric_eps_candidate
#endif
    use commvar, only: conschm,difschm,recon_schem,bfacmpld,lcomb,nondimen,lfilter,diffterm,ia,ja
    implicit none
#ifdef ASTR_BUILD_TESTING
    character(32) :: variant
    integer :: variant_status
    h1_internal_candidate=.false.;h1_near_candidate=.false.
    h1_blend_candidate=.false.
    h1_stage_budget_candidate=.false.
    h1_outlet_filter_candidate=.false.
    h1_inlet_limited_candidate=.false.
    h1_inlet_compatible_candidate=.false.
    h1_compression_sensor_candidate=.false.
    h1_metric_eps_candidate=.false.
#endif
    call configure_high_order_wall()
    high_order_boundary_enabled=.false.
    if(bctype(1)/=11.or.bctype(2)/=22.or.bctype(4)/=52) return
    if(.not.nscbc_farfield_grcbc_enabled()) return
    high_order_boundary_enabled=numerical_precision=='fp64'.and.flowtype=='bl'.and.ndims==3.and. &
      numq==5.and..not.lcomb.and.nondimen.and..not.lfilter.and.ia>=7.and.ja>=7.and. &
      conschm=='743e'.and.difschm=='643e'.and.recon_schem==5.and. &
      abs(bfacmpld-0.1e0_real_kind)<=8.e0_real_kind*epsilon(1.e0_real_kind).and. &
      (all(bctype==[11,22,41,52,1,1]).or.(all(bctype==[11,22,421,52,1,1]).and..not.diffterm))
    if(lio.and.high_order_boundary_enabled) write(*,'(a)') ' ** sbli-grcbc-h1 high-order boundary chain'
#ifdef ASTR_BUILD_TESTING
    if(high_order_boundary_enabled) then
      call get_environment_variable('ASTR_VALIDATION_H1_VARIANT',variant,status=variant_status)
      if(variant_status==0.and.len_trim(variant)>0) then
        select case(trim(variant))
        case('legacy')
        case('internal-only')
          h1_internal_candidate=.true.
        case('near-only')
          h1_near_candidate=.true.
        case('both')
          h1_internal_candidate=.true.;h1_near_candidate=.true.
        case('continuous','admissible','admissible-filter','inlet-limited','inlet-compatible', &
             'inlet-compression','inlet-compression-metric')
          block
            use commvar, only: shkcrt,lchardecomp
            if(.not.lchardecomp) error stop 'H1 continuous candidate requires the shock-sensor path'
            if(shkcrt<=0.e0_real_kind) error stop 'H1 continuous candidate requires a positive sensor threshold'
          end block
          h1_blend_candidate=.true.
          if(trim(variant)/='continuous') then
            h1_stage_budget_candidate=.true.
          endif
          h1_outlet_filter_candidate=trim(variant)=='admissible-filter'.or.trim(variant)=='inlet-limited'.or. &
            trim(variant)=='inlet-compatible'.or.trim(variant)=='inlet-compression'.or. &
            trim(variant)=='inlet-compression-metric'
          h1_inlet_limited_candidate=trim(variant)=='inlet-limited'
          h1_inlet_compatible_candidate=trim(variant)=='inlet-compatible'.or.trim(variant)=='inlet-compression'.or. &
            trim(variant)=='inlet-compression-metric'
          h1_compression_sensor_candidate=trim(variant)=='inlet-compression'.or.trim(variant)=='inlet-compression-metric'
          h1_metric_eps_candidate=trim(variant)=='inlet-compression-metric'
        case default
          error stop 'Unknown test-only ASTR_VALIDATION_H1_VARIANT'
        end select
        if(lio) write(*,'(2a)') 'H1_DIAGNOSTIC_VARIANT ',trim(variant)
      endif
    endif
#endif
  end subroutine configure_high_order_boundary

#ifdef ASTR_BUILD_TESTING
  subroutine write_h1_outlet_filter_validation()
    use boundary_high_order, only: h1_outlet_filter_candidate
    use validation_io, only: write_physical_scalar_validation_snapshot
    real(real_kind),allocatable :: values(:,:,:)
    if(.not.h1_outlet_filter_candidate) return
    allocate(values(0:im,0:jm,0:km)); values=1.e0_real_kind
    if(irk==irkm) values(im,:,:)=h1_outlet_filter_theta
    call write_physical_scalar_validation_snapshot('outlet_filter_theta',values)
  end subroutine write_h1_outlet_filter_validation
#endif

  subroutine configure_high_order_wall()
    use keep_sbp63_runtime, only: configure_keep_sbp63
    use astr_precision, only: numerical_precision
    use numerical_forms, only: convection_form
    use commvar, only: conschm,difschm,rkscheme,lcomb,nondimen,lfilter,diffterm, &
      lihomo,ljhomo,lkhomo,turbmode
    implicit none
    character(32) :: mode
    integer :: status,axis,kind,expected(6)
    logical :: homogeneous(3)
    high_order_wall_enabled=.false.
    high_order_adiabatic_wall_enabled=.false.
    high_order_slip_wall_enabled=.false.
    high_order_wall_axis=2
    call get_case_option('high_order_wall_mode',mode,status=status)
    if(status==1.or.trim(mode)=='off'.or.trim(mode)=='') return
    if(status==0.and.(trim(mode)=='keep_sbp63'.or.trim(mode)=='keep_sbp63_pair')) then
      call configure_keep_sbp63(bctype,twall(3:4),trim(mode)=='keep_sbp63_pair')
      return
    endif
    if(status/=0.or.trim(mode)/='hermite7') error stop 'Unknown ASTR_HIGH_ORDER_WALL_MODE'
    if(convection_form=='keep') error stop 'KEEP Hermite7 wall coupling is not implemented; use the low-order wall mode'
    homogeneous=[lihomo,ljhomo,lkhomo]
    if(count(.not.homogeneous)/=1) error stop 'Hermite7 wall requires one physical axis'
    axis=maxloc(merge(0,1,homogeneous),dim=1)
    kind=bctype(2*axis-1);expected=1;expected(2*axis-1:2*axis)=kind
    if(numerical_precision/='fp64'.or.ndims/=3.or. &
       numq/=5.or.num_species/=0.or.num_modequ/=0.or.lcomb.or..not.nondimen.or. &
       conschm/='643e'.or.difschm/='643e'.or.rkscheme/='rk3'.or..not.diffterm.or. &
       turbmode/='none'.or.any(bctype/=expected).or. &
       .not.(kind==41.or.(kind==42.and.axis<=2).or.(kind==421.and.axis==2)).or. &
       .not.((flowtype=='channel'.and.axis==2).or.(flowtype=='tgv'.and.kind/=421))) &
      error stop 'Hermite7 wall requires FP64 643e/RK3 and one supported wall axis'
    high_order_wall_enabled=.true.
    high_order_wall_axis=axis
    high_order_adiabatic_wall_enabled=kind==42.or.kind==421
    high_order_slip_wall_enabled=kind==421
    if(lio.and.lfilter) write(*,'(a)') ' ** high-order wall filter: local-f6-v1 (FP64 Cartesian subset)'
    if(lio) then
      if(flowtype=='tgv') then
        write(*,'(a,i0,a,i0)') ' ** Cartesian Hermite7 wall axis=',axis,' bctype=',kind
      elseif(high_order_slip_wall_enabled) then
        write(*,'(a)') ' ** channel-slip-p6t7-v1: dynamic density, Neumann velocity and temperature projection'
      elseif(high_order_adiabatic_wall_enabled) then
        write(*,'(a)') ' ** channel-adiabatic-p6t7-v1: dynamic density, Neumann temperature projection'
      else
        write(*,'(a)') ' ** channel-wall-h7-v1: dynamic density, Hermite pressure gradient'
      endif
    endif
  end subroutine configure_high_order_wall

  subroutine validate_high_order_wall_geometry()
    use commvar, only: lfilter
    implicit none
    real(real_kind) :: reference(3),tolerance,off_diagonal
    integer :: a,b,extent(3),rank_position(3),last_rank(3),axis
    if(.not.high_order_wall_enabled) return
    axis=high_order_wall_axis;extent=[im,jm,km];rank_position=[irk,jrk,krk];last_rank=[irkm,jrkm,krkm]
    if((rank_position(axis)==0.or.rank_position(axis)==last_rank(axis)).and.extent(axis)<7) &
      error stop 'Hermite7 wall needs eight physical normal nodes'
    if(high_order_adiabatic_wall_enabled.and. &
       (rank_position(axis)==0.or.rank_position(axis)==last_rank(axis)).and.extent(axis)<8) &
      error stop 'Adiabatic Hermite7 wall requires seven strictly interior normal nodes'
    if(lfilter.and.last_rank(axis)==0.and.extent(axis)<8) &
      error stop 'High-order wall filter requires nine global normal nodes'
    reference=[dxi(0,0,0,1,1),dxi(0,0,0,2,2),dxi(0,0,0,3,3)]
    tolerance=256.e0_real_kind*epsilon(1.e0_real_kind)*max(1.e0_real_kind,maxval(abs(reference)))*max(im,jm,km)
    off_diagonal=0.e0_real_kind
    do a=1,3
      if(maxval(abs(dxi(0:im,0:jm,0:km,a,a)-reference(a)))>tolerance) &
        error stop 'Hermite7 wall first gate requires uniform Cartesian metrics'
      do b=1,3
        if(a/=b) off_diagonal=max(off_diagonal,maxval(abs(dxi(0:im,0:jm,0:km,a,b))))
      enddo
    enddo
    if(off_diagonal>tolerance.or.minval(reference)<=0.e0_real_kind) &
      error stop 'Hermite7 wall first gate requires positive Cartesian axes'
    call configure_wall_blowing()
    if(abs(wall_blowing_amplitude)>1.e-10_real_kind) &
      error stop 'Hermite7 wall first gate excludes blowing'
  end subroutine validate_high_order_wall_geometry

  subroutine apply_high_order_wall_state(ndir)
    implicit none
    integer,intent(in),optional :: ndir
    integer :: side,j,i,k,s,target,orientation
    real(real_kind) :: temperature,pressure,line(7),velocity_line(7,2),wall_velocity(3)
    if(.not.high_order_wall_enabled) return
    if(high_order_wall_axis/=2) then
      call apply_high_order_other_wall(.false.,ndir)
      return
    endif
    do side=1,2
      if(present(ndir)) then
        if(ndir/=side+2) cycle
      endif
      if(side==1.and.jrk/=0) cycle
      if(side==2.and.jrk/=jrkm) cycle
      j=0;orientation=1
      if(side==2) then
        j=jm;orientation=-1
      endif
      if(.not.high_order_adiabatic_wall_enabled) temperature=twall(side+2)
      do k=0,km
        do i=0,im
          wall_velocity=0.e0_real_kind
          if(high_order_adiabatic_wall_enabled) then
            do s=1,7
              target=j+orientation*s
              line(s)=boundary_temperature5(q(i,target,k,1:5),const2,const6)
              if(high_order_slip_wall_enabled) then
                velocity_line(s,1)=q(i,target,k,2)/q(i,target,k,1)
                velocity_line(s,2)=q(i,target,k,4)/q(i,target,k,1)
              endif
            enddo
            temperature=boundary_neumann7(line,0.e0_real_kind)
            if(high_order_slip_wall_enabled) then
              wall_velocity(1)=boundary_neumann7(velocity_line(:,1),0.e0_real_kind)
              wall_velocity(3)=boundary_neumann7(velocity_line(:,2),0.e0_real_kind)
            endif
          endif
          rho(i,j,k)=q(i,j,k,1)
          pressure=rho(i,j,k)*temperature/const2
          prs(i,j,k)=pressure;tmp(i,j,k)=temperature;vel(i,j,k,:)=wall_velocity
          q(i,j,k,2:4)=rho(i,j,k)*wall_velocity
          q(i,j,k,5)=pressure*const6+0.5e0_real_kind*rho(i,j,k)*sum(wall_velocity**2)
        enddo
      enddo
    enddo
  end subroutine apply_high_order_wall_state

  subroutine apply_high_order_wall_rhs()
    implicit none
    integer :: side,j,i,k,s,target,axis,offset,point(3),component
    real(real_kind) :: flux(0:7),orientation,temperature,density_rhs,thermal_rate(7),wall_rate
    real(real_kind) :: velocity_rate(7,2),wall_velocity(3),wall_velocity_rate(3),momentum_divergence
    real(real_kind) :: weights(3),forward,backward,local_density_rhs,local_momentum_rhs
    if(.not.high_order_wall_enabled) return
    if(high_order_wall_axis/=2) then
      call apply_high_order_other_wall(.true.)
      return
    endif
    do side=1,2
      if(side==1.and.jrk/=0) cycle
      if(side==2.and.jrk/=jrkm) cycle
      j=0;orientation=1.e0_real_kind
      if(side==2) then
        j=jm;orientation=-1.e0_real_kind
      endif
      if(.not.high_order_adiabatic_wall_enabled) temperature=twall(side+2)
      do k=0,km
        do i=0,im
          do s=0,7
            target=s
            if(side==2) target=jm-s
            flux(s)=jacob(i,target,k)*q(i,target,k,3)*dxi(i,target,k,2,2)
          enddo
          density_rhs=qrhs(i,j,k,1)-orientation*boundary_derivative6(flux,0)
          if(high_order_slip_wall_enabled) then
            weights=[0.75e0_real_kind,-0.15e0_real_kind,num1d60]
            do axis=1,3,2
              momentum_divergence=0.e0_real_kind
              do offset=1,3
                point=[i,j,k];point(axis)=point(axis)+offset
                forward=jacob(point(1),point(2),point(3))*q(point(1),point(2),point(3),axis+1)* &
                  dxi(point(1),point(2),point(3),axis,axis)
                point(axis)=point(axis)-2*offset
                backward=jacob(point(1),point(2),point(3))*q(point(1),point(2),point(3),axis+1)* &
                  dxi(point(1),point(2),point(3),axis,axis)
                momentum_divergence=momentum_divergence+weights(offset)*(forward-backward)
              enddo
              density_rhs=density_rhs-momentum_divergence
            enddo
          endif
          wall_rate=0.e0_real_kind
          wall_velocity=0.e0_real_kind;wall_velocity_rate=0.e0_real_kind
          if(high_order_adiabatic_wall_enabled) then
            temperature=boundary_temperature5(q(i,j,k,1:5),const2,const6)
            do s=1,7
              target=j+int(orientation)*s
              thermal_rate(s)=boundary_temperature_rhs5(q(i,target,k,1:5), &
                qrhs(i,target,k,1:5)/jacob(i,target,k),const2,const6)
              if(high_order_slip_wall_enabled) then
                local_density_rhs=qrhs(i,target,k,1)/jacob(i,target,k)
                do component=1,2
                  axis=2*component
                  local_momentum_rhs=qrhs(i,target,k,axis)/jacob(i,target,k)
                  velocity_rate(s,component)=(local_momentum_rhs- &
                    q(i,target,k,axis)/q(i,target,k,1)*local_density_rhs)/q(i,target,k,1)
                enddo
              endif
            enddo
            wall_rate=boundary_neumann7(thermal_rate,0.e0_real_kind)
            if(high_order_slip_wall_enabled) then
              wall_velocity=q(i,j,k,2:4)/q(i,j,k,1)
              wall_velocity_rate(1)=boundary_neumann7(velocity_rate(:,1),0.e0_real_kind)
              wall_velocity_rate(3)=boundary_neumann7(velocity_rate(:,2),0.e0_real_kind)
            endif
          endif
          qrhs(i,j,k,1)=density_rhs
          qrhs(i,j,k,2:4)=0.e0_real_kind
          qrhs(i,j,k,5)=density_rhs*temperature/const2*const6
          if(high_order_adiabatic_wall_enabled) qrhs(i,j,k,5)= &
            (temperature*density_rhs+q(i,j,k,1)*wall_rate*jacob(i,j,k))*const6/const2
          if(high_order_slip_wall_enabled) then
            qrhs(i,j,k,2:4)=wall_velocity*density_rhs+q(i,j,k,1)*wall_velocity_rate*jacob(i,j,k)
            qrhs(i,j,k,3)=0.e0_real_kind
            qrhs(i,j,k,5)=qrhs(i,j,k,5)+0.5e0_real_kind*sum(wall_velocity**2)*density_rhs+ &
              q(i,j,k,1)*sum(wall_velocity*wall_velocity_rate)*jacob(i,j,k)
          endif
        enddo
      enddo
    enddo
  end subroutine apply_high_order_wall_rhs

  subroutine apply_high_order_other_wall(rhs_mode,ndir)
    logical,intent(in) :: rhs_mode
    integer,intent(in),optional :: ndir
    integer :: axis,side,face,node,orientation,a,b,s,point(3),base(3),extent(3),plane(2), &
      rank_position(3),last_rank(3)
    real(real_kind) :: state(5,0:7),rates(5,1:7),jacobian(0:7),metric(0:7),result(5),fixed_t,t,p
    axis=high_order_wall_axis;extent=[im,jm,km]
    rank_position=[irk,jrk,krk];last_rank=[irkm,jrkm,krkm]
    plane=[jm,km]
    if(axis==3) plane=[im,jm]
    do side=1,2
      face=2*axis+side-2
      if(present(ndir)) then
        if(ndir/=face) cycle
      endif
      if(side==1.and.rank_position(axis)/=0) cycle
      if(side==2.and.rank_position(axis)/=last_rank(axis)) cycle
      node=0;orientation=1
      if(side==2) then
        node=extent(axis);orientation=-1
      endif
      fixed_t=0.e0_real_kind
      if(.not.high_order_adiabatic_wall_enabled) fixed_t=twall(face)
      do b=0,plane(2)
      do a=0,plane(1)
        base=[node,a,b]
        if(axis==3) base=[a,b,node]
        rates=0.e0_real_kind
        do s=0,7
          point=base;point(axis)=node+orientation*s
          state(:,s)=q(point(1),point(2),point(3),1:5)
          jacobian(s)=jacob(point(1),point(2),point(3))
          metric(s)=dxi(point(1),point(2),point(3),axis,axis)
          if(rhs_mode.and.s>0.and.high_order_adiabatic_wall_enabled) &
            rates(:,s)=qrhs(point(1),point(2),point(3),1:5)/jacobian(s)
        enddo
        if(rhs_mode) then
          call boundary_noslip_rhs7(state,rates,jacobian,metric,axis,orientation,fixed_t,const2,const6, &
            high_order_adiabatic_wall_enabled,qrhs(base(1),base(2),base(3),1),result)
          qrhs(base(1),base(2),base(3),1:5)=result
        else
          t=boundary_wall_temperature7(state,fixed_t,const2,const6,high_order_adiabatic_wall_enabled)
          p=state(1,0)*t/const2
          rho(base(1),base(2),base(3))=state(1,0)
          prs(base(1),base(2),base(3))=p;tmp(base(1),base(2),base(3))=t
          vel(base(1),base(2),base(3),:)=0.e0_real_kind
          q(base(1),base(2),base(3),2:4)=0.e0_real_kind
          q(base(1),base(2),base(3),5)=p*const6
        endif
      enddo
      enddo
    enddo
  end subroutine apply_high_order_other_wall

  subroutine configure_profile_inflow
    implicit none
    character(len=32) :: mode
    integer :: i,ich,env_status,env_length

    if(profile_inflow_configured) return

    if(mpirank==0) then
      mode='complete_state'
      call get_case_option('profile_inflow_mode',mode,   &
                                    length=env_length,status=env_status)
      if(env_status/=0 .or. env_length<=0) mode='complete_state'
      do i=1,len_trim(mode)
        ich=iachar(mode(i:i))
        if(ich>=iachar('A') .and. ich<=iachar('Z'))                    &
             mode(i:i)=achar(ich+iachar('a')-iachar('A'))
      enddo

      select case(trim(mode))
      case('complete_state')
        profile_inflow_mach_pressure=.false.
      case('mach_pressure')
        profile_inflow_mach_pressure=.true.
      case default
        stop 'ASTR_PROFILE_INFLOW_MODE must be complete_state or mach_pressure'
      end select
    endif

    call bcast(profile_inflow_mach_pressure)
    if(lio) then
      if(profile_inflow_mach_pressure) then
        write(*,'(A)') ' ** profile inflow mode: mach_pressure'
      else
        write(*,'(A)') ' ** profile inflow mode: complete_state'
      endif
    endif
    profile_inflow_configured=.true.
  end subroutine configure_profile_inflow
  !
  logical function profile_inflow_mach_pressure_enabled()
    implicit none

    call configure_profile_inflow
    profile_inflow_mach_pressure_enabled=profile_inflow_mach_pressure
  end function profile_inflow_mach_pressure_enabled
  !
  subroutine configure_wall_blowing(air5_wall)
    use commvar, only: lrestart
    use output_input_resources, only: wall_source_path
    implicit none
    logical,intent(in),optional :: air5_wall
    integer :: fh,i,ich,env_status,env_length
    logical :: lexist,air5_profile
    character(len=1400) :: filewbs,filephase
    character(len=32) :: mode

    if(wall_blowing_configured) return
    air5_profile=.false.
    if(present(air5_wall)) air5_profile=air5_wall

    if(mpirank==0) then
      mode='current'
      call get_case_option('wall_blowing_mode',mode, &
                                    length=env_length,status=env_status)
      if(env_status==1 .or. env_length==0) then
        mode='current'
      elseif(env_status/=0) then
        stop 'ASTR_WALL_BLOWING_MODE is invalid or too long'
      endif
      do i=1,len_trim(mode)
        ich=iachar(mode(i:i))
        if(ich>=iachar('A') .and. ich<=iachar('Z')) &
          mode(i:i)=achar(ich+iachar('a')-iachar('A'))
      enddo
      select case(trim(mode))
      case('current')
        wall_blowing_legacy_random=.false.
      case('legacy_random')
        wall_blowing_legacy_random=.true.
      case default
        stop 'ASTR_WALL_BLOWING_MODE must be current or legacy_random'
      end select
      filewbs=wall_source_path('datin/wallbs.dat')
      inquire(file=trim(filewbs),exist=lexist)
      if(lexist) then
        fh=get_unit()
        open(fh,file=trim(filewbs),action='read')
        read(fh,*)
        read(fh,*)
        read(fh,*)wall_blowing_amplitude,wall_blowing_beta,             &
                   wall_blowing_xa,wall_blowing_xb,wall_blowing_xc
        read(fh,*)
        read(fh,*)wall_blowing_nmod_t,wall_blowing_nmod_z
        close(fh)

        if(wall_blowing_nmod_t>0 .and. .not.wall_blowing_legacy_random) then
          filephase=wall_source_path('datin/wallbs_phase.dat')
          inquire(file=trim(filephase),exist=lexist)
          if(.not.lexist) stop 'modal wall blowing requires datin/wallbs_phase.dat'
          fh=get_unit()
          open(fh,file=trim(filephase),action='read')
          read(fh,*)wall_blowing_phase
          close(fh)
          if(any(wall_blowing_phase<0.e0_real_kind) .or.                         &
             any(wall_blowing_phase>1.e0_real_kind)) then
            stop 'wallbs_phase.dat values must lie in [0,1]'
          endif
        endif

        print*,' >> ',trim(filewbs)
        print*,' ------------- wall blowing & suction parameters -------------'
        write(*,"(38x,A,1X,F12.5)")'  amplitude:',wall_blowing_amplitude
        write(*,"(38x,A,1X,F12.5)")'  frequency:',wall_blowing_beta
        write(*,"(23x,3(A,1X,F12.5))")'   x extent:',wall_blowing_xa, &
             ' ~',wall_blowing_xb,' ~',wall_blowing_xc
        write(*,"(42x,(A,1X,I0))")'    temporal modes:',wall_blowing_nmod_t
        write(*,"(42x,(A,1X,I0))")'    spanwise modes:',wall_blowing_nmod_z
        print*,'  positive amplitude acts along the inward physical normal'
        if(wall_blowing_legacy_random) &
          print*,'  forcing mode: legacy_random (new sample on each wall call)'
        print*,' --------------------------------------------------------------'
      endif
    endif

    call bcast(wall_blowing_legacy_random)
    call bcast(wall_blowing_amplitude)
    call bcast(wall_blowing_beta)
    call bcast(wall_blowing_xa)
    call bcast(wall_blowing_xb)
    call bcast(wall_blowing_xc)
    call bcast(wall_blowing_nmod_t)
    call bcast(wall_blowing_nmod_z)
    call bcast(wall_blowing_phase)
    if(wall_blowing_legacy_random) then
      if(ndims/=3.or.bctype(3)/=41.or. &
        .not.((trim(flowtype)=='bl'.and.numq==5).or.(air5_profile.and.trim(flowtype)=='air5hbl'.and.numq==11))) &
        stop 'legacy_random wall forcing requires a 3D bl or AIR5 HBL with lower bc41'
      if(lrestart) stop 'legacy_random restart requires RNG state support; not yet admitted'
      if(wall_blowing_xa>=wall_blowing_xb .or. &
         wall_blowing_xb>=wall_blowing_xc .or. wall_blowing_nmod_z<1) &
        stop 'legacy_random requires xa < xb < xc and nmod_z >= 1'
    endif
    if(abs(wall_blowing_amplitude)>1.e-10_real_kind) then
      if(wall_blowing_nmod_t>0 .and. .not.wall_blowing_legacy_random) then
        if(wall_blowing_nmod_t>5 .or. wall_blowing_nmod_z<1 .or.      &
           wall_blowing_nmod_z>10) then
          stop 'modal wall blowing supports 1:5 temporal and 1:10 spanwise modes'
        endif
        if(wall_blowing_xa>=wall_blowing_xb) then
          stop 'modal wall blowing requires xa < xb'
        endif
      elseif(wall_blowing_xa>=wall_blowing_xb .or.                    &
             wall_blowing_xb>=wall_blowing_xc) then
        stop 'wallbs.dat requires xa < xb < xc for nmod_t=0'
      endif
    endif
    wall_blowing_configured=.true.
  end subroutine configure_wall_blowing
  !
  subroutine configure_nscbc_farfield
    implicit none
    character(len=32) :: mode
    integer :: i,ich,env_status,env_length

    if(nscbc_farfield_configured) return

    if(mpirank==0) then
      mode='compatibility'
      call get_case_option('nscbc_farfield_mode',mode,    &
                                    length=env_length,status=env_status)
      if(env_status/=0 .or. env_length<=0) mode='compatibility'
      do i=1,len_trim(mode)
        ich=iachar(mode(i:i))
        if(ich>=iachar('A') .and. ich<=iachar('Z'))                     &
             mode(i:i)=achar(ich+iachar('a')-iachar('A'))
      enddo

      select case(trim(mode))
      case('compatibility')
        nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_COMPATIBILITY
        nscbc_farfield_incoming_only=.false.
        nscbc_farfield_sbli_shock=.false.
      case('incoming_only')
        nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_TARGET_RELAXATION
        nscbc_farfield_incoming_only=.true.
        nscbc_farfield_sbli_shock=.false.
      case('sbli_shock')
        nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_TARGET_RELAXATION
        nscbc_farfield_incoming_only=.true.
        nscbc_farfield_sbli_shock=.true.
      case('sbli_grcbc')
        nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_GRCBC
        nscbc_farfield_incoming_only=.true.
        nscbc_farfield_sbli_shock=.true.
      case('nonreflecting')
        nscbc_farfield_policy=NSCBC_FARFIELD_POLICY_NONREFLECTING
        nscbc_farfield_incoming_only=.false.
        nscbc_farfield_sbli_shock=.false.
      case default
        stop 'ASTR_NSCBC_FARFIELD_MODE must be compatibility, incoming_only, sbli_shock, sbli_grcbc, or nonreflecting'
      end select

      nscbc_farfield_rho_target=roinf
      nscbc_farfield_u_target=uinf
      nscbc_farfield_v_target=vinf
      nscbc_farfield_w_target=winf
      nscbc_farfield_t_target=tinf
      if(nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_TARGET_RELAXATION.or. &
         nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_GRCBC) then
        call read_nscbc_farfield_real('nscbc_farfield_rho',            &
                                      nscbc_farfield_rho_target)
        call read_nscbc_farfield_real('nscbc_farfield_u',              &
                                      nscbc_farfield_u_target)
        call read_nscbc_farfield_real('nscbc_farfield_v',              &
                                      nscbc_farfield_v_target)
        call read_nscbc_farfield_real('nscbc_farfield_w',              &
                                      nscbc_farfield_w_target)
        call read_nscbc_farfield_real('nscbc_farfield_t',              &
                                      nscbc_farfield_t_target)
        if(nscbc_farfield_rho_target<=0.e0_real_kind .or.                          &
           nscbc_farfield_t_target<=0.e0_real_kind) then
          stop 'NSCBC farfield target rho and T must be positive'
        endif
        if(nscbc_farfield_sbli_shock) then
          call read_nscbc_farfield_real('nscbc_farfield_shock_x',      &
                                        nscbc_farfield_shock_x)
          call read_nscbc_farfield_real(                               &
               'nscbc_farfield_shock_angle_deg',                      &
               nscbc_farfield_shock_angle)
          if(nscbc_farfield_shock_angle<=0.e0_real_kind .or.                     &
             nscbc_farfield_shock_angle>=90.e0_real_kind) then
            stop 'SBLI NSCBC shock angle must lie between 0 and 90 degrees'
          endif
        endif
      endif
    endif

    call bcast(nscbc_farfield_policy)
    call bcast(nscbc_farfield_incoming_only)
    call bcast(nscbc_farfield_rho_target)
    call bcast(nscbc_farfield_u_target)
    call bcast(nscbc_farfield_v_target)
    call bcast(nscbc_farfield_w_target)
    call bcast(nscbc_farfield_t_target)
    call bcast(nscbc_farfield_sbli_shock)
    call bcast(nscbc_farfield_shock_x)
    call bcast(nscbc_farfield_shock_angle)
    if(lio .and. nscbc_farfield_incoming_only) then
      write(*,'(A,5(1X,ES14.6E3))')                                     &
        '  ** NSCBC farfield incoming_only target rho/u/v/w/T:',        &
        nscbc_farfield_rho_target,nscbc_farfield_u_target,              &
        nscbc_farfield_v_target,nscbc_farfield_w_target,                &
        nscbc_farfield_t_target
      if(nscbc_farfield_sbli_shock) then
        write(*,'(A,2(1X,ES14.6E3))')                                  &
          '  ** SBLI target shock x/angle(deg):',                       &
          nscbc_farfield_shock_x,nscbc_farfield_shock_angle
      endif
    endif

    nscbc_farfield_configured=.true.
  end subroutine configure_nscbc_farfield

  logical function nscbc_farfield_grcbc_enabled()
    implicit none
    call configure_nscbc_farfield
    nscbc_farfield_grcbc_enabled=nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_GRCBC
  end function nscbc_farfield_grcbc_enabled

  logical function nscbc_inviscid_incident_enabled()
    use commvar, only: diffterm
    implicit none
    nscbc_inviscid_incident_enabled=nscbc_farfield_grcbc_enabled().and. &
      .not.diffterm.and.all(bctype==[11,22,421,52,1,1])
  end function nscbc_inviscid_incident_enabled

  subroutine nscbc_incident_parameters(pre,post,entry_x,beta)
    use nscbc_incident, only: incident_shock_states
    use commvar, only: lfilter
    implicit none
    real(real_kind),intent(out) :: pre(5),post(5),entry_x,beta
    real(real_kind),save :: saved_pre(5),saved_post(5),saved_x,saved_beta
    logical,save :: ready=.false.
    integer :: status
    call configure_nscbc_farfield
    if(.not.ready) then
      if(.not.explicit_profile_nscbc_corrections_enabled().or.lfilter) &
        stop 'sbli_grcbc requires a supported five-variable profile flow with bc41 or inviscid bc421 and no main filter'
      saved_pre=[nscbc_farfield_rho_target, &
        nscbc_farfield_rho_target*nscbc_farfield_u_target, &
        nscbc_farfield_rho_target*nscbc_farfield_v_target, &
        nscbc_farfield_rho_target*nscbc_farfield_w_target, &
        nscbc_farfield_rho_target*nscbc_farfield_t_target/const2*const6+ &
        0.5e0_real_kind*nscbc_farfield_rho_target*(nscbc_farfield_u_target**2+ &
        nscbc_farfield_v_target**2+nscbc_farfield_w_target**2)]
      saved_x=nscbc_farfield_shock_x
      saved_beta=nscbc_farfield_shock_angle*acos(-1.e0_real_kind)/180.e0_real_kind
      saved_post=0.e0_real_kind
      call incident_shock_states(saved_pre,gamma,saved_beta,saved_post,status)
      if(status/=0) stop 'sbli_grcbc reference does not define a compressive incident shock'
      ready=.true.
      if(lio) write(*,'(a)') ' ** sbli_grcbc: exterior reference, complete-RHS closure, top transverse filter off'
    endif
    pre=saved_pre; post=saved_post; entry_x=saved_x; beta=saved_beta
  end subroutine nscbc_incident_parameters

  subroutine apply_nscbc_incident_complete_rhs()
    use nscbc_incident, only: incident_reference,grcbc_incoming_rate,apply_incident_characteristic_rhs, &
      incident_normal_characteristics,incident_convective_compatibility
    use fludyna, only: sos
    implicit none
    real(real_kind) :: pre(5),post(5),entry_x,beta,external(5),position(3),normal(3),hn, &
      pnor(5,5),pinv(5,5),rate(5),lambda(5),reference_rate(5),rhs(5),error,css
    real(real_kind) :: states(5,3),velocity_line(3,3),pressure_line(3),jacobian_line(3), &
      metric_line(3,3),normal_lodi(5)
    logical :: incoming(5)
    integer :: i,k,status,l,j
    if(.not.nscbc_farfield_grcbc_enabled()) return
    if(high_order_boundary_enabled) then
      call apply_high_order_boundary_complete_rhs()
      return
    endif
    call nscbc_incident_parameters(pre,post,entry_x,beta)
    error=0.e0_real_kind
    reference_rate=0.e0_real_kind
    if(jrk==jrkm) then
      do k=0,km
      do i=0,im
        ! The prescribed supersonic profile owns the inlet/top intersection.
        if(i==0.and.(npdci==1.or.npdci==4)) then
          qrhs(i,jm,k,1:5)=0.e0_real_kind
          cycle
        endif
        normal=dxi(i,jm,k,2,:)/sqrt(sum(dxi(i,jm,k,2,:)**2))
        hn=sum((x(i,jm,k,:)-x(i,jm-1,k,:))*normal)
        position=x(i,jm,k,:)+hn*normal
        call incident_reference(position,entry_x,ymax,beta,pre,post,external)
        pnor=pmatrix(rho(i,jm,k),vel(i,jm,k,1),vel(i,jm,k,2),vel(i,jm,k,3), &
                     tmp(i,jm,k),spc(i,jm,k,:),dxi(i,jm,k,2,:),inv=.false.)
        pinv=pmatrix(rho(i,jm,k),vel(i,jm,k,1),vel(i,jm,k,2),vel(i,jm,k,3), &
                     tmp(i,jm,k),spc(i,jm,k,:),dxi(i,jm,k,2,:),inv=.true.)
        if(i==im.and.(npdci==2.or.npdci==4)) then
          css=sos(tmp(i,jm,k),spc(i,jm,k,:))
          if(vel(i,jm,k,1)<css) then
            error=max(error,4.e0_real_kind)
            cycle
          endif
        endif
        call grcbc_incoming_rate(q(i,jm,k,1:5),external,gamma,dxi(i,jm,k,2,:),hn,pinv, &
                                  reference_rate,rate,lambda,incoming,status)
        if(status==0) then
          rhs=qrhs(i,jm,k,1:5)
          if(any(incoming(1:3))) then
            do l=1,3
              j=jm-l+1
              states(:,l)=q(i,j,k,1:5)
              velocity_line(:,l)=vel(i,j,k,:)
              pressure_line(l)=prs(i,j,k)
              jacobian_line(l)=jacob(i,j,k)
              metric_line(:,l)=dxi(i,j,k,2,:)
            enddo
            call incident_normal_characteristics(states,velocity_line,pressure_line,jacobian_line, &
              metric_line,pinv,normal_lodi,status)
            if(status==0) call incident_convective_compatibility(rhs,jacob(i,jm,k),pinv,normal_lodi,incoming,rate)
          endif
          if(status==0) call apply_incident_characteristic_rhs(rhs,jacob(i,jm,k),pnor,pinv,incoming,rate,status)
          if(status==0) qrhs(i,jm,k,1:5)=rhs
        endif
        error=max(error,real(status,real_kind))
      enddo
      enddo
    endif
    error=pmax(error)
    if(error/=0.e0_real_kind) then
      if(lio) write(*,'(a,i0)') 'GRCBC boundary status (4=subsonic outlet/top corner): ',nint(error)
      error stop 'sbli_grcbc complete boundary RHS failed'
    endif
  end subroutine apply_nscbc_incident_complete_rhs

#ifdef ASTR_BUILD_TESTING
  subroutine audit_h1_low_boundary_cpu(low)
    use commvar, only: mach
    use boundary_high_order, only: boundary_audit_llf5
    use nscbc_incident, only: audit_incident_low_rhs,audit_outlet_low_rhs,incident_reference
    real(real_kind),intent(inout) :: low(0:,0:,0:,:)
    real(real_kind) :: face(5),pre(5),post(5),target(5),external(5),entry,beta, &
      pnor(5,5),pinv(5,5),metric(3),normal(3),hn,inner(5),outer(5),derivative(5),position(3),tmp_face
    integer :: i,j,k,axis,point(3),previous(3),status
    call nscbc_incident_parameters(pre,post,entry,beta)
    target=[roinf*pout,roinf*pout*uinf,roinf*pout*vinf,roinf*pout*winf, &
      pinf*pout/(gamma-1.e0_real_kind)+.5e0_real_kind*roinf*pout*(uinf**2+vinf**2+winf**2)]
    do axis=1,2
      if(axis==1.and..not.(npdci==2.or.npdci==4)) cycle
      if(axis==2.and..not.(npdcj==2.or.npdcj==4)) cycle
      do k=0,km
      do j=0,jm
      do i=0,im
        if(axis==1.and.i/=im) cycle
        if(axis==2.and.j/=jm) cycle
        if(i==0.and.(npdci==1.or.npdci==4)) cycle
        if(j==0.and.(npdcj==1.or.npdcj==4)) cycle
        point=[i,j,k]; previous=point; previous(axis)=previous(axis)-1
        face=q(i,j,k,1:5); metric=dxi(i,j,k,axis,:)
        ! Use the same refreshed characteristic basis as the complete H1 RHS.
        tmp_face=tmp(i,j,k)
        if(.not.(tmp_face>0.e0_real_kind)) then
          print *, 'H1_LOW_TEMPERATURE_FAILURE CPU ',mpirank,point,tmp_face,face
          error stop 'H1 low reference temperature is not positive'
        endif
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp_face,spc(i,j,k,:),metric,inv=.true.)
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp_face,spc(i,j,k,:),metric,inv=.false.)
        call boundary_audit_llf5(face,face,jacob(i,j,k)*metric,gamma,outer)
        position=.5e0_real_kind*(jacob(i,j,k)*metric+ &
          jacob(previous(1),previous(2),previous(3))*dxi(previous(1),previous(2),previous(3),axis,:))
        call boundary_audit_llf5(q(previous(1),previous(2),previous(3),1:5),face,position,gamma,inner)
        derivative=outer-inner
        if(axis==1) then
          call audit_outlet_low_rhs(low(i,j,k,:),jacob(i,j,k),face,gamma,metric,pnor,pinv,derivative, &
            xmax-xmin,pinf*pout,target)
        else
          normal=metric/sqrt(sum(metric**2)); hn=sum((x(i,j,k,:)-x(i,j-1,k,:))*normal)
          position=x(i,j,k,:)+hn*normal
          call incident_reference(position,entry,ymax,beta,pre,post,external)
          call audit_incident_low_rhs(low(i,j,k,:),jacob(i,j,k),face,external,gamma,metric,hn, &
            pnor,pinv,derivative,status)
          if(status/=0) error stop 'H1 diagnostic low-order top completion failed'
        endif
      enddo
      enddo
      enddo
    enddo
    if(npdci==1.or.npdci==4) low(0,0:jm,0:km,:)=0.e0_real_kind
    if(npdcj==1.or.npdcj==4) low(0:im,0,0:km,:)=0.e0_real_kind
  end subroutine audit_h1_low_boundary_cpu
#endif

  subroutine high_order_normal_terms(point,axis,derivative,rest)
    implicit none
    integer,intent(in) :: point(3),axis
    real(real_kind),intent(out) :: derivative(5),rest(5)
    real(real_kind) :: states(5,0:7),velocity(3,0:7),pressure(0:7),jacobian(0:7),metric(3,0:7)
    integer :: s,target(3)
    do s=0,7
      target=point; target(axis)=point(axis)-s
      states(:,s)=q(target(1),target(2),target(3),1:5)
      velocity(:,s)=vel(target(1),target(2),target(3),:)
      pressure(s)=prs(target(1),target(2),target(3))
      jacobian(s)=jacob(target(1),target(2),target(3))
      metric(:,s)=dxi(target(1),target(2),target(3),axis,:)
    enddo
    call boundary_normal_terms6(states,velocity,pressure,jacobian,metric,derivative,rest)
  end subroutine high_order_normal_terms

  subroutine apply_high_order_boundary_complete_rhs()
    use commvar, only: mach,roinf,vinf,winf
    use nscbc_incident, only: incident_reference,grcbc_incoming_rate,apply_incident_characteristic_rhs
    implicit none
    real(real_kind) :: pre(5),post(5),entry_x,beta,external(5),face_reference(5),primitive(5,0:7), &
      position(3),normal(3),hn,pnor(5,5),pinv(5,5),rate(5),lambda(5),zero(5), &
      derivative(5),rest(5),lodi(5),corrected(5),rhs(5),css,un,scale,tolerance, &
      recovery,target(5),dq(5),error
    logical :: incoming(5),crosses_front
    integer :: i,j,k,s,m,status
    call nscbc_incident_parameters(pre,post,entry_x,beta)
    zero=0.e0_real_kind; error=0.e0_real_kind
    if(npdci==2.or.npdci==4) then
      i=im
      do k=0,km
      do j=0,jm
        if(j==0.and.(npdcj==1.or.npdcj==4)) cycle
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.true.)
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.false.)
        call high_order_normal_terms([i,j,k],1,derivative,rest)
        lodi=matmul(pinv,derivative-rest)/jacob(i,j,k)
        corrected=lodi
        css=sqrt(tmp(i,j,k))/mach
        un=sum(dxi(i,j,k,1,:)*vel(i,j,k,:))/sqrt(sum(dxi(i,j,k,1,:)**2))
        tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(un))
        if(un-css < -tolerance) then
          scale=3.75e0_real_kind*max(0.e0_real_kind,1.e0_real_kind-(un/css)**2)*css/(xmax-xmin)
          corrected(5)=scale*(prs(i,j,k)-pinf*pout)/rho(i,j,k)/css*sqrt(2.e0_real_kind)
        endif
        if(un < -tolerance) then
          target=[roinf*pout,roinf*pout*uinf,roinf*pout*vinf,roinf*pout*winf, &
            pinf*pout/(gamma-1.e0_real_kind)+.5e0_real_kind*roinf*pout*(uinf**2+vinf**2+winf**2)]
          dq=matmul(pinv,q(i,j,k,1:5)-target)
          recovery=.25e0_real_kind*(-un)/(xmax-xmin)
          corrected(1:3)=recovery*dq(1:3)
          corrected(5)=corrected(5)+recovery*dq(5)
          if(un+css < -tolerance) corrected(4)=.25e0_real_kind*(-un-css)/(xmax-xmin)*dq(4)
        endif
        qrhs(i,j,k,1:5)=qrhs(i,j,k,1:5)+jacob(i,j,k)*matmul(pnor,lodi-corrected)
      enddo
      enddo
    endif
    if(npdcj==2.or.npdcj==4) then
      j=jm
      do k=0,km
      do i=0,im
        if(i==0.and.(npdci==1.or.npdci==4)) cycle
        css=sqrt(tmp(i,j,k))/mach
        if(i==im.and.(npdci==2.or.npdci==4).and.vel(i,j,k,1)<css) then
          error=max(error,4.e0_real_kind)
          cycle
        endif
        normal=dxi(i,j,k,2,:)/sqrt(sum(dxi(i,j,k,2,:)**2))
        hn=sum((x(i,j,k,:)-x(i,j-1,k,:))*normal)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.true.)
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),vel(i,j,k,3), &
          tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.false.)
        call incident_reference(x(i,j,k,:),entry_x,ymax,beta,pre,post,face_reference)
        primitive(:,0)=[rho(i,j,k),vel(i,j,k,:),prs(i,j,k)]
        crosses_front=.false.
        do s=1,7
          position=x(i,j,k,:)+real(s,real_kind)*hn*normal
          call incident_reference(position,entry_x,ymax,beta,pre,post,external)
          crosses_front=crosses_front.or.any(external/=face_reference)
          primitive(1,s)=external(1)
          primitive(2:4,s)=external(2:4)/external(1)
          primitive(5,s)=(gamma-1.e0_real_kind)*(external(5)-.5e0_real_kind*sum(external(2:4)**2)/external(1))
        enddo
        call grcbc_incoming_rate(q(i,j,k,1:5),external,gamma,dxi(i,j,k,2,:),hn,pinv, &
          zero,rate,lambda,incoming,status)
        if(status==0) then
          call high_order_normal_terms([i,j,k],2,derivative,rest)
          lodi=matmul(pinv,derivative-rest)/jacob(i,j,k)
          rhs=qrhs(i,j,k,1:5)
          call boundary_incoming_rate7(primitive,gamma,hn,pinv,lambda,incoming,rhs,jacob(i,j,k), &
            lodi,crosses_front,rate)
          call apply_incident_characteristic_rhs(rhs,jacob(i,j,k),pnor,pinv,incoming,rate,status)
          if(status==0) qrhs(i,j,k,1:5)=rhs
        endif
        error=max(error,real(status,real_kind))
      enddo
      enddo
    endif
    if(npdci==1.or.npdci==4) qrhs(0,0:jm,0:km,1:5)=0.e0_real_kind
    if(npdcj==1.or.npdcj==4) qrhs(0:im,0,0:km,1:5)=0.e0_real_kind
    error=pmax(error)
    if(error/=0.e0_real_kind) error stop 'sbli-grcbc-h1 complete RHS failed'
  end subroutine apply_high_order_boundary_complete_rhs

  subroutine read_nscbc_farfield_real(name,value)
    implicit none
    character(len=*),intent(in) :: name
    real(real_kind),intent(inout) :: value
    character(len=64) :: text
    integer :: env_status,env_length,ios

    text=''
    call get_case_option(name,text,length=env_length,status=env_status)
    if(env_status/=0 .or. env_length<=0) return
    read(text(1:env_length),*,iostat=ios) value
    if(ios/=0) stop 'invalid ASTR_NSCBC_FARFIELD target value'
  end subroutine read_nscbc_farfield_real

  integer function nscbc_farfield_policy_id()
    implicit none

    call configure_nscbc_farfield
    nscbc_farfield_policy_id=nscbc_farfield_policy
  end function nscbc_farfield_policy_id

  logical function nscbc_farfield_nonreflecting_enabled()
    implicit none

    call configure_nscbc_farfield
    nscbc_farfield_nonreflecting_enabled=                             &
      nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_NONREFLECTING
  end function nscbc_farfield_nonreflecting_enabled

  logical function nscbc_outlet_top_spanwise_enabled()
    use commvar, only: lcomb
    implicit none

    call configure_nscbc_farfield
    nscbc_outlet_top_spanwise_enabled=ndims==3.and.numq==5.and. &
      num_species==0.and.num_modequ==0.and..not.lcomb.and. &
      bctype(2)==22.and.bctype(4)==52.and..not.high_order_boundary_enabled.and. &
      (nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_COMPATIBILITY.or. &
       (nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_TARGET_RELAXATION.and. &
        .not.nscbc_farfield_sbli_shock).or.profile_nonreflecting_corner_enabled().or. &
       nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_GRCBC)
  end function nscbc_outlet_top_spanwise_enabled

  logical function nscbc_farfield_viscous_source_enabled()
    use commvar, only: conschm,difschm,lfilter,diffterm,lihomo,ljhomo, &
                       lkhomo,nondimen,turbmode
    use sponge_layer, only: spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km
    implicit none
    logical :: flatplate_configuration,acoustic_box_configuration

    call configure_nscbc_farfield
    flatplate_configuration=trim(flowtype)=='bl' .and.                &
         (.not.lihomo) .and. (.not.ljhomo) .and. lkhomo .and.         &
         bctype(1)==11 .and. bctype(2)==21 .and.                      &
         trim(turbinf)=='prof'
    acoustic_box_configuration=trim(flowtype)=='tgv' .and.            &
         lihomo .and. (.not.ljhomo) .and. lkhomo .and.                &
         bctype(1)==1 .and. bctype(2)==1
    nscbc_farfield_viscous_source_enabled=                            &
         nscbc_farfield_policy==NSCBC_FARFIELD_POLICY_NONREFLECTING   &
         .and. (flatplate_configuration .or. acoustic_box_configuration) &
         .and. ndims==3 .and. nondimen .and.                         &
         trim(conschm)=='643e' .and. trim(difschm)=='643e'            &
         .and. numq==5 .and. num_species==0 .and. num_modequ==0       &
         .and. diffterm .and. (.not.lfilter)                          &
         .and. trim(turbmode)=='none'                                 &
         .and. bctype(3)==41 .and. bctype(4)==52                      &
         .and. all(bctype(5:6)==1)                                    &
         .and. spg_i0==0 .and. spg_im==0 .and. spg_j0==0             &
         .and. spg_jm==0 .and. spg_k0==0 .and. spg_km==0
  end function nscbc_farfield_viscous_source_enabled

  subroutine capture_nscbc_farfield_y_upper_prediff_rhs()
    implicit none

    nscbc52_prediff_rhs_ready=.false.
    if(.not.nscbc_farfield_viscous_source_enabled()) return
    if(npdcj/=2 .and. npdcj/=4) return
    if(allocated(nscbc52_prediff_rhs)) then
      if(lbound(nscbc52_prediff_rhs,1)/=0 .or.                        &
         ubound(nscbc52_prediff_rhs,1)/=im .or.                       &
         lbound(nscbc52_prediff_rhs,2)/=0 .or.                        &
         ubound(nscbc52_prediff_rhs,2)/=km)                           &
        deallocate(nscbc52_prediff_rhs)
    endif
    if(.not.allocated(nscbc52_prediff_rhs))                           &
      allocate(nscbc52_prediff_rhs(0:im,0:km,1:5))
    nscbc52_prediff_rhs=qrhs(0:im,jm,0:km,1:5)
    nscbc52_prediff_rhs_ready=.true.
  end subroutine capture_nscbc_farfield_y_upper_prediff_rhs

  subroutine apply_nscbc_farfield_y_upper_viscous_source()
    use fludyna, only: sos
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: i,k
    real(real_kind) :: viscous_rhs(5),rhs_face(5),pnor(5,5),pinv(5,5),        &
               lambda(5),css
    logical :: incoming(5)

    if(.not.nscbc_farfield_viscous_source_enabled()) return
    if(npdcj/=2 .and. npdcj/=4) return
    if(.not.nscbc52_prediff_rhs_ready)                                &
      error stop 'upper-y NSCBC viscous source applied without capture'
    do k=0,km
    do i=0,im
      viscous_rhs=qrhs(i,jm,k,1:5)-nscbc52_prediff_rhs(i,k,1:5)
      if(.not.all(ieee_is_finite(viscous_rhs)))                       &
        error stop 'nonfinite upper-y NSCBC viscous source'
      pnor=pmatrix(rho(i,jm,k),vel(i,jm,k,1),vel(i,jm,k,2),           &
                   vel(i,jm,k,3),tmp(i,jm,k),spc(i,jm,k,:),          &
                   dxi(i,jm,k,2,:),inv=.false.)
      pinv=pmatrix(rho(i,jm,k),vel(i,jm,k,1),vel(i,jm,k,2),           &
                   vel(i,jm,k,3),tmp(i,jm,k),spc(i,jm,k,:),          &
                   dxi(i,jm,k,2,:),inv=.true.)
      css=sos(tmp(i,jm,k),spc(i,jm,k,:))
      rhs_face=qrhs(i,jm,k,1:5)
      call nscbc_remove_incoming_source(rhs_face,viscous_rhs,pnor,pinv,&
           jacob(i,jm,k),dxi(i,jm,k,2,:),vel(i,jm,k,:),css,lambda,    &
           incoming)
      qrhs(i,jm,k,1:5)=rhs_face
    enddo
    enddo
    nscbc52_prediff_rhs_ready=.false.
  end subroutine apply_nscbc_farfield_y_upper_viscous_source

  logical function nscbc_farfield_incoming_only_enabled()
    implicit none

    call configure_nscbc_farfield
    nscbc_farfield_incoming_only_enabled=nscbc_farfield_incoming_only
  end function nscbc_farfield_incoming_only_enabled

  logical function explicit_profile_nscbc_corrections_enabled()
    use commvar, only: conschm,difschm,lcomb,nondimen,recon_schem,lchardecomp
    use numerical_forms, only: convection_form
    implicit none
    logical :: scheme_supported,boundary_supported,auxiliary_supported

    scheme_supported=conschm=='743e'
    auxiliary_supported=difschm=='643e'
    if(nscbc_farfield_sbli_shock_enabled()) scheme_supported= &
      ((conschm=='743e'.and.recon_schem==5).or.(conschm=='543e'.and.recon_schem==3)).and.lchardecomp
    if(low_order_incident_enabled()) then
      scheme_supported=conschm=='643e'.or.conschm=='643c'
      auxiliary_supported=difschm=='643e'.or.difschm=='643c'
    endif

    boundary_supported=all(bctype==[11,22,41,52,1,1]).or.nscbc_inviscid_incident_enabled()
    explicit_profile_nscbc_corrections_enabled=flowtype=='bl'.and.ndims==3.and. &
      scheme_supported.and.auxiliary_supported.and.numq==5.and. &
      num_species==0.and.num_modequ==0.and..not.lcomb.and.nondimen.and. &
      turbinf=='prof'.and.boundary_supported.and. &
      nscbc_farfield_incoming_only_enabled()
    explicit_profile_nscbc_corrections_enabled=explicit_profile_nscbc_corrections_enabled.or.weno_grcbc_enabled()
  end function explicit_profile_nscbc_corrections_enabled

  logical function low_order_incident_enabled() result(enabled)
    use numerical_forms, only: inviscid_incident_boundary_layout,profile_nscbc_boundary_layout, &
      convection_form,viscous_form
    use commvar, only: conschm,difschm,lcomb,nondimen,lihomo,ljhomo,lkhomo,lfilter,turbmode,diffterm
    logical :: boundary_supported
    boundary_supported=(inviscid_incident_boundary_layout(bctype).and..not.diffterm).or. &
      (profile_nscbc_boundary_layout(bctype).and.diffterm)
    enabled=(convection_form=='keep'.or.viscous_form=='me6_opti').and.boundary_supported.and. &
      (conschm=='643e'.or.conschm=='643c').and.(difschm=='643e'.or.difschm=='643c').and. &
      .not.lfilter.and. &
      ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and. &
      nondimen.and.turbmode=='none'.and.flowtype=='bl'.and.turbinf=='prof'.and. &
      .not.lihomo.and..not.ljhomo.and.lkhomo
    if(enabled) enabled=nscbc_farfield_grcbc_enabled()
  end function

  logical function low_order_y_nonreflecting_enabled() result(enabled)
    use numerical_forms, only: y_nonreflecting_boundary_layout,convection_form,viscous_form
    use commvar, only: conschm,difschm,lcomb,nondimen,lihomo,ljhomo,lkhomo,lfilter,turbmode
    logical :: physical_x
    physical_x=all(bctype(1:2)==[11,21])
    enabled=(convection_form=='keep'.or.viscous_form=='me6_opti').and. &
      y_nonreflecting_boundary_layout(bctype).and.conschm=='643e'.and.difschm=='643e'.and. &
      .not.lfilter.and.ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and. &
      .not.lcomb.and.nondimen.and.turbmode=='none'.and..not.ljhomo.and.lkhomo.and. &
      ((.not.physical_x.and.lihomo.and.flowtype=='tgv').or. &
       (physical_x.and..not.lihomo.and.flowtype=='bl'.and.turbinf=='prof'))
    if(enabled) enabled=nscbc_farfield_nonreflecting_enabled()
  end function

  logical function profile_state_boundary_enabled() result(enabled)
    use numerical_forms, only: profile_state_boundary_layout,convection_form,viscous_form
    use commvar, only: conschm,difschm,lcomb,nondimen,lihomo,ljhomo,lkhomo,recon_schem,lchardecomp
    logical :: volume_supported
    volume_supported=conschm=='643e'.or.conschm=='643c'
    if(convection_form=='standard'.and.viscous_form=='me6_opti') volume_supported=volume_supported.or. &
      (conschm=='543e'.and.recon_schem==3.and..not.lchardecomp).or. &
      (conschm=='743e'.and.recon_schem==5.and.lchardecomp)
    enabled=(convection_form=='keep'.or.viscous_form=='me6_opti').and. &
      profile_state_boundary_layout(bctype).and. &
      volume_supported.and.(difschm=='643e'.or.difschm=='643c').and. &
      flowtype=='bl'.and.ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and. &
      .not.lcomb.and.nondimen.and..not.lihomo.and..not.ljhomo.and.lkhomo.and. &
      (turbinf=='prof'.or.turbinf=='intp')
  end function

  logical function profile_state_upwind_enabled() result(enabled)
    use commvar, only: conschm
    enabled=profile_state_boundary_enabled().and.(conschm=='543e'.or.conschm=='743e')
  end function

  logical function profile_low_order_nscbc_enabled() result(enabled)
    use numerical_forms, only: profile_nscbc_boundary_layout,convection_form,viscous_form
    use commvar, only: conschm,difschm,lcomb,nondimen,lihomo,ljhomo,lkhomo
    enabled=profile_nscbc_boundary_layout(bctype).and.(convection_form=='keep'.or.viscous_form=='me6_opti').and. &
      (conschm=='643e'.or.conschm=='643c').and.(difschm=='643e'.or.difschm=='643c').and. &
      flowtype=='bl'.and.ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and. &
      .not.lcomb.and.nondimen.and..not.lihomo.and..not.ljhomo.and.lkhomo.and. &
      (turbinf=='prof'.or.turbinf=='intp')
    if(enabled) enabled=.not.nscbc_farfield_sbli_shock_enabled()
  end function

  logical function profile_nscbc_outlet_enabled()
    use commvar, only: conschm,difschm,lcomb,nondimen,recon_schem,lchardecomp
    implicit none
    profile_nscbc_outlet_enabled=flowtype=='bl'.and.ndims==3.and.numq==5.and. &
      num_species==0.and.num_modequ==0.and..not.lcomb.and.nondimen.and. &
      conschm=='743e'.and.(difschm=='643e'.or.difschm=='643c').and. &
      recon_schem==5.and.lchardecomp.and.turbinf=='prof'.and. &
      all(bctype==[11,22,41,52,1,1])
    profile_nscbc_outlet_enabled=profile_nscbc_outlet_enabled.or.profile_low_order_nscbc_enabled()
  end function profile_nscbc_outlet_enabled

  logical function weno_static_profile() result(enabled)
    use commvar, only: conschm,difschm,recon_schem,lcomb,nondimen
    use numerical_forms, only: convection_form
    enabled=flowtype=='bl'.and.turbinf=='prof'.and. &
      conschm=='543e'.and.difschm=='643e'.and.any(recon_schem==[1,2]).and.convection_form=='standard'.and. &
      ndims==3.and.numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb.and.nondimen.and. &
      .not.high_order_boundary_enabled
  end function weno_static_profile

  logical function weno_profile_layout() result(enabled)
    use numerical_forms, only: profile_nscbc_boundary_layout
    enabled=profile_nscbc_boundary_layout(bctype).and.weno_static_profile()
  end function weno_profile_layout

  logical function weno_grcbc_enabled() result(enabled)
    use commvar, only: diffterm,lfilter,lihomo,ljhomo,lkhomo,turbmode
    use numerical_forms, only: viscous_form,profile_nscbc_boundary_layout,inviscid_incident_boundary_layout
    enabled=weno_static_profile().and.((diffterm.and.profile_nscbc_boundary_layout(bctype)).or. &
      (.not.diffterm.and.inviscid_incident_boundary_layout(bctype))).and..not.lfilter.and.viscous_form=='standard'.and. &
      .not.lihomo.and..not.ljhomo.and.lkhomo.and.turbmode=='none'
    if(enabled) enabled=nscbc_farfield_grcbc_enabled()
  end function weno_grcbc_enabled

  logical function weno_profile_outlet_enabled() result(enabled)
    enabled=weno_profile_layout()
    if(enabled) enabled=nscbc_farfield_policy_id()==NSCBC_FARFIELD_POLICY_TARGET_RELAXATION.and. &
      .not.nscbc_farfield_sbli_shock_enabled()
  end function weno_profile_outlet_enabled

  logical function profile_nonreflecting_corner_enabled() result(enabled)
    enabled=profile_low_order_nscbc_enabled().or.weno_profile_layout()
    if(enabled) enabled=nscbc_farfield_nonreflecting_enabled()
  end function profile_nonreflecting_corner_enabled

  subroutine apply_profile_nonreflecting_corner_rhs()
    use fludyna, only: sos
    implicit none
    real(real_kind) :: pnor(5,5),pinv(5,5),rhs(5),source(5),lambda(5),css
    logical :: incoming(5)
    integer :: k
    if(.not.profile_nonreflecting_corner_enabled()) return
    if(irk/=irkm.or.jrk/=jrkm) return
    do k=0,km
      pnor=pmatrix(rho(im,jm,k),vel(im,jm,k,1),vel(im,jm,k,2),vel(im,jm,k,3), &
        tmp(im,jm,k),spc(im,jm,k,:),dxi(im,jm,k,2,:),inv=.false.)
      pinv=pmatrix(rho(im,jm,k),vel(im,jm,k,1),vel(im,jm,k,2),vel(im,jm,k,3), &
        tmp(im,jm,k),spc(im,jm,k,:),dxi(im,jm,k,2,:),inv=.true.)
      css=sos(tmp(im,jm,k),spc(im,jm,k,:))
      source=qrhs(im,jm,k,1:5);rhs=source
      call nscbc_remove_incoming_source(rhs,source,pnor,pinv,jacob(im,jm,k), &
        dxi(im,jm,k,2,:),vel(im,jm,k,:),css,lambda,incoming)
      qrhs(im,jm,k,1:5)=rhs
    enddo
  end subroutine apply_profile_nonreflecting_corner_rhs

  subroutine nscbc_farfield_target_state(rho_target,u_target,v_target, &
                                          w_target,t_target)
    implicit none
    real(real_kind),intent(out) :: rho_target,u_target,v_target,w_target,t_target

    call configure_nscbc_farfield
    rho_target=nscbc_farfield_rho_target
    u_target=nscbc_farfield_u_target
    v_target=nscbc_farfield_v_target
    w_target=nscbc_farfield_w_target
    t_target=nscbc_farfield_t_target
  end subroutine nscbc_farfield_target_state

  logical function nscbc_farfield_sbli_shock_enabled()
    implicit none

    call configure_nscbc_farfield
    nscbc_farfield_sbli_shock_enabled=nscbc_farfield_sbli_shock
  end function nscbc_farfield_sbli_shock_enabled

  subroutine nscbc_farfield_target_states(xcoord,rho_target,u_target,   &
                                           v_target,w_target,t_target, &
                                           shock_x,use_shock)
    use fludyna, only: postshock
    implicit none
    real(real_kind),intent(in) :: xcoord
    real(real_kind),intent(out) :: rho_target,u_target,v_target,w_target,t_target
    real(real_kind),intent(out) :: shock_x
    logical,intent(out) :: use_shock
    real(real_kind) :: p_target,p_post

    call configure_nscbc_farfield
    rho_target=nscbc_farfield_rho_target
    u_target=nscbc_farfield_u_target
    v_target=nscbc_farfield_v_target
    w_target=nscbc_farfield_w_target
    t_target=nscbc_farfield_t_target
    shock_x=nscbc_farfield_shock_x
    use_shock=nscbc_farfield_sbli_shock
    if(use_shock .and. xcoord>shock_x) then
      p_target=nscbc_farfield_rho_target*nscbc_farfield_t_target/const2
      ! An upper-y incident shock turns the target flow toward negative y.
      call postshock(nscbc_farfield_rho_target,                         &
                     nscbc_farfield_u_target,                           &
                     nscbc_farfield_v_target,p_target,                  &
                     nscbc_farfield_t_target,rho_target,u_target,       &
                     v_target,p_post,t_target,                          &
                     -abs(nscbc_farfield_shock_angle))
    endif
  end subroutine nscbc_farfield_target_states

  subroutine nscbc_farfield_zero_incoming_lodi(lodi,metric,velocity,css,&
                                                lambda,incoming)
    implicit none
    real(real_kind),intent(inout) :: lodi(5)
    real(real_kind),intent(in) :: metric(3),velocity(3),css
    real(real_kind),intent(out) :: lambda(5)
    logical,intent(out) :: incoming(5)
    real(real_kind) :: norm,normal_speed,wave_tolerance
    integer :: m

    norm=sqrt(sum(metric*metric))
    if(norm<=0.e0_real_kind) error stop 'invalid upper-y NSCBC metric norm'
    if(css<=0.e0_real_kind) error stop 'invalid upper-y NSCBC sound speed'
    normal_speed=sum(metric*velocity)/norm
    lambda=[normal_speed,normal_speed,normal_speed,                  &
            normal_speed+css,normal_speed-css]
    wave_tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(normal_speed))
    incoming=lambda<-wave_tolerance
    do m=1,5
      if(incoming(m)) lodi(m)=0.e0_real_kind
    enddo
  end subroutine nscbc_farfield_zero_incoming_lodi

  subroutine nscbc_farfield_balance_incoming_lodi(lodi,source,pinv,     &
                                                   jacobian,metric,     &
                                                   velocity,css,lambda, &
                                                   incoming)
    implicit none
    real(real_kind),intent(inout) :: lodi(5)
    real(real_kind),intent(in) :: source(5),pinv(5,5),jacobian,metric(3),       &
                          velocity(3),css
    real(real_kind),intent(out) :: lambda(5)
    logical,intent(out) :: incoming(5)
    real(real_kind) :: norm,normal_speed,wave_tolerance,source_characteristic(5)
    integer :: m

    norm=sqrt(sum(metric*metric))
    if(norm<=0.e0_real_kind) error stop 'invalid upper-y NSCBC metric norm'
    if(css<=0.e0_real_kind) error stop 'invalid upper-y NSCBC sound speed'
    if(jacobian<=0.e0_real_kind) error stop 'invalid upper-y NSCBC Jacobian'
    normal_speed=sum(metric*velocity)/norm
    lambda=[normal_speed,normal_speed,normal_speed,                    &
            normal_speed+css,normal_speed-css]
    wave_tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(normal_speed))
    incoming=lambda<-wave_tolerance
    source_characteristic=matmul(pinv,source)/jacobian
    do m=1,5
      if(incoming(m)) lodi(m)=-source_characteristic(m)
    enddo
  end subroutine nscbc_farfield_balance_incoming_lodi

  subroutine nscbc_remove_incoming_source(rhs,source,pnor,pinv,        &
                                           jacobian,metric,velocity,   &
                                           css,lambda,incoming)
    implicit none
    real(real_kind),intent(inout) :: rhs(5)
    real(real_kind),intent(in) :: source(5),pnor(5,5),pinv(5,5),jacobian,      &
                          metric(3),velocity(3),css
    real(real_kind),intent(out) :: lambda(5)
    logical,intent(out) :: incoming(5)
    real(real_kind) :: norm,normal_speed,wave_tolerance,source_characteristic(5)
    integer :: m

    norm=sqrt(sum(metric*metric))
    if(norm<=0.e0_real_kind) error stop 'invalid upper-y NSCBC metric norm'
    if(css<=0.e0_real_kind) error stop 'invalid upper-y NSCBC sound speed'
    if(jacobian<=0.e0_real_kind) error stop 'invalid upper-y NSCBC Jacobian'
    normal_speed=sum(metric*velocity)/norm
    lambda=[normal_speed,normal_speed,normal_speed,                    &
            normal_speed+css,normal_speed-css]
    wave_tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(normal_speed))
    incoming=lambda<-wave_tolerance
    source_characteristic=matmul(pinv,source)/jacobian
    do m=1,5
      if(.not.incoming(m)) source_characteristic(m)=0.e0_real_kind
    enddo
    rhs=rhs-jacobian*matmul(pnor,source_characteristic)
  end subroutine nscbc_remove_incoming_source

  subroutine nscbc_farfield_transformed_flux_5(i,j,k,axis,flux)
    implicit none
    integer,intent(in) :: i,j,k,axis
    real(real_kind),intent(out) :: flux(5)
    real(real_kind) :: contravariant_velocity

    contravariant_velocity=sum(dxi(i,j,k,axis,:)*vel(i,j,k,:))
    flux(1)=jacob(i,j,k)*q(i,j,k,1)*contravariant_velocity
    flux(2)=jacob(i,j,k)*(q(i,j,k,2)*contravariant_velocity+ &
                          dxi(i,j,k,axis,1)*prs(i,j,k))
    flux(3)=jacob(i,j,k)*(q(i,j,k,3)*contravariant_velocity+ &
                          dxi(i,j,k,axis,2)*prs(i,j,k))
    flux(4)=jacob(i,j,k)*(q(i,j,k,4)*contravariant_velocity+ &
                          dxi(i,j,k,axis,3)*prs(i,j,k))
    flux(5)=jacob(i,j,k)*(q(i,j,k,5)+prs(i,j,k))*            &
                          contravariant_velocity
  end subroutine nscbc_farfield_transformed_flux_5

  subroutine nscbc_farfield_y_upper_source(i,j,k,rest,source)
    implicit none
    integer,intent(in) :: i,j,k
    real(real_kind),intent(in) :: rest(5)
    real(real_kind),intent(out) :: source(5)
    real(real_kind) :: flux_m(5),flux_p(5)

    source=rest
    if(k<ks .or. k>ke) return

    if(i==0 .and. (npdci==1 .or. npdci==4)) then
      call nscbc_farfield_transformed_flux_5(i,j,k,1,flux_m)
      call nscbc_farfield_transformed_flux_5(i+1,j,k,1,flux_p)
      source=source+flux_p-flux_m
    elseif(i==im .and. (npdci==2 .or. npdci==4)) then
      call nscbc_farfield_transformed_flux_5(i-1,j,k,1,flux_m)
      call nscbc_farfield_transformed_flux_5(i,j,k,1,flux_p)
      source=source+flux_p-flux_m
    elseif(i>=is .and. i<=ie) then
      call nscbc_farfield_transformed_flux_5(i-1,j,k,1,flux_m)
      call nscbc_farfield_transformed_flux_5(i+1,j,k,1,flux_p)
      source=source+0.5e0_real_kind*(flux_p-flux_m)
    else
      return
    endif
    if(ndims==3) then
      call nscbc_farfield_transformed_flux_5(i,j,k-1,3,flux_m)
      call nscbc_farfield_transformed_flux_5(i,j,k+1,3,flux_p)
      source=source+0.5e0_real_kind*(flux_p-flux_m)
    endif
  end subroutine nscbc_farfield_y_upper_source

  subroutine nscbc_farfield_y_upper_incoming_lodi(lodi,pinv,i,j,k,css, &
                                                    gmachmax2)
    implicit none
    real(real_kind),intent(inout) :: lodi(5)
    real(real_kind),intent(in) :: pinv(5,5),css,gmachmax2
    integer,intent(in) :: i,j,k
    real(real_kind) :: qtarget(5),dq(5),char_delta(5),normal(3),normal_speed,  &
               lambda(5),sigma_in,sigma_out,p_target,norm,shock_x,   &
               rho_target,u_target,v_target,w_target,t_target,wave_tolerance
    logical :: use_shock
    integer :: m

    if(numq/=5 .or. num_species/=0 .or. num_modequ/=0) then
      stop 'incoming_only NSCBC farfield requires the nonreacting 5-equation system'
    endif

    norm=sqrt(sum(dxi(i,j,k,2,:)*dxi(i,j,k,2,:)))
    if(norm<=0.e0_real_kind) stop 'invalid upper-y NSCBC metric norm'
    normal(:)=dxi(i,j,k,2,:)/norm
    normal_speed=sum(normal(:)*vel(i,j,k,:))
    lambda=(/normal_speed,normal_speed,normal_speed,                   &
             normal_speed+css,normal_speed-css/)

    call nscbc_farfield_target_states(x(i,j,k,1),rho_target,u_target,  &
         v_target,w_target,t_target,shock_x,use_shock)
    p_target=rho_target*t_target/const2
    qtarget(1)=rho_target
    qtarget(2)=rho_target*u_target
    qtarget(3)=rho_target*v_target
    qtarget(4)=rho_target*w_target
    qtarget(5)=p_target*const6+0.5e0_real_kind*rho_target*                       &
               (u_target**2+v_target**2+w_target**2)
    dq(:)=q(i,j,k,1:5)-qtarget(:)
    char_delta=matmul(pinv,dq)

    sigma_in=0.25e0_real_kind*css/(ymax-ymin)
    sigma_out=max(0.e0_real_kind,0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(ymax-ymin))
    wave_tolerance=0.e0_real_kind
    if(.not.nscbc_farfield_sbli_shock) &
      wave_tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(normal_speed))
    do m=1,5
      if(lambda(m)<-wave_tolerance) then
        if(normal_speed>=-wave_tolerance) then
          lodi(m)=sigma_out*char_delta(m)
        else
          lodi(m)=sigma_in*char_delta(m)
        endif
      endif
    enddo
  end subroutine nscbc_farfield_y_upper_incoming_lodi

  subroutine nscbc_farfield_y_upper_compat_lodi(lodi,pinv,i,j,k,css)
    implicit none
    real(real_kind),intent(inout) :: lodi(5)
    real(real_kind),intent(in) :: pinv(5,5),css
    integer,intent(in) :: i,j,k
    real(real_kind) :: un,norm,lambda(5),tolerance,target(5),delta(5),rate
    integer :: m
    norm=sqrt(sum(dxi(i,j,k,2,:)*dxi(i,j,k,2,:)))
    un=sum(dxi(i,j,k,2,:)*vel(i,j,k,:))/norm
    lambda=[un,un,un,un+css,un-css]
    tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(un))
    if(un<-tolerance) then
      target=[roinf,roinf*uinf,roinf*vinf,roinf*winf, &
        pinf*const6+0.5e0_real_kind*roinf*(uinf*uinf+vinf*vinf+winf*winf)]
      delta=q(i,j,k,1:5)-target
      rate=0.25e0_real_kind*css/(ymax-ymin)
      do m=1,5
        if(lambda(m)<-tolerance) lodi(m)=rate*sum(pinv(m,:)*delta)
      enddo
    elseif(lambda(5)<-tolerance) then
      rate=0.25e0_real_kind*max(0.e0_real_kind,1.e0_real_kind-(un/css)**2)*css/(ymax-ymin)
      lodi(5)=rate*((prs(i,j,k)-pinf)/rho(i,j,k)/css)*sqrt(2.e0_real_kind)
    endif
  end subroutine nscbc_farfield_y_upper_compat_lodi
  !
  ! Table of values for parameter (ibc(ilat))
  ! ilat = 1,6
  !
  !     ____________           
  !    /|         /|           
  !   / |  4     / |           
  !  /  |    5  /  |  j        
  ! /__________/   |  |        
  ! | 1 |______|_2 |  |____ i  
  ! |  / 6     |  /  /         
  ! | /    3   | /  /          
  ! |/         |/  k           
  ! /----------/
  !+-------------------------------------------------------------------+
  !| This subroutine is to allocate inflow array.                      |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 24-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine alloinflow(ndir)
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    if(ndir==1) then
      allocate( rho_in(0:jm,0:km),tmp_in(0:jm,0:km),prs_in(0:jm,0:km), &
                vel_in(0:jm,0:km,1:3),spc_in(0:jm,0:km,1:num_species)  )
    elseif(ndir==3) then
      allocate( rho_in(0:im,0:km),vel_in(0:im,0:km,1:3),               &
                tmp_in(0:im,0:km),prs_in(0:im,0:km),                   &
                spc_in(0:im,0:km,1:num_species) )
    endif
    !
  end subroutine alloinflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine alloinflow.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply bounday conditions to geometrical     |
  !| variables.                                                        |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 14-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine geombc
    !
    use commfunc,  only : gradextrp
    !
    ! local data
    integer :: i,j,k,l
    real(real_kind) :: fex(4,10)
    !
    if(jrk==0) then
      !
      j=0
      !
      if(bctype(3)==41) then
        do k=0,km
        do i=0,im
          !
          fex(:,1) =gradextrp(qbou=dxi(i,0,k,1,1),q1st=dxi(i,1,k,1,1))
          fex(:,2) =gradextrp(qbou=dxi(i,0,k,1,2),q1st=dxi(i,1,k,1,2))
          fex(:,3) =gradextrp(qbou=dxi(i,0,k,1,3),q1st=dxi(i,1,k,1,3))
          fex(:,4) =gradextrp(qbou=dxi(i,0,k,2,1),q1st=dxi(i,1,k,2,1))
          fex(:,5) =gradextrp(qbou=dxi(i,0,k,2,2),q1st=dxi(i,1,k,2,2))
          fex(:,6) =gradextrp(qbou=dxi(i,0,k,2,3),q1st=dxi(i,1,k,2,3))
          fex(:,7) =gradextrp(qbou=dxi(i,0,k,3,1),q1st=dxi(i,1,k,3,1))
          fex(:,8) =gradextrp(qbou=dxi(i,0,k,3,2),q1st=dxi(i,1,k,3,2))
          fex(:,9) =gradextrp(qbou=dxi(i,0,k,3,3),q1st=dxi(i,1,k,3,3))
          fex(:,10)=gradextrp(qbou=jacob(i,0,k),  q1st=jacob(i,1,k))
          !
          do l=1,4
            dxi(i,-l,k,1,1)=fex(l,1) 
            dxi(i,-l,k,1,2)=fex(l,2) 
            dxi(i,-l,k,1,3)=fex(l,3) 
            dxi(i,-l,k,2,1)=fex(l,4) 
            dxi(i,-l,k,2,2)=fex(l,5) 
            dxi(i,-l,k,2,3)=fex(l,6) 
            dxi(i,-l,k,3,1)=fex(l,7) 
            dxi(i,-l,k,3,2)=fex(l,8) 
            dxi(i,-l,k,3,3)=fex(l,9) 
            jacob(i,-l,k)  =fex(l,10)
          enddo
          !
        enddo
        enddo
      endif
      !
    endif
    !
    if(jrk==jrkm) then
      !
      j=0
      !
      if(bctype(4)==41) then
        do k=0,km
        do i=0,im
          !
          dxi(i,jm+1:jm+4,k,1,1)=gradextrp(qbou=dxi(i,jm,k,1,1),q1st=dxi(i,jm-1,k,1,1))
          dxi(i,jm+1:jm+4,k,1,2)=gradextrp(qbou=dxi(i,jm,k,1,2),q1st=dxi(i,jm-1,k,1,2))
          dxi(i,jm+1:jm+4,k,1,3)=gradextrp(qbou=dxi(i,jm,k,1,3),q1st=dxi(i,jm-1,k,1,3))
          dxi(i,jm+1:jm+4,k,2,1)=gradextrp(qbou=dxi(i,jm,k,2,1),q1st=dxi(i,jm-1,k,2,1))
          dxi(i,jm+1:jm+4,k,2,2)=gradextrp(qbou=dxi(i,jm,k,2,2),q1st=dxi(i,jm-1,k,2,2))
          dxi(i,jm+1:jm+4,k,2,3)=gradextrp(qbou=dxi(i,jm,k,2,3),q1st=dxi(i,jm-1,k,2,3))
          dxi(i,jm+1:jm+4,k,3,1)=gradextrp(qbou=dxi(i,jm,k,3,1),q1st=dxi(i,jm-1,k,3,1))
          dxi(i,jm+1:jm+4,k,3,2)=gradextrp(qbou=dxi(i,jm,k,3,2),q1st=dxi(i,jm-1,k,3,2))
          dxi(i,jm+1:jm+4,k,3,3)=gradextrp(qbou=dxi(i,jm,k,3,3),q1st=dxi(i,jm-1,k,3,3))
          jacob(i,jm+1:jm+4,k)  =gradextrp(qbou=jacob(i,jm,k),  q1st=jacob(i,jm-1,k))
          !
        enddo
        enddo
      endif
      !
    endif
    !
  end subroutine geombc
  !
  subroutine xyzbc
    !
    use commvar,  only : npdci,npdcj,npdck
    use commfunc, only : gradextrp
    !
    ! local data
    integer :: i,j,k,l
    real(real_kind) :: fex(4,3)
    !
    if(npdci==1) then
      do k=0,km
      do j=0,jm
        !
        fex(:,1) =gradextrp(qbou=x(0,j,k,1),q1st=x(1,j,k,1))
        fex(:,2) =gradextrp(qbou=x(0,j,k,2),q1st=x(1,j,k,2))
        fex(:,3) =gradextrp(qbou=x(0,j,k,3),q1st=x(1,j,k,3))
        !
        do l=1,4
          x(-l,j,k,1)=fex(l,1) 
          x(-l,j,k,2)=fex(l,2) 
          x(-l,j,k,3)=fex(l,3) 
        enddo
        !
      enddo
      enddo
    elseif(npdci==2) then
      do k=0,km
      do j=0,jm
        !
        x(im+1:im+4,j,k,1)=gradextrp(qbou=x(im,j,k,1),q1st=x(im-1,j,k,1))
        x(im+1:im+4,j,k,2)=gradextrp(qbou=x(im,j,k,2),q1st=x(im-1,j,k,2))
        x(im+1:im+4,j,k,3)=gradextrp(qbou=x(im,j,k,3),q1st=x(im-1,j,k,3))
        !
      enddo
      enddo
    endif
    !
    if(npdcj==1) then
      do k=0,km
      do i=0,im
        !
        fex(:,1) =gradextrp(qbou=x(i,0,k,1),q1st=x(i,1,k,1))
        fex(:,2) =gradextrp(qbou=x(i,0,k,2),q1st=x(i,1,k,2))
        fex(:,3) =gradextrp(qbou=x(i,0,k,3),q1st=x(i,1,k,3))
        !
        do l=1,4
          x(i,-l,k,1)=fex(l,1) 
          x(i,-l,k,2)=fex(l,2) 
          x(i,-l,k,3)=fex(l,3) 
        enddo
        !
      enddo
      enddo
    elseif(npdcj==2) then
      do k=0,km
      do i=0,im
        !
        x(i,jm+1:jm+4,k,1)=gradextrp(qbou=x(i,jm,k,1),q1st=x(i,jm-1,k,1))
        x(i,jm+1:jm+4,k,2)=gradextrp(qbou=x(i,jm,k,2),q1st=x(i,jm-1,k,2))
        x(i,jm+1:jm+4,k,3)=gradextrp(qbou=x(i,jm,k,3),q1st=x(i,jm-1,k,3))
        !
      enddo
      enddo
    endif
    !
  end subroutine xyzbc
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply bounday conditions to node state.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 21-04-2022: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine nodebc(nodestat)
    !
    integer,intent(inout) :: nodestat(-hm:im+hm,-hm:jm+hm,-hm:km+hm)
    !
    ! local data
    integer :: n
    !
    do n=1,6
      !
      if(bctype(n)==41 .or. bctype(n)==411 .or. bctype(n)==421) then
        call solidnode(n,nodestat)
      endif
      !
    enddo
    !
  end subroutine nodebc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine nodebc.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply solid bc to nodes.                    |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 21-04-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine solidnode(ndir,nodestat)
    !
    ! arguments
    integer,intent(in) :: ndir
    integer,intent(inout) :: nodestat(-hm:im+hm,-hm:jm+hm,-hm:km+hm)
    !
    ! local data
    integer :: i,j,k
    !
    if(ndir==3) then
      !
      if(jrk==0) then
        !
        j=0
        !
        do k=0,km
        do i=0,im
          !
          nodestat(i,-hm:0,k)=5
          !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==4) then
      !
      if(jrk==jrkm) then
        !
        j=jm
        !
        do k=0,km
        do i=0,im
          !
          nodestat(i,jm:jm+hm,k)=5
          !
        enddo
        enddo
        !
      endif
      !
    else
      stop ' !! ndir not defined @ solidnode'
    endif
    !
  end subroutine solidnode
  !+-------------------------------------------------------------------+
  !| The end of the subroutine solidnode.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply bounday conditions.                   |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine boucon(subtime)
    use keep_sbp63_runtime, only: keep_sbp63_enabled
    !
    use commvar, only : limmbou,conschm,difschm,lcomb,nondimen
    use userdefine, only : udf_bc
    !
    ! arguments
    real(clock_kind),intent(inout),optional :: subtime
    !
    ! local data
    integer :: n
    logical :: compact_stage_wall,split_profile_outlet
    real(clock_kind) :: time_beg
    !
    if(keep_sbp63_enabled) return
    if(bctype(3)==41 .or. bctype(3)==42 .or. bctype(3)==411 .or.       &
       bctype(3)==421) call configure_wall_blowing
    compact_stage_wall=conschm=='743e'.and.difschm=='643c'.and. &
      numq==5.and..not.lcomb.and.nondimen.and.ndims==3.and. &
      trim(flowtype)=='bl'.and.bctype(2)==22.and.bctype(3)==41.and.jrk==0
    compact_stage_wall=compact_stage_wall.or.(explicit_profile_nscbc_corrections_enabled().and. &
      bctype(3)==41.and.jrk==0)
    split_profile_outlet=profile_nscbc_outlet_enabled().and.(difschm=='643e'.or.profile_low_order_nscbc_enabled()).and. &
      .not.explicit_profile_nscbc_corrections_enabled()
    split_profile_outlet=split_profile_outlet.or.(weno_profile_layout().and.profile_nonreflecting_corner_enabled())
    compact_stage_wall=compact_stage_wall.or.(split_profile_outlet.and.jrk==0)
    !
    do n=1,6
      if(n==2.and.compact_stage_wall) then
        if(.not.allocated(compact_stage_wall_velocity)) &
          allocate(compact_stage_wall_velocity(0:im,0:km))
        compact_stage_wall_velocity=0.e0_real_kind
        if(abs(wall_blowing_amplitude)>1.e-10_real_kind) &
          compact_stage_wall_velocity=wall_blowing_velocity()
        call noslip(3,twall(3),supplied_velocity=compact_stage_wall_velocity,outlet_only=.not.split_profile_outlet)
      endif
      !
      if(bctype(n)==12) then
        call inflow_nscbc(n)
      endif
      !
      if(bctype(n)==22) then
        call outflow_nscbc(n,filter_only=split_profile_outlet)
      endif
      !
      if(bctype(n)==52) then
        call farfield_nscbc(n)
      endif
      !
      if(bctype(n)==41) then
        if(compact_stage_wall.and.n==3) then
          if(.not.split_profile_outlet) call noslip(n,twall(n),supplied_velocity=compact_stage_wall_velocity)
        else
          call noslip(n,twall(n))
        endif
      endif
      !
      if(bctype(n)==42) then
        call noslip_adibatic(n)
      endif
      !
      if(bctype(n)==411) then
        call slipisotwall(n,twall(n))
      endif
      !
      if(bctype(n)==421) then
        call slipadibwall(n)
      endif
      !
      if(bctype(n)==50) then
        call zeroextrap(n)
      endif
      !
      if(bctype(n)==51) then
        call farfield(n)
      endif
      !
      if(bctype(n)==60) then
        call symmetry(n)
      endif
      !
      if(bctype(n)==23) then
        call gcnscbc(n,prs_t=pinf)
      endif

      if(bctype(n)==11) then
        call inflow(n)
      endif

      if(bctype(n)==21) then
        call outflow(n)
      endif
      !
      if(bctype(n)==31) then
        call fixbc(n)
      endif
      !
      if(bctype(n)==0) then
        call udf_bc(n)
      endif
      
    enddo
    !
    ! Compatibility GPU stages filter the outlet before the top, then assemble its RHS.
    if(split_profile_outlet) call outflow_nscbc(2,rhs_only=.true.)
    if(split_profile_outlet) call apply_profile_nonreflecting_corner_rhs()
    ! if(present(subtime)) time_beg=ptime()
    !
    ! if(present(subtime)) subtime=subtime+ptime()-time_beg
    !
    return
    !
  end subroutine boucon
  !+-------------------------------------------------------------------+
  !| The end of the subroutine boucon.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply a immersed boundary condition to the  |
  !| sloid body nodes.                                                 |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 30-06-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine immbody(timerept)
    !
    use commtype,  only : sboun
    !
    use commvar,   only : pinf,immbond,num_species,                &
                          num_icell_rank,num_ighost_rank,lreport,  &
                          nondimen
    use commarray, only : nodestat,vel,x,spc
    use commcal,   only : ijkin,ijkcellin
    use fludyna,   only : fvar2q,q2fvar,thermal
    use parallel,  only : ig0,jg0,kg0,npdci,npdcj,npdck,qswap,msize
    use commfunc,  only : median
    use utility,   only : timereporter
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k,m,kb,iss,jss,kss,n,jspec,jq,jb,jc,jsup,ncube,counter
    real(real_kind) :: var_ro,var_u(3),var_t,var_p,var_spc(num_species)
    real(real_kind) :: vel_bou(3),prs_bou,rho_bou,tmp_bou,spc_bou(num_species)
    real(real_kind),allocatable :: vel_icell(:,:),tmp_icell(:),prs_icell(:),spc_icell(:,:),c_dir(:),c_neu(:)
    real(real_kind) :: vel_image(3),tmp_image,prs_image,rho_image,spc_image(num_species)
    real(real_kind),allocatable :: qimag(:,:)
    real(real_kind) :: prslmin,prslmax
    type(sboun),pointer :: pb
    !
    logical,save :: lfirstcal=.true.
    integer,allocatable,save :: nbnode(:),ngnode(:),ijkcub(:,:,:),ijkgho(:,:)
    !
    real(clock_kind) :: time_beg,time_tmp
    real(clock_kind),save :: subtime1=0.0_clock_kind,subtime2=0.0_clock_kind,subtime3=0.0_clock_kind,subtime4=0.0_clock_kind
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    if(npdci==1) then
      iss=0
    else
      iss=1
    endif
    if(npdcj==1) then
      jss=0
    else
      jss=1
    endif
    if(ndims==2) then
      kss=0
    else
      kss=1
    endif
    !
    ncube=2**ndims
    !
    ! go over the boundary nodes
    !
    if(lfirstcal) then
      !
      counter=0
      do jb=1,size(immbond)
        !
        pb=>immbond(jb)
        !
        if(.not. allocated(pb%qimag)) allocate(pb%qimag(numq))
        !
        pb%qimag=0.e0_real_kind
        !
        i=pb%icell(1)-ig0
        j=pb%icell(2)-jg0
        k=pb%icell(3)-kg0
        !
        if( ijkcellin(i,j,k)) then
          !
          counter=counter+1
          !
        endif
        !
      enddo
      !
      allocate(ijkcub(3,ncube,counter))
      allocate(nbnode(counter))
      !
      counter=0
      !
      do jb=1,size(immbond)
        !
        pb=>immbond(jb)
        !
        i=pb%icell(1)-ig0
        j=pb%icell(2)-jg0
        k=pb%icell(3)-kg0
        !
        if( ijkcellin(i,j,k)) then
          !
          counter=counter+1
          !
          nbnode(counter)=jb
          !
          do m=1,ncube
            if(pb%icell_ijk(m,1)>=0) then
              ijkcub(1,m,counter)=pb%icell_ijk(m,1)
              ijkcub(2,m,counter)=pb%icell_ijk(m,2)
              ijkcub(3,m,counter)=pb%icell_ijk(m,3)
            else
              stop ' !! ERROR in determining pb%icell_ijk @ immbody'
            endif
          enddo
        endif
        !
      enddo
      !
      counter=0
      do jb=1,size(immbond)
        !
        pb=>immbond(jb)
        !
        i=pb%igh(1)-ig0
        j=pb%igh(2)-jg0
        k=pb%igh(3)-kg0
        !
        if(i>=0 .and. i<=im .and. &
           j>=0 .and. j<=jm .and. &
           k>=0 .and. k<=km ) then
          !
          counter=counter+1
          !
        endif
        !
      enddo
      !
      allocate(ngnode(counter),ijkgho(3,counter))
      !
      counter=0
      do jb=1,size(immbond)
        !
        pb=>immbond(jb)
        !
        i=pb%igh(1)-ig0
        j=pb%igh(2)-jg0
        k=pb%igh(3)-kg0
        !
        if(i>=0 .and. i<=im .and. &
           j>=0 .and. j<=jm .and. &
           k>=0 .and. k<=km ) then
          !
          counter=counter+1
          !
          ngnode(counter)=jb
          !
          ijkgho(1,counter)=i
          ijkgho(2,counter)=j
          ijkgho(3,counter)=k
          !
        endif
        !
      enddo
      !
      lfirstcal=.false.
      !
    endif
    !
    allocate( vel_icell(ncube,3),tmp_icell(ncube),prs_icell(ncube),spc_icell(ncube,num_species), &
              c_dir(ncube),c_neu(ncube))
    allocate(qimag(numq,1:size(immbond)))
    !
    do jc=1,msize(nbnode)
      !
      jb=nbnode(jc)
      !
      pb=>immbond(jb)
      !
      prslmin= 1.e10_real_kind
      prslmax=-1.e10_real_kind
      do m=1,ncube
        !
        i=ijkcub(1,m,jc)
        j=ijkcub(2,m,jc)
        k=ijkcub(3,m,jc)
        !
        vel_icell(m,:)=vel(i,j,k,:)
        tmp_icell(m)  =tmp(i,j,k)
        prs_icell(m)  =prs(i,j,k)
        spc_icell(m,:)=spc(i,j,k,:)
        !
        prslmin=min(prslmin,prs(i,j,k))
        prslmax=max(prslmax,prs(i,j,k))
        !
      enddo
      !
      c_dir=pb%coef_dirichlet
      ! c_neu=pb%coef_neumann
      !
      vel_image(1)=dot_product(c_dir,vel_icell(:,1))
      vel_image(2)=dot_product(c_dir,vel_icell(:,2))
      vel_image(3)=dot_product(c_dir,vel_icell(:,3))
      !
      tmp_image   =dot_product(c_dir,tmp_icell)
      !
      ! prs_image   =dot_product(c_neu,prs_icell)
      prs_image   =dot_product(c_dir,prs_icell)
      ! prs_image   =median(prs_image,prslmin,prslmin)
      !
      if(nondimen) then 
        !
        rho_image=thermal(pressure=prs_image,temperature=tmp_image)
        spc_image=1.e0_real_kind
        !
      else
        !
        do i=1,num_species
          !
          spc_image(i)=dot_product(c_dir,spc_icell(:,i))
          !
        enddo
        rho_image=thermal(pressure=prs_image,temperature=tmp_image,species=spc_image)
        !
      endif
      !
      if(nondimen) then 
        call fvar2q(       q=pb%qimag(:),                         &
                    density=rho_image,  velocity=vel_image(:),    &
                    pressure=prs_image,  species=spc_image(:)     )
      else
        call fvar2q(       q=pb%qimag(:),                         &
                    density=rho_image,     velocity=vel_image(:), &
                    temperature=tmp_image, species=spc_image(:)   )
      endif
      !
    enddo
    !
    if(present(timerept)) then
      if(timerept) then
      subtime1=subtime1+ptime()-time_beg
      time_tmp=ptime()
      endif
    endif
    !
    call syncqimag_nonlocal(timerept=ltimrpt)
    ! call syncqimag_nonlocal(subtime1=subtime2,subtime2=subtime3, &
    !                         subtime3=subtime4)
    !
    if(present(timerept)) then
      if(timerept) then
      subtime2=subtime2+ptime()-time_tmp
      time_tmp=ptime()
      endif
    endif
    !
    ! call syncqimag(qimag(:,1:counter))
    !
    do jc=1,msize(ngnode)
      !
      jb=ngnode(jc)
      !
      pb=>immbond(jb)
      !
      i=ijkgho(1,jc)
      j=ijkgho(2,jc)
      k=ijkgho(3,jc)
      !
      if(nondimen) then 
        call q2fvar(        q=pb%qimag,                   &
                      density=var_ro,                     &
                      velocity=var_u(:),                  &
                      pressure=var_p,                     &
                      temperature=var_t                   )
      else
        call q2fvar(        q=pb%qimag,                   &
                      density=var_ro,                     &
                      velocity=var_u(:),                  &
                      pressure=var_p,                     &
                      temperature=var_t,                  &
                      species=var_spc(:)                  )
      endif
      !
      if(pb%nodetype=='g') then
        ! for ghost nodes
        !
        vel(i,j,k,1)= -1.e0_real_kind*var_u(1)*pb%dis2ghost/pb%dis2image
        vel(i,j,k,2)= -1.e0_real_kind*var_u(2)*pb%dis2ghost/pb%dis2image
        vel(i,j,k,3)= -1.e0_real_kind*var_u(3)*pb%dis2ghost/pb%dis2image
          ! tmp(i,j,k)=tinf-(var_t-tinf)*pb%dis2ghost/pb%dis2image
        ! adiabatic
        ! tmp(i,j,k)=var_t
        tmp(i,j,k)=twall(3)-(var_t-twall(3))*pb%dis2ghost/pb%dis2image

        prs(i,j,k)=var_p
        if(nondimen) then 
          rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          spc(i,j,k,:)=1.e0_real_kind
        else
          spc(i,j,k,:)=var_spc(:)
          rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        ! print*,i,j,k,vel(i,j,k,:)
        !
      elseif(pb%nodetype=='b') then
        ! for boundary nodes
        
        ! print*,pb%x

        vel(i,j,k,1)=0.e0_real_kind
        vel(i,j,k,2)=0.e0_real_kind
        vel(i,j,k,3)=0.e0_real_kind
        ! aidabatic
        ! tmp(i,j,k)=var_t
        tmp(i,j,k)=twall(3)
        prs(i,j,k)=var_p
        !
        if(nondimen) then 
          rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          spc(i,j,k,:)=1.e0_real_kind
        else
          spc(i,j,k,:)=var_spc(:)
          rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif 
        !    
        !
      ! elseif(pb%nodetype=='f') then
      !   ! for force nodes
      !   vel(i,j,k,:)=0.5d0*var_u(:)
      !     tmp(i,j,k)=0.5d0*(tinf+var_t)
      !     prs(i,j,k)=var_p
      !   rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
      !   !
      !   spc(i,j,k,:)=1.d0
      !   !
      ! else
      !   stop ' ERROR @ immbody'
      endif
      if(nondimen) then 
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  pressure=prs(i,j,k),       &
                    species=spc(i,j,k,:)                               )
      else
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    & 
                    species=spc(i,j,k,:)                               )
      endif
      !
      ! if(jb==1)  then
      !   print*,mpirank,'|',jb,'-',pb%icell_rank,pb%ighst_rank
      ! endif
      !
    enddo
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      if(nodestat(i,j,k)==5) then
        ! inner solid
      ! if(nodestat(i,j,k)>0) then
        ! all solid nodes
        !
        vel(i,j,k,1)=0.e0_real_kind
        vel(i,j,k,2)=0.e0_real_kind
        vel(i,j,k,3)=0.e0_real_kind
        ! tmp(i,j,k)  =twall(3)
        tmp(i,j,k)  =tinf
        prs(i,j,k)  =pinf
        if(nondimen) then 
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          spc(i,j,k,:)=spcinf
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        if(nondimen) then 
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),       &
                      species=spc(i,j,k,:)                               )
        else
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                      species=spc(i,j,k,:)                               )
        endif
        !
      endif
      !
    enddo
    enddo
    enddo
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime3=subtime3+ptime()-time_tmp
      subtime4=subtime4+ptime()-time_beg
      !
      if(lio .and. lreport) then
        call timereporter(routine='immbody..',timecost=subtime4, &
                          message='immersed boundary calculation')
        call timereporter(routine='--immbody',timecost=subtime1, &
                          message='image nodes')
        call timereporter(routine='--immbody',timecost=subtime2, &
                          message='ghost nodes')
        call timereporter(routine='--immbody',timecost=subtime3, &
                          message='ghost nodes')
      endif
      !
      endif
    endif
    !
    ! call mpistop
    !
    return
    !
  end subroutine immbody
  !+-------------------------------------------------------------------+
  !| The end of the subroutine immbody.                                |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to synconize immbond(jb)%qimag for only   |
  !| nonelocal element.                                                |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 21-Jun-2022: Created by J. Fang @ STFC Daresbury Laboratory       |
  !+-------------------------------------------------------------------+
  subroutine syncqimag_nonlocal(timerept)
    !
    use commtype, only : sboun
    use parallel, only : mpirankmax,pswapall,ptabupd,msize,mpi_ibcom,  &
                         subcomm_group,pgather_int_comm
    use commvar,  only : immbond,lreport
    use utility,  only : timereporter
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: nsize,jb,js,kb,qsize,jrank,krank,qzmax,offset,bignumber,jsend,n,nnl
    integer,allocatable :: recorder(:,:)
    integer,allocatable,save :: isendtable(:),irecvtable(:), &
                                isend(:),irecv(:), &
                                num_bound_elemt_send(:),num_bound_elemt_recv(:)
    real(real_kind),allocatable :: q2send(:,:),q2recv(:,:)
    type(sboun),pointer :: pbon
    !
    real(clock_kind) :: time_beg,time_tmp
    real(clock_kind),save :: subtime=0.0_clock_kind
    !
    integer,save :: nsend,nrecv,rank2coll,ibcom_rank,ibcom_size
    integer,allocatable :: mpirank_glob(:)
    !
    logical,save :: lfirstcal=.true.
    logical,save :: lactive=.false.
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif
    !
    if(lfirstcal) then
      !
      nnl=0
      do jb=1,size(immbond)
        !
        pbon=>immbond(jb)
        !
        if(pbon%cellin) then
          if(pbon%locality=='n') then
            do js=1,size(pbon%ighst_rank_all)
              jrank=pbon%ighst_rank_all(js)
              if(jrank==mpirank) cycle
              nnl=nnl+1
            enddo
          endif
        endif
        !
      enddo
      !
      ! print*,mpirank,'|',nnl
      !
      allocate(isendtable(0:mpirankmax),irecvtable(0:mpirankmax), &
               recorder(0:mpirankmax,nnl))
      !
      isendtable=0
      recorder=0
      nsend=0
      !
      ! call mpistop
      !
      ! first establish the sending table for nonlocal elements.
      do jb=1,size(immbond)
        !
        pbon=>immbond(jb)
        !
        if(pbon%cellin) then
          !
          if(pbon%locality=='n') then
            ! non-local element identified.
            !
            do js=1,size(pbon%ighst_rank_all)
              !
              jrank=pbon%ighst_rank_all(js)
              !
              if(jrank==mpirank) cycle
              !
              isendtable(jrank)=isendtable(jrank)+1
              !
              recorder(jrank,isendtable(jrank))=jb
              !
              nsend=nsend+1
              !
            enddo
            !
            ! if(size(pbon%ighst_rank_all)>1) then
            !   print*,mpirank,'|',pbon%ighst_rank_all
            ! endif
            !
          elseif(pbon%locality=='l') then
          else
            print*,'jb=',jb,'rank=',mpirank
            stop ' !! ERROR !! in pbon%locality @ syncqimag_nonlocal '
          endif
          !
        endif
        !
      enddo
      !
      ! print*,mpirank,'|',nsend
      !
      irecvtable=pswapall(isendtable)
      !
      if(nsend>0) then
        !
        allocate(num_bound_elemt_send(1:nsend))
        !
        n=0
        do jrank=0,mpirankmax
          !
          do jsend=1,isendtable(jrank)
            !
            n=n+1
            !
            num_bound_elemt_send(n)=recorder(jrank,jsend)
            !
              ! if(num_bound_elemt_send(n)==352) then
              !   print*,mpirank,'~',jrank,jsend
              ! endif
              !
            ! if(mpirank==1) then
            !   print*,n,num_bound_elemt_send(n),'|',mpirank,'->',jrank
            ! endif
            !
          enddo
          !
        enddo
        !
      endif
      !
      call ptabupd(num_bound_elemt_send, num_bound_elemt_recv, &
                   isendtable,irecvtable)
      !
      nrecv=msize(num_bound_elemt_recv)
      !
      if(sum(irecvtable) .ne. size(num_bound_elemt_recv)) then
        print*,mpirank,'-',sum(irecvtable),size(num_bound_elemt_recv)
        print*,' !! WARNING !! sum of  irecvtable not compatable with size of num_bound_elemt_recv'
      endif
      !
      ! print*,mpirank,'|',nsend,nrecv
      !
      if(nsend==0 .and. nrecv==0) then
        rank2coll=-1
        lactive=.false.
      else
        rank2coll=mpirank
        lactive=.true.
      endif
      !
      call subcomm_group(rank2coll,mpi_ibcom,ibcom_rank,ibcom_size)
      !
      if(lactive) then
        !
        allocate(mpirank_glob(0:ibcom_size-1))
        allocate(isend(0:ibcom_size-1),irecv(0:ibcom_size-1))
        !
        call pgather_int_comm(var=mpirank,data=mpirank_glob,comm=mpi_ibcom)
        !
        ! print*,mpirank,'-',ibcom_rank,':',mpirank_glob
        !
        do jrank=0,ibcom_size-1
          !
          krank=mpirank_glob(jrank)
          !
          isend(jrank)=isendtable(krank)
          irecv(jrank)=irecvtable(krank)
          !
        enddo
        !
        ! print*,mpirank,'-',irecvtable
        ! print*,mpirank,'-',irecv
        !
      endif
      !
      ! if(allocated(irecvtable) .and. size(irecvtable)>0) then
      !   !
      !   n=0
      !   do jrank=0,mpirankmax
      !     do jsend=1,irecvtable(jrank)
      !       !
      !       n=n+1
      !       !
      !       if(mpirank==1) then
      !         print*,' ** rank ',mpirank,'recv element',num_bound_elemt_recv(n),' from ',jrank
      !         !
      !         jb=num_bound_elemt_recv(n)
      !         !
      !         print*,' ** image node is in rank: ',immbond(jb)%icell_rank,  &
      !                    'ghost node is in rank: ',immbond(jb)%ighst_rank
      !         !
      !       endif
      !       !
      !     enddo
      !   enddo
      !   !
      ! endif
      !
      deallocate(recorder)
      !
      lfirstcal=.false.
      !
    endif
    !
    if(lactive) then
      !
      allocate(q2send(numq,nsend),q2recv(numq,nrecv))
      !
      ! pack the data to send
      do n=1,nsend
        !
        jb=num_bound_elemt_send(n)
        !
        q2send(:,n)=immbond(jb)%qimag(:)
        !
      enddo
      !
      ! data passing via alltoall
      call ptabupd(q2send,q2recv,isend,irecv,comm=mpi_ibcom)
      !
      ! unpack received data
      do n=1,nrecv
        !
        jb=num_bound_elemt_recv(n)
        immbond(jb)%qimag(:)=q2recv(:,n)
        !
      enddo
      !
      deallocate(q2send,q2recv)
      !
    endif
    ! print*,mpirank,'|',isendtable
    ! print*,mpirank,'-',sum(irecvtable),size(num_bound_elemt_recv)
    !
    ! call mpistop
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport) call timereporter(routine='syncqimag_nonlocal', &
                                              timecost=subtime, &
                                              message='sync immersed nodesy')
      !
      endif
    endif
    !
  end subroutine syncqimag_nonlocal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine syncqimag_nonlocal.                     |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to synconize immbond(jb)%qimag            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 16-Jul-2021: Created by J. Fang @ STFC Daresbury Laboratory       |
  !+-------------------------------------------------------------------+
  subroutine syncqimag(qin)
    !
    use commtype, only : sboun
    use parallel, only : psum,ptabupd,mpirankmax,pgather,bcast,pscatter
    use commvar,  only : immbond,imb_node_have,imb_node_need,          &
                         num_ighost_rank,numq,imbroot
    !
    ! arguments
    real(real_kind),intent(in) :: qin(:,:)
    !
    ! local data
    integer :: nsize,nsend,jb,kb,qsize,jrank,qzmax,offset
    integer :: qztable(0:mpirankmax)
    real(real_kind),allocatable :: buf(:,:),qimmb(:,:),q2send(:,:),qboud(:,:)
    integer,allocatable :: icell_order(:)
    real(real_kind) :: epslion=1.e-10_real_kind
    !
    logical,save :: lfirstcal=.true.
    !
    nsize=size(immbond)
    nsend=size(imb_node_need)
    !
    if(lfirstcal) then
      !
      qsize=size(qin,2)
      !
      call ptabupd(qsize,qztable)
      !
      qzmax=0
      do jrank=0,mpirankmax
        if(qztable(jrank)>qzmax) then
          imbroot=jrank
          qzmax=qztable(jrank)
        endif
      enddo
      !
      if(mpirank==imbroot) then
        write(*,'(3(A,I0))')'  ** imb root rank= ',imbroot, &
                            ', local size: ',qsize,', total imb size: ',nsize
      endif
      !
      lfirstcal=.false.
      !
    endif
    !
    call pgather(qin,buf,imbroot)
    !
    allocate(qimmb(numq,nsize),q2send(numq,nsend))
    !
    if(mpirank==imbroot) then
      !
      do jb=1,nsize
        !
        kb=imb_node_have(jb)
        !
        qimmb(:,kb)=buf(:,jb)
        !
        if(.not. allocated(immbond(kb)%qimag)) allocate(immbond(kb)%qimag(numq))
        !
        immbond(kb)%qimag(:)=qimmb(:,kb)
        !
      enddo
      !
      ! pack data send to each ranks
      do jb=1,nsend
        !
        kb=imb_node_need(jb)
        !
        q2send(:,jb)=qimmb(:,kb)
        !
      enddo
      !
    endif
    !
    call pscatter(q2send,qboud,num_ighost_rank,rank=imbroot)
    !
    if(mpirank==0) then
      offset=0
    else
      offset=0
      do jrank=1,mpirank
        offset=offset+num_ighost_rank(jrank-1)
      enddo
    endif
    !
    ! print*,mpirank,'|',offset
    !
    if(mpirank.ne.imbroot) then
      !
      do jb=1,size(qboud,2)
        !
        kb=imb_node_need(jb+offset)
        !
        if(.not. allocated(immbond(kb)%qimag)) allocate(immbond(kb)%qimag(numq))
        !
        immbond(kb)%qimag(:)=qboud(:,jb)
        !
        ! if(jb==size(qboud,2)) then
        !   print*,mpirank,'|',jb,kb
        ! endif
        !
      enddo
      !
    endif
    !
    ! nsize=size(asboun)
    ! !
    ! allocate(buf(1:numq,1:nsize))
    ! !
    ! do jb=1,nsize
    !   buf(1:numq,jb)=asboun(jb)%qimag(1:numq)
    ! enddo
    ! !
    ! buf=psum(buf)
    ! !
    ! do jb=1,nsize
    !   asboun(jb)%qimag(1:numq)=buf(1:numq,jb)
    ! enddo
    ! !
    ! deallocate(buf)
    !
    return
    !
  end subroutine syncqimag
  !+-------------------------------------------------------------------+
  !| The end of the subroutine syncisup.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply corner bc.                            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 06-03-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine corner4nscbc
    !
    use fludyna,   only : fvar2q,q2fvar,thermal,sos
    use commfunc,  only : extrapolate
    !
    integer :: i,j,k,n,jspec
    real(real_kind) :: css,ue,pe,roe
    !
    ! 
    !
    !+---------+
    !| edge 1  |
    !+---------+
    if(irk==0 .and. jrk==0) then
      i=0
      j=0
      !
      do k=ks,ke
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
        css=sos(tmp(i,j,k))
        ue  =extrapolate(vel(i+1,j,k,1),vel(i+2,j,k,1),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i+1,j,k),  prs(i+2,j,k),  dv=0.e0_real_kind)
        roe =extrapolate(rho(i+1,j,k),  rho(i+2,j,k),  dv=0.e0_real_kind)
        !
        vel(i,j,k,1)=0.5e0_real_kind*(prs_in(j,k)-pe)/(rho(i,j,k)*css)+0.5e0_real_kind*(vel_in(j,k,1)+ue)
        vel(i,j,k,2)=vel_in(j,k,2)
        vel(i,j,k,3)=vel_in(j,k,3)
        prs(i,j,k)  =0.5e0_real_kind*(prs_in(j,k)+pe)+0.5e0_real_kind*rho(i,j,k)*css*(vel_in(j,k,1)-ue)
        rho(i,j,k)  =rho_in(j,k)*(prs(i,j,k)/prs_in(j,k))**(1.e0_real_kind/gamma)
        !
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        !
        spc(i,j,k,:)=spc_in(j,k,:)
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
      enddo
      !
    endif
    !
    !+---------+
    !| edge 2  |
    !+---------+
    if(irk==0 .and. jrk==jrkm) then
      i=0
      j=jm
      !
      do k=ks,ke
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
        css=sos(tmp(i,j,k))
        ue  =extrapolate(vel(i+1,j,k,1),vel(i+2,j,k,1),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i+1,j,k),  prs(i+2,j,k),  dv=0.e0_real_kind)
        roe =extrapolate(rho(i+1,j,k),  rho(i+2,j,k),  dv=0.e0_real_kind)
        !
        vel(i,j,k,1)=0.5e0_real_kind*(prs_in(j,k)-pe)/(rho(i,j,k)*css)+0.5e0_real_kind*(vel_in(j,k,1)+ue)
        vel(i,j,k,2)=vel_in(j,k,2)
        vel(i,j,k,3)=vel_in(j,k,3)
        prs(i,j,k)  =0.5e0_real_kind*(prs_in(j,k)+pe)+0.5e0_real_kind*rho(i,j,k)*css*(vel_in(j,k,1)-ue)
        rho(i,j,k)  =rho_in(j,k)*(prs(i,j,k)/prs_in(j,k))**(1.e0_real_kind/gamma)
        !
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        !
        spc(i,j,k,:)=spc_in(j,k,:)
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
      enddo
      !
    endif
    !
    !+---------+
    !| edge 3  |
    !+---------+
    if(irk==irkm .and. jrk==0) then
      i=im
      j=0
      !
      do k=ks,ke
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
        do n=1,numq
          q(i,j,k,n)=0.5e0_real_kind*(extrapolate(q(i,j-1,k,n),q(i,j-2,k,n),0.e0_real_kind)+ &
                            extrapolate(q(i,j+1,k,n),q(i,j+2,k,n),0.e0_real_kind))
        enddo
        call fvar2q(          q=  q(i,j,k,:),                          &
                        density=rho(i,j,k),                            &
                       velocity=vel(i,j,k,:),                          &
                       pressure=prs(i,j,k),                            &
                        species=spc(i,j,k,:)                           )
      enddo
      !
    endif
    !
    !+---------+
    !| edge 4  |
    !+---------+
    if(irk==irkm .and. jrk==jrkm) then
      i=im
      j=jm
      !
      do k=ks,ke
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
        do n=1,numq
          q(i,j,k,n)=0.5e0_real_kind*(extrapolate(q(i,j-1,k,n),q(i,j-2,k,n),0.e0_real_kind)+  &
                            extrapolate(q(i,j-1,k,n),q(i,j-2,k,n),0.e0_real_kind))
        enddo
        call fvar2q(          q=  q(i,j,k,:),                          &
                        density=rho(i,j,k),                            &
                       velocity=vel(i,j,k,:),                          &
                       pressure=prs(i,j,k),                            &
                        species=spc(i,j,k,:)                           )
      enddo
      !
    endif
    !
  end subroutine corner4nscbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine corner4nscbc.                           |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply inflow bc.                            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 24-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine initialize_x_inflow_target()
    ! Construct target buffers, not the flow state; shared with GPU initialization.
    call alloinflow(1)
    if(trim(flowtype)=='jet') then
      call jetinflow
    elseif(trim(flowtype)=='mixlayer') then
      call mixlayerinflow
    elseif(trim(flowtype)=='channel') then
      call channelinflow
    elseif(trim(flowtype)=='bl'.or.trim(flowtype)=='swbli'.or.trim(flowtype)=='swbli_prescribed'.or. &
      trim(flowtype)=='1dflame') then
      call profileinflow
    else
      call freestreaminflow
    endif
    inflow_first_call=.false.
  end subroutine initialize_x_inflow_target

  subroutine inflow(ndir)
    !
    use commvar,   only : turbmode,nondimen,spcinf,rkstep
    use fludyna,   only : thermal,fvar2q,q2fvar,sos,thermal_roundtrip_rtol
    use commfunc,  only : extrapolate
    use commarray, only : tke,omg
    use userdefine,only : udf_inflow_fluc
#ifdef COMB
    use thermchem, only : aceval,gammarmix
#endif
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspc
    real(real_kind) :: css,csse,ub,pe,roe,ue,pwave_out,pwave_in,malo,rho_ref,cs_ref,blend,rp,rm,te
    real(real_kind) :: ce,ri_plus,ri_mins,cb,sb,gmr,tmp_target,tmp_scale,vnormal
    real(real_kind) :: spce(1:num_species)
    !
    !
    call configure_profile_inflow
    if(ndir==1 .and. irk==0) then
      !   
      if(inflow_first_call) then
        call initialize_x_inflow_target()
        !
      endif
      !
      i=0
      !
      if(rkstep==1) then
        !
        if(turbinf=='intp')  then
          call inflowintp
        elseif(turbinf=='intx')  then
          call inflowintx
        elseif(turbinf=='udef')  then
          call udf_inflow_fluc(vel_prof,vel_in)
        endif
        !
      endif
      !
      do k=0,km
      do j=0,jm

        ! ue  = extrapolate(vel(i+1,j,k,1),      vel(i+2,j,k,1),    dv=0.d0)
        ! ce  = extrapolate(sos(tmp(i+1,j,k),spc(i+1,j,k,:)),   &
        !                   sos(tmp(i+2,j,k),spc(i+2,j,k,:)), dv=0.d0)
        ! te=extrapolate(tmp(i+1,j,k),     tmp(i+2,j,k),    dv=0.d0)
        ! do jspc=1,num_species
        !   spce(jspc)=extrapolate(spc(i+1,j,k,jspc),                  &
        !                          spc(i+2,j,k,jspc),dv=0.d0)
        ! enddo

        ! malo=vel(i,j,k,1)/sos(tmp(i,j,k),spc(i,j,k,:))

        ! gmr=gammarmix(tmp_in(j,k),spc_in(j,k,:))

        ! css=sos(tmp_in(j,k),spc_in(j,k,:))
        
        ! ri_plus=vel_in(j,k,1)+2.d0*css/(gmr-1.d0)
        ! ri_mins=ue           -2.d0*ce /(gmr-1.d0)

        ! if(malo>=1.d0) then
        !   rp=ri_plus
        !   rm=ri_mins
        ! else
        !   rp=ri_plus
        !   rm=ri_mins*(1.d0-malo)+ri_plus*malo
        ! endif

        ! ub=0.5d0*(rp+rm)
        ! cb=0.25d0*(gmr-1.d0)*(rp-rm)
        ! sb=css*css/(gmr*rho_in(j,k)**(gmr-1.d0))

        ! rho(i,j,k)=(cb*cb/(gmr*sb))**(1.d0/(gmr-1.d0))
        ! prs(i,j,k)=rho(i,j,k)*cb*cb/gmr
        ! vel(i,j,k,1)=ub
        ! vel(i,j,k,2)=vel_in(j,k,2)
        ! vel(i,j,k,3)=vel_in(j,k,3)

        ! spc(i,j,k,:)=spc_in(j,k,:)

        ! rho_ref = rho(i+1,j,k)
        ! css=sos(tmp_prof(j),spc_prof(j,:))

          tmp_target=thermal(pressure=prs_in(j,k),density=rho_in(j,k), &
                             species=spc_in(j,k,:))
          tmp_scale=max(1.e0_real_kind,abs(tmp_in(j,k)),abs(tmp_target))
          if(abs(tmp_in(j,k)-tmp_target)>thermal_roundtrip_rtol*tmp_scale) then
            stop 'bctype=11 inlet temperature is inconsistent with rho, pressure, and species'
          endif

          malo=huge(1.e0_real_kind)
          if(profile_inflow_mach_pressure) then
            if(tmp_in(j,k)<=0.e0_real_kind) then
              stop 'bctype=11 mach_pressure requires positive profile temperature'
            endif
            css=sos(tmp_in(j,k),spc_in(j,k,:))
            vnormal=dot_product(vel_in(j,k,:),bnorm_i0(j,k,:))
            malo=vnormal/css
            if(malo<0.e0_real_kind) then
              stop 'bctype=11 mach_pressure requires non-negative inward normal velocity'
            endif
          endif

          if((.not.profile_inflow_mach_pressure) .or. malo>=1.e0_real_kind) then
            ! Complete-state mode and locally supersonic inflow.
            rho(i,j,k)  =rho_in(j,k)
            vel(i,j,k,:)=vel_in(j,k,:)
            spc(i,j,k,:)=spc_in(j,k,:)
            prs(i,j,k)  =prs_in(j,k)
            tmp(i,j,k)  =tmp_target
          else
            ! Locally subsonic inflow: prescribe velocity and temperature,
            ! while pressure is determined by the interior solution.
            vel(i,j,k,:)=vel_in(j,k,:)
            spc(i,j,k,:)=spc_in(j,k,:)
            tmp(i,j,k)=tmp_in(j,k)
            prs(i,j,k)=extrapolate(prs(i+1,j,k),prs(i+2,j,k),dv=0.e0_real_kind)
            if(prs(i,j,k)<=0.e0_real_kind) then
              stop 'bctype=11 mach_pressure extrapolated non-positive pressure'
            endif
            rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k), &
                               species=spc(i,j,k,:))
          endif
          ! vel(i,j,k,2:3)=vel_in(j,k,2:3)
          ! spc(i,j,k,:)  =spc_in(j,k,:)
          ! tmp(i,j,k)    =tmp_in(j,k)

          ! prs(i,j,k)  =extrapolate(prs(i+1,j,k),   prs(i+2,j,k),  dv=0.d0)

          ! pe  = extrapolate(prs(i+1,j,k),   prs(i+2,j,k),  dv=0.d0)
          ! ue  = extrapolate(vel(i+1,j,k,1), vel(i+2,j,k,1),  dv=0.d0)

          ! pwave_in   = pinf
          ! malo=vel_in(j,k,1)/css
          ! blend=0.5d0*(tanh((malo-1.d0)*6.d0)+1.d0) ! (-3~3)~0-1

          ! prs(i,j,k)  =(0.5d0*(pwave_in+pe)+0.5d0*rho_ref*css*(vel_in(j,k,1)-ue))*(1.d0-blend)+pwave_in*blend
          ! vel(i,j,k,1)=vel_in(j,k,1)+(pinf-prs(i,j,k))/rho_ref/css

        ! endif

        ! ! ub =vel_in(j,k,1)
        ! css=sos(tmp_prof(j),spc_prof(j,:))
        ! !
        ! ub=vel_prof(j,1)
        ! ! ub =vel(i,j,k,1)
        ! !
        ! vel(i,j,k,:)=vel_in(j,k,:)
        ! tmp(i,j,k)  =tmp_in(j,k)
        
        ! spc(i,j,k,:)=spc_in(j,k,:)
        
        ! pe  = extrapolate(prs(i+1,j,k),   prs(i+2,j,k),  dv=0.d0)
        ! ue  = extrapolate(vel(i+1,j,k,1), vel(i+2,j,k,1),  dv=0.d0)

        ! pwave_in   = prs_in(j,k)
        ! malo=ub/css
        ! blend=0.5d0*(tanh((malo-1.d0)*6.d0)+1.d0) ! (-3~3)~0-1
        
        ! ! prs(i,j,k) = pe*(1.d0-blend)+pwave_in*blend

        ! prs(i,j,k)  =(0.5d0*(pwave_in+pe)+0.5d0*rho_ref*css*(vel_in(j,k,1)-ue))*(1.d0-blend)+pwave_in*blend

        ! vel(i,j,k,1)=vel_in(j,k,1)+(pinf-prs(i,j,k))/rho_ref/css

        ! rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        call fvar2q(       q=  q(i,j,k,:),     density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:), temperature=tmp(i,j,k),        &
                     species=spc(i,j,k,:)                                 )
        
        qrhs(i,j,k,:)=0.e0_real_kind
        
      enddo
      enddo
      !
    endif
    !
    ! if(ndir==3 .and. jrk==0) then
    !   !
    !   if(lfirstcal) then
    !     !
    !     call alloinflow(ndir)
    !     !
    !     if(trim(flowtype)=='jet') then
    !       call jetinflow
    !     else
    !       call freestreaminflow
    !     endif
    !     !
    !     lfirstcal=.false.
    !     !
    !   endif
    !   !
    !   i=0
    !   do k=0,km
    !   do j=0,jm
    !     !
    !     css=sos(tmp(i,j,k))
    !     ub =vel(i,j,k,1)
    !     !
    !     if(ub>=css) then
    !       ! supersonic inlet
    !       !
    !       vel(i,j,k,:)=vel_in(j,k,:)
    !       tmp(i,j,k)  =tmp_in(j,k)
    !       prs(i,j,k)  =prs_in(j,k)
    !       rho(i,j,k)  =rho_in(j,k)
    !       !
    !       spc(i,j,k,:)=spc_in(j,k,:)
    !       !
    !     elseif(ub<css .and. ub>=0.d0) then
    !       ! subsonic inlet
    !       ue  =extrapolate(vel(i+1,j,k,1),vel(i+2,j,k,1),dv=0.d0)
    !       pe  =extrapolate(prs(i+1,j,k),  prs(i+2,j,k),  dv=0.d0)
    !       roe =extrapolate(rho(i+1,j,k),  rho(i+2,j,k),  dv=0.d0)
    !       ! csse=extrapolate(sos(tmp(i+1,j,k)),sos(tmp(i+2,j,k)),dv=0.d0)
    !       !
    !       vel(i,j,k,1)=0.5d0*(prs_in(j,k)-pe)/(rho(i,j,k)*css)+0.5d0*(vel_in(j,k,1)+ue)
    !       vel(i,j,k,2)=vel_in(j,k,2)
    !       vel(i,j,k,3)=vel_in(j,k,3)
    !       prs(i,j,k)  =0.5d0*(prs_in(j,k)+pe)+0.5d0*rho(i,j,k)*css*(vel_in(j,k,1)-ue)
    !       rho(i,j,k)  =rho_in(j,k)*(prs(i,j,k)/prs_in(j,k))**(1.d0/gamma)
    !       !
    !       tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
    !       !
    !       spc(i,j,k,:)=spc_in(j,k,:)
    !       !
    !       ! print*,vel_in(j,k,1),rho(i,j,k)
    !       !
    !     else
    !       stop ' !! velocity at inflow error 2 !! @ inflow'
    !     endif
    !     !
    !     call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
    !                velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
    !                 species=spc(i,j,k,:)                               )
    !     !
    !     qrhs(i,j,k,:)=0.d0
    !     !
    !   enddo
    !   enddo
    !   !
    ! endif
    !
    ! call mpistop
    !
  end subroutine inflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine inflow.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to interpolate the inflow turbulence under the |
  !| Taylor forzen hypothesis.                                         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-04-2023: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine inflowintx
    !
    use commvar, only : time,roinf,uinf,vinf,tinf,im,jm,km,spcinf
    use commarray,only: x
    use hdf5io
    use parallel,only : mpi_imin,mpirankname,pmax,pmin
    use interp,  only : interlinear
    use fludyna, only : thermal
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    integer :: i,j,k,jsp
    integer :: indim(3)
    integer,save :: idim
    real(real_kind),allocatable,save :: xi(:),rhoi(:,:,:),veli(:,:,:,:),       &
                                prsi(:,:,:),tmpi(:,:,:)
    real(real_kind) :: xintsec,umax,umin
    real(real_kind),save :: x0,xm
    real(real_kind),allocatable :: xx(:,:,:),yy(:,:,:),zz(:,:,:)
    logical,save :: loadiniflow=.true.
    !
    if(loadiniflow) then
      !
      indim=h5getdim3d(varname='x',filenma='inflow/flowin.h5')
      !
      idim=indim(1)-1
      !
      allocate( xi(0:idim),rhoi(0:idim,0:jm,0:km),veli(0:idim,0:jm,0:km,1:3), &
                tmpi(0:idim,0:jm,0:km) )
      !
      call h5io_init(filename='inflow/flowin.h5',mode='read',comm=mpi_imin)
      ! !
      ! call h5read(varname='time',var=timeins(n))
      call h5r_real8_1d(varname='x', var=xi(:),dim=idim+1)
      call h5read_istrip_r8(varname='ro', var=rhoi(:,:,:))
      call h5read_istrip_r8(varname='u1', var=veli(:,:,:,1))
      call h5read_istrip_r8(varname='u2', var=veli(:,:,:,2))
      call h5read_istrip_r8(varname='u3', var=veli(:,:,:,3))
      call h5read_istrip_r8(varname='t',  var=tmpi(:,:,:))
      !
      rhoi=1.e0_real_kind*rhoi
      veli=1.e0_real_kind*veli
      tmpi=1.e0_real_kind*tmpi
      ! call h5read(varname='u1', var=flowvarins(0:jm,0:km,2,n),dir='i',display=.false.)
      ! call h5read(varname='u2', var=flowvarins(0:jm,0:km,3,n),dir='i',display=.false.)
      ! call h5read(varname='u3', var=flowvarins(0:jm,0:km,4,n),dir='i',display=.false.)
      ! call h5read(varname='t',  var=flowvarins(0:jm,0:km,5,n),dir='i',display=.false.)
      !
      call h5io_end
      !
      ! xi=xi
      !
      x0=xi(0)
      xm=xi(idim)
      !
      loadiniflow=.false.
      !
      ! allocate(xx(0:idim,0:jm,0:km),yy(0:idim,0:jm,0:km),zz(0:idim,0:jm,0:km))
      ! !
      ! do k=0,km
      ! do j=0,jm
      !   xx(:,j,k)=xi(:)
      !   yy(:,j,k)=x(0,j,k,2)
      !   zz(:,j,k)=x(0,j,k,3)
      ! enddo
      ! enddo
      ! !
      ! call tecbin('testout/tecfield'//mpirankname//'.plt',xx,'x',    &
      !                                              yy,'y',zz,'z',     &
      !                                           rhoi(:,:,:),'ro',    &
      !                                         veli(:,:,:,1),'u',     &
      !                                         veli(:,:,:,2),'v',     &
      !                                         veli(:,:,:,3),'w')
      ! 
    endif
    !
    xintsec=xm-time*uinf
    !
    do while(xintsec<0)
      xintsec=xintsec+(xm-x0)
    enddo
    !
    ! allocate(rho_in(0:jm,0:km),vel_in(0:jm,0:km,1:3),tmp_in(0:jm,0:km),prs_in(0:jm,0:km))
    !
    do i=1,idim
      !
      if(xintsec>=xi(i-1) .and. xintsec<=xi(i)) then
        !
        rho_in       =interlinear(xi(i-1),xi(i),rhoi(i-1,:,:),   rhoi(i,:,:), xintsec)
        vel_in(:,:,1)=interlinear(xi(i-1),xi(i),veli(i-1,:,:,1),veli(i,:,:,1),xintsec)
        vel_in(:,:,2)=interlinear(xi(i-1),xi(i),veli(i-1,:,:,2),veli(i,:,:,2),xintsec)
        vel_in(:,:,3)=interlinear(xi(i-1),xi(i),veli(i-1,:,:,3),veli(i,:,:,3),xintsec)
        tmp_in       =interlinear(xi(i-1),xi(i),tmpi(i-1,:,:),  tmpi(i,:,:),  xintsec)
        !
        exit
        !
      endif
      !
    enddo
    !
    umax=-2.e0_real_kind
    umin=2.e0_real_kind
    do k=0,km
    do j=0,jm
      !
      rho_in(j,k)  =  rho_in(j,k) + roinf
      !
      ! to enforce no back flow
      if(vel_in(j,k,1)+uinf<0.e0_real_kind) then
        vel_in(j,k,1)=uinf
      else
        vel_in(j,k,1)=vel_in(j,k,1) + uinf
      endif
      !
      vel_in(j,k,2)=vel_in(j,k,2)  !+ vinf !vel_prof(j,2)
      vel_in(j,k,3)=vel_in(j,k,3)
      tmp_in(j,k)  = tmp_in(j,k)  + tinf !tmp_prof(j)
      !
      do jsp=1,num_species
        spc_in(j,k,jsp)  = spcinf(jsp)
      enddo
      !
      prs_in(j,k)=thermal(density=rho_in(j,k),temperature=tmp_in(j,k),species=spc_in(j,k,:))
      !
      ! umax=max(umax,vel_in(j,k,1))
      ! umin=min(umin,vel_in(j,k,1))
      !
      
    enddo
    enddo
    !
    ! print*,' ** inf',roinf,uinf,tinf
    ! print*,' ** max and min vel_in1',umax,umin
    ! umax=pmax(umax)
    ! umin=pmin
    ! call tecbin('testout/tecfield'//mpirankname//'.plt',x(0,0:jm,0:km,2),'y',    &
    !                                                     x(0,0:jm,0:km,3),'z',     &
    !                                                     vel_in(:,:,1),'u',     &
    !                                                     vel_in(:,:,2),'v',     &
    !                                                     vel_in(:,:,3),'w')
    ! do k=0,km
    ! do j=0,jm
    ! enddo
    ! enddo
    !
  end subroutine inflowintx
  !+-------------------------------------------------------------------+
  !| The end of the subroutine inflowintx.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to interpolate the inflow turbulence.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 20-10-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine complete_inflow_cpu_file(path,writing,identity,budget,allow_repartition)
    use iso_fortran_env, only: int64
    use astr_precision, only: real_to_word,word_to_real
    use ieee_arithmetic, only: ieee_is_finite
    use mpi
    use commvar, only: ja,ka
    use parallel, only: jg0,kg0,mpi_imin
    use checkpoint_state_io
    character(*),intent(in) :: path
    logical,intent(in) :: writing
    logical,optional,intent(in) :: allow_repartition
    type(checkpoint_state_identity),intent(inout) :: identity
    integer(int64),intent(in) :: budget
    real(real_kind),allocatable :: buffer(:,:,:,:)
    integer(int64) :: metadata(15),remaining
    integer :: slot,m,c,err
    logical :: ready
    if(irk/=0) return
    call allocate_checkpoint_buffer([jm,km,1],0,26,budget,buffer,remaining,mpi_imin)
    metadata=0
    if(writing) then
      ready=allocated(flowvarins).and.allocated(timeins).and..not.inflow_load_initial
      metadata(1:6)=[1_int64,0_int64,int(ninflowslice,int64),int(inflow_last_step,int64), &
        int(merge(1,0,inflow_load_initial),int64),int(merge(1,0,ready),int64)]
      metadata(11:14)=[0_int64,1_int64,2_int64,3_int64]
      metadata(15)=int(merge(1,0,inflow_first_call),int64)
      buffer=0.0_real_kind
      if(ready) then
        call checkpoint_state_require(all(shape(flowvarins)==[jm+1,km+1,5,4]).and.size(timeins)==4, &
          mpi_imin,'CPU inflow cache shape')
        metadata(7:10)=real_to_word(timeins)
        do slot=0,3
          do m=1,5
            c=slot*5+m
            buffer(:,:,1,c)=flowvarins(:,:,m,slot)
          enddo
        enddo
        buffer(:,:,1,21)=rho_in
        buffer(:,:,1,22:24)=vel_in
        buffer(:,:,1,25)=prs_in
        buffer(:,:,1,26)=tmp_in
        call checkpoint_state_require(all(ieee_is_finite(buffer)),mpi_imin,'CPU inflow cache nonfinite')
      endif
    endif
    call checkpoint_state_transfer(path,writing,.true.,[ja+1,ka+1,2],[jg0,kg0,0], &
      [jm,km,1],0,buffer,identity,remaining,mpi_imin,role=8,metadata=metadata, &
      allow_repartition=allow_repartition,repartition_axes=[.false.,.true.,.false.])
    call checkpoint_state_require(metadata(1)==1.and.metadata(2)==0.and. &
      metadata(3)>=3.and.metadata(3)<=99999.and.metadata(4)>=-1.and.metadata(4)<=identity%step.and. &
      all(metadata(5:6)>=0).and.all(metadata(5:6)<=1).and.metadata(5)+metadata(6)==1.and. &
      all(metadata(11:14)==[0_int64,1_int64,2_int64,3_int64]).and.metadata(15)==metadata(5), &
      mpi_imin,'CPU inflow metadata invalid')
    if(.not.writing) then
      call checkpoint_state_require(all(ieee_is_finite(buffer)),mpi_imin,'restored CPU inflow cache nonfinite')
      ninflowslice=int(metadata(3)); inflow_last_step=int(metadata(4))
      inflow_load_initial=metadata(5)==1
      inflow_first_call=metadata(15)==1
      if(allocated(flowvarins)) deallocate(flowvarins)
      if(allocated(timeins)) deallocate(timeins)
      if(metadata(6)==1) then
        if(.not.allocated(rho_in)) call alloinflow(1)
        call checkpoint_state_require(allocated(vel_in).and.allocated(prs_in).and.allocated(tmp_in), &
          mpi_imin,'restored CPU inflow target allocation')
        call checkpoint_state_require(all(shape(rho_in)==[jm+1,km+1]).and. &
          all(shape(vel_in)==[jm+1,km+1,3]).and.all(shape(prs_in)==[jm+1,km+1]).and. &
          all(shape(tmp_in)==[jm+1,km+1]).and.all(lbound(rho_in)==0).and. &
          all(lbound(vel_in)==[0,0,1]).and.all(lbound(prs_in)==0).and.all(lbound(tmp_in)==0), &
          mpi_imin,'restored CPU inflow target shape or bounds')
        allocate(flowvarins(0:jm,0:km,5,0:3),timeins(0:3),stat=err)
        call checkpoint_state_require(err==0,mpi_imin,'CPU inflow cache restore allocation')
        timeins=word_to_real(metadata(7:10))
        call checkpoint_state_require(all(ieee_is_finite(timeins)),mpi_imin,'CPU inflow times nonfinite')
        do slot=0,3
          do m=1,5
            flowvarins(:,:,m,slot)=buffer(:,:,1,slot*5+m)
          enddo
        enddo
        rho_in=buffer(:,:,1,21); vel_in=buffer(:,:,1,22:24)
        prs_in=buffer(:,:,1,25); tmp_in=buffer(:,:,1,26)
      endif
    endif
  end subroutine

  subroutine inflowintp
    !
    use commvar, only : time,nstep,nondimen,num_species,spcinf
    use commfunc,only : cubic
    use parallel,only : mpi_imin
    use fludyna, only : thermal
    use hdf5io
    use tecio
    use output_input_resources, only: inflow_source_path
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    ! local data
    real(real_kind),pointer,dimension(:,:,:) :: vp1,vp2,vp3,vp4
    integer :: n,n2,n0,i,j,k,jsp
    integer :: turn
    character(len=5) :: isname
    integer :: nvp(0:3)
    real(real_kind) :: vartime(0:3),time_final
    real(real_kind) :: time0,deltime,var0,new_deltime,time_scale
    character(len=10) :: varname
    !
    ! call h5io_init(filename='inflow/islice00100.h5',mode='read',comm=mpi_imin)
    ! call h5read(varname='time',var=time_final)
    ! call h5io_end
    ! 
    if(nstep<inflow_last_step) then
      ! this can happen when the solver is recovered from a bakup
      inflow_load_initial=.true.
      inflow_last_step=-1
      !
      deallocate(flowvarins,timeins )
    endif
    !
    if(nstep>inflow_last_step) then
      !
      inflow_last_step=nstep
      !
      if(inflow_load_initial) then
        !
        allocate(flowvarins(0:jm,0:km,1:5,0:3),timeins(0:3) )
        !
        do n=0,3
          !
          if(ninflowslice<=3) then
           write(isname,'(i5.5)')n  ! origin
            ! in case of lacking of inflow slices  
            ! write(isname,'(i5.5)')mod(n,6000)
            ! turn=n/6000
          else 
            write(isname,'(i5.5)')n+ninflowslice-3 ! origin
            ! in case of lacking of inflow slices
            ! write(isname,'(i5.5)')mod(n+ninflowslice-3,6000)
            ! turn=(n+ninflowslice-3)/6000
          endif
          !
          read(isname,*) n0
          call h5io_init(filename=trim(inflow_source_path(n0)),mode='read',comm=mpi_imin)
          !
          call h5read(varname='time',var=timeins(n))
          call h5read(varname='ro', var=flowvarins(0:jm,0:km,1,n),dir='i',display=.false.)
          call h5read(varname='u1', var=flowvarins(0:jm,0:km,2,n),dir='i',display=.false.)
          call h5read(varname='u2', var=flowvarins(0:jm,0:km,3,n),dir='i',display=.false.)
          call h5read(varname='u3', var=flowvarins(0:jm,0:km,4,n),dir='i',display=.false.)
          call h5read(varname='t',  var=flowvarins(0:jm,0:km,5,n),dir='i',display=.false.)
          !
          call h5io_end
          !
          ! in case of lacking of inflow slices
          ! timeins(n)=timeins(n)+turn*4.3863268002697250E-004
          if(lio) print*,' >> real load inflow time ',timeins(n)
          ! if(.not.nondimen) then
          !   timeins(n)=timeins(n)*1.546d-06
          !   ! print*,'dimensional time ',timeins(n)
          ! endif
          ! 
        enddo
        !
        time0=timeins(0)
        deltime=timeins(1)-timeins(0)
        !
        vp1=>flowvarins(0:jm,0:km,1:5,0)
        vp2=>flowvarins(0:jm,0:km,1:5,1)
        vp3=>flowvarins(0:jm,0:km,1:5,2)
        vp4=>flowvarins(0:jm,0:km,1:5,3)
        !
        do k=0,km
        do j=0,jm
          !
          if(nondimen) then
            rho_in(j,k)  =cubic(vp1(j+1,k+1,1),vp2(j+1,k+1,1),           &
                                vp3(j+1,k+1,1),vp4(j+1,k+1,1),           &
                                          time0,deltime,time) + rho_prof(j)
            vel_in(j,k,1)=cubic(vp1(j+1,k+1,2),vp2(j+1,k+1,2),           &
                                vp3(j+1,k+1,2),vp4(j+1,k+1,2),           &
                                          time0,deltime,time)
            !
            if(vel_in(j,k,1)+vel_prof(j,1)<0.e0_real_kind) then
              vel_in(j,k,1)=vel_prof(j,1)
            else
              vel_in(j,k,1)=vel_prof(j,1)+vel_in(j,k,1)
            endif
            !
            vel_in(j,k,2)=cubic(vp1(j+1,k+1,3),vp2(j+1,k+1,3),           &
                                vp3(j+1,k+1,3),vp4(j+1,k+1,3),           &
                                          time0,deltime,time) + vel_prof(j,2)
            vel_in(j,k,3)=cubic(vp1(j+1,k+1,4),vp2(j+1,k+1,4),           &
                                vp3(j+1,k+1,4),vp4(j+1,k+1,4),           &
                                          time0,deltime,time)
            tmp_in(j,k)  =cubic(vp1(j+1,k+1,5),vp2(j+1,k+1,5),           &
                                vp3(j+1,k+1,5),vp4(j+1,k+1,5),           &
                                          time0,deltime,time) + tmp_prof(j)
            prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
            !
          else
            rho_in(j,k)  =cubic(vp1(j+1,k+1,1),vp2(j+1,k+1,1),           &
                                vp3(j+1,k+1,1),vp4(j+1,k+1,1),           &
                                          time0,deltime,time)+ rho_prof(j)
            vel_in(j,k,1)=cubic(vp1(j+1,k+1,2),vp2(j+1,k+1,2),           &
                                vp3(j+1,k+1,2),vp4(j+1,k+1,2),           &
                                          time0,deltime,time)
            !
            if(vel_in(j,k,1)+vel_prof(j,1)<0.e0_real_kind) then
              vel_in(j,k,1)=vel_prof(j,1)
            else
              vel_in(j,k,1)=vel_prof(j,1)+vel_in(j,k,1)
            endif
            !
            vel_in(j,k,2)=cubic(vp1(j+1,k+1,3),vp2(j+1,k+1,3),           &
                                vp3(j+1,k+1,3),vp4(j+1,k+1,3),           &
                                          time0,deltime,time) + vel_prof(j,2)
            vel_in(j,k,3)=cubic(vp1(j+1,k+1,4),vp2(j+1,k+1,4),           &
                                vp3(j+1,k+1,4),vp4(j+1,k+1,4),           &
                                          time0,deltime,time)
            tmp_in(j,k)  =cubic(vp1(j+1,k+1,5),vp2(j+1,k+1,5),           &
                                vp3(j+1,k+1,5),vp4(j+1,k+1,5),           &
                                          time0,deltime,time) + tmp_prof(j)
            ! non-reacting
            do jsp=1,num_species
              spc_in(j,k,jsp)  = spcinf(jsp)
            enddo
            ! reacting
#ifdef COMB
            ! phi = 0.4 
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.2302d0
            ! spc_in(j,k,spcindex('H2'))=0.0116d0
            ! spc_in(j,k,spcindex('N2'))=0.7582d0
            ! phi=0.2
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.23154d0
            ! spc_in(j,k,spcindex('H2'))=0.00583d0
            ! spc_in(j,k,spcindex('N2'))=0.76263d0
            ! phi=0.3
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.23087d0
            ! spc_in(j,k,spcindex('H2'))=0.00873d0
            ! spc_in(j,k,spcindex('N2'))=0.76040d0
#endif
            !
            prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k),species=spc_in(j,k,:))
            !
          endif
          !
        end do
        end do
        !
        ! call tecbin('Testout/tecyz'//mpirankname//'.plt',                &
        !                                   x(0,0:jm,0:km,1),'x',          &
        !                                   x(0,0:jm,0:km,2),'y',          &
        !                                   x(0,0:jm,0:km,3),'z',          &
        !                                   rho_in(0:jm,0:km),'ro',        &
        !                                   vel_in(0:jm,0:km,1),'u',       &
        !                                   vel_in(0:jm,0:km,2),'v',       &
        !                                   vel_in(0:jm,0:km,3),'w',       &
        !                                   tmp_in(0:jm,0:km),'t')
        ! !
        ! if(mpirank==0) then
        !   !
        !   print*,'time0',time0
        !   print*,'deltime',deltime
        !   print*,'timeins',timeins
        !   !
        ! end if
        !
        inflow_load_initial=.false.
        !
      else
        !
        do n=0,3
          !
          nvp(n)=n
          vartime(n)=timeins(n)
          !
        end do
        !
        do n=0,3
          do n2=n,3
            !
            if(vartime(n)>vartime(n2)) then
              var0=vartime(n)
              vartime(n)=vartime(n2)
              vartime(n2)=var0
              !
              n0=nvp(n)
              nvp(n)=nvp(n2)
              nvp(n2)=n0
            end if
            !
          end do
        end do
        !
        vp1=>flowvarins(:,:,:,nvp(0))
        vp2=>flowvarins(:,:,:,nvp(1))
        vp3=>flowvarins(:,:,:,nvp(2))
        vp4=>flowvarins(:,:,:,nvp(3))
        !
        time0=timeins(nvp(0))
        deltime=timeins(nvp(1))-timeins(nvp(0))
        !
        ! to load next inflow slice
        do while(time>timeins(nvp(2)))
          !
          ninflowslice=ninflowslice+1
          !
          write(isname,'(i5.5)')ninflowslice ! origin
          ! in case of lacking of inflow slices
          ! write(isname,'(i5.5)')mod(ninflowslice,6000)
          ! turn=(ninflowslice+2)/6000
          !
          call h5io_init(filename=trim(inflow_source_path(ninflowslice)), &
                                              mode='read',comm=mpi_imin)
          !
          n=nvp(0)
          call h5read(varname='time',var=timeins(n))
          call h5read(varname='ro', var=flowvarins(0:jm,0:km,1,n),dir='i',display=.false.)
          call h5read(varname='u1', var=flowvarins(0:jm,0:km,2,n),dir='i',display=.false.)
          call h5read(varname='u2', var=flowvarins(0:jm,0:km,3,n),dir='i',display=.false.)
          call h5read(varname='u3', var=flowvarins(0:jm,0:km,4,n),dir='i',display=.false.)
          call h5read(varname='t',  var=flowvarins(0:jm,0:km,5,n),dir='i',display=.false.)
          !
          call h5io_end
          !
          ! in case of lacking of inflow slices
          ! timeins(n)=timeins(n)+turn*4.3863268002697250E-004
          if(lio) print*,' >> real load inflow time ',timeins(n)
          ! if(.not.nondimen) then
          !   timeins(n)=timeins(n)*1.546d-06
          !   ! print*,'dimensional time ',timeins(n)
          ! endif
          ! 
          new_deltime=timeins(nvp(0))-timeins(nvp(3))
          time_scale=max(1.e0_real_kind,maxval(abs(timeins)))
          if(new_deltime<=0.e0_real_kind .or. &
             abs(new_deltime-deltime)>1.e-12_real_kind*time_scale) &
            stop 'CPU dynamic inflow slice interval changed'
          n0=nvp(0)
          nvp(0)=nvp(1)
          nvp(1)=nvp(2)
          nvp(2)=nvp(3)
          nvp(3)=n0
          vp1=>flowvarins(:,:,:,nvp(0))
          vp2=>flowvarins(:,:,:,nvp(1))
          vp3=>flowvarins(:,:,:,nvp(2))
          vp4=>flowvarins(:,:,:,nvp(3))
          !
          time0=timeins(nvp(0))
          !
          ! if(lio) then
          !   write(*,'(5(F12.6,A))')timeins(nvp(1)),' <',               &
          !                          timeins(nvp(2)),' < |',time,'| <',  &
          !                          timeins(nvp(3)),' <',timeins(nvp(0)),''
          ! endif
          !
        enddo
        !
        do k=0,km
        do j=0,jm
          !
          if(nondimen) then
            rho_in(j,k)  =cubic(vp1(j+1,k+1,1),vp2(j+1,k+1,1),           &
                                vp3(j+1,k+1,1),vp4(j+1,k+1,1),           &
                                          time0,deltime,time) + rho_prof(j)
            vel_in(j,k,1)=cubic(vp1(j+1,k+1,2),vp2(j+1,k+1,2),           &
                                vp3(j+1,k+1,2),vp4(j+1,k+1,2),           &
                                          time0,deltime,time)
            !
            if(vel_in(j,k,1)+vel_prof(j,1)<0.e0_real_kind) then
              vel_in(j,k,1)=vel_prof(j,1)
            else
              vel_in(j,k,1)=vel_prof(j,1)+vel_in(j,k,1)
            endif
            !
            vel_in(j,k,2)=cubic(vp1(j+1,k+1,3),vp2(j+1,k+1,3),           &
                                vp3(j+1,k+1,3),vp4(j+1,k+1,3),           &
                                          time0,deltime,time) + vel_prof(j,2)
            vel_in(j,k,3)=cubic(vp1(j+1,k+1,4),vp2(j+1,k+1,4),           &
                                vp3(j+1,k+1,4),vp4(j+1,k+1,4),           &
                                          time0,deltime,time)
            tmp_in(j,k)  =cubic(vp1(j+1,k+1,5),vp2(j+1,k+1,5),           &
                                vp3(j+1,k+1,5),vp4(j+1,k+1,5),           &
                                          time0,deltime,time) + tmp_prof(j)
            prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
            !
          else
            rho_in(j,k)  =cubic(vp1(j+1,k+1,1),vp2(j+1,k+1,1),           &
                                vp3(j+1,k+1,1),vp4(j+1,k+1,1),           &
                                          time0,deltime,time) + rho_prof(j)
            vel_in(j,k,1)=cubic(vp1(j+1,k+1,2),vp2(j+1,k+1,2),           &
                                vp3(j+1,k+1,2),vp4(j+1,k+1,2),           &
                                          time0,deltime,time)
            !
            if(vel_in(j,k,1)+vel_prof(j,1)<0.e0_real_kind) then
              vel_in(j,k,1)=vel_prof(j,1)
            else
              vel_in(j,k,1)=vel_prof(j,1)+vel_in(j,k,1)
            endif
            !
            vel_in(j,k,2)=cubic(vp1(j+1,k+1,3),vp2(j+1,k+1,3),           &
                                vp3(j+1,k+1,3),vp4(j+1,k+1,3),           &
                                          time0,deltime,time) + vel_prof(j,2)
            vel_in(j,k,3)=cubic(vp1(j+1,k+1,4),vp2(j+1,k+1,4),           &
                                vp3(j+1,k+1,4),vp4(j+1,k+1,4),           &
                                          time0,deltime,time)
            tmp_in(j,k)  =cubic(vp1(j+1,k+1,5),vp2(j+1,k+1,5),           &
                                vp3(j+1,k+1,5),vp4(j+1,k+1,5),           &
                                          time0,deltime,time) + tmp_prof(j)
            ! non-reacting
            do jsp=1,num_species
              spc_in(j,k,jsp)  = spcinf(jsp)
            enddo
            ! reacting
#ifdef COMB
            ! phi = 0.4 
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.2302d0
            ! spc_in(j,k,spcindex('H2'))=0.0116d0
            ! spc_in(j,k,spcindex('N2'))=0.7582d0
            ! phi=0.2
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.23154d0
            ! spc_in(j,k,spcindex('H2'))=0.00583d0
            ! spc_in(j,k,spcindex('N2'))=0.76263d0
            ! phi=0.3
            ! spc_in(j,k,:)=0.d0
            ! spc_in(j,k,spcindex('O2'))=0.23087d0
            ! spc_in(j,k,spcindex('H2'))=0.00873d0
            ! spc_in(j,k,spcindex('N2'))=0.76040d0
#endif
            !
            prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k),species=spc_in(j,k,:))
            !
          endif
          !
        end do
        end do
        !
      endif
      !
    else
      !
      return
      !
    endif
    

        ! call tecbin('testout/tecyz'//mpirankname//'.plt',                &
        !                                   x(0,0:jm,0:km,1),'x',          &
        !                                   x(0,0:jm,0:km,2),'y',          &
        !                                   x(0,0:jm,0:km,3),'z',          &
        !                                   rho_in(0:jm,0:km),'ro',        &
        !                                   vel_in(0:jm,0:km,1),'u',       &
        !                                   vel_in(0:jm,0:km,2),'v',       &
        !                                   vel_in(0:jm,0:km,3),'w',       &
        !                                   tmp_in(0:jm,0:km),'t')
        ! stop
  end subroutine inflowintp
  !+-------------------------------------------------------------------+
  !| The end of the subroutine inflowintp.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply inflow bc using nscbc.                |
  !+-------------------------------------------------------------------+
  !| ref: Jae Wook Kim, AIAA JOURNAL Vol. 38, No. 11, November 2000    |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine inflow_nscbc(ndir)
    !
    use fludyna,   only : thermal,fvar2q,q2fvar,sos
    use commfunc,  only : deriv
    use derivative,only : ddfc
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspc,ii,n,m
    real(real_kind) :: pinv(5,5),pnor(5,5),Pmult(5,5),E(5),F(5),G(5),Rest(5),  &
               jcbi(3),LODi1(5),LODi(5)
    real(real_kind),allocatable :: Ecs(:,:),dEcs(:),fcs(:,:),dfcs(:,:)
    real(real_kind) :: uu,css,gmachmax2,kin,var1
    !
    logical,save :: lfirstcal=.true.
    !
    gmachmax2=0.e0_real_kind
    do k=0,km
    do j=0,jm
    do i=0,im
      var1=vel(i,j,k,1)**2+vel(i,j,k,2)**2+vel(i,j,k,3)**2
      css=sos(tmp(i,j,k))
      gmachmax2=max(gmachmax2,var1/css/css)
    enddo
    enddo
    enddo
    gmachmax2=pmax(gmachmax2)
    !
    if(ndir==1 .and. irk==0) then
      !
      if(lfirstcal) then
        !
        call alloinflow(ndir)
        !
        if(trim(flowtype)=='jet') then
          call jetinflow
        else
          call freestreaminflow
        endif
        !
        lfirstcal=.false.
        !
      endif
      !
      i=0
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      ! do k=ks,ke
      ! do j=js,je
      do k=0,km
      do j=0,jm
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(jrk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          uu=dxi(i+ii,j,k,1,1)*vel(i+ii,j,k,1) +                       &
             dxi(i+ii,j,k,1,2)*vel(i+ii,j,k,2) +                       &
             dxi(i+ii,j,k,1,3)*vel(i+ii,j,k,3)
          !
          Ecs(ii,1)=jacob(i+ii,j,k)*  q(i+ii,j,k,1)*uu
          Ecs(ii,2)=jacob(i+ii,j,k)*( q(i+ii,j,k,2)*uu+dxi(i+ii,j,k,1,1)*prs(i+ii,j,k) )
          Ecs(ii,3)=jacob(i+ii,j,k)*( q(i+ii,j,k,3)*uu+dxi(i+ii,j,k,1,2)*prs(i+ii,j,k) )
          Ecs(ii,4)=jacob(i+ii,j,k)*( q(i+ii,j,k,4)*uu+dxi(i+ii,j,k,1,3)*prs(i+ii,j,k) )
          Ecs(ii,5)=jacob(i+ii,j,k)*( q(i+ii,j,k,5)+prs(i+ii,j,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i+ii,j,k)*q(i+ii,j,k,5+jspc)*uu
          enddo
        enddo
        !
        do n=1,numq
          dEcs(n)= deriv( Ecs(0,n),Ecs(1,n) ) !,Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)= deriv( dxi(i,j,k,1,1)  *jacob(i,j,k),                 &
                        dxi(i+1,j,k,1,1)*jacob(i+1,j,k) )
        jcbi(2)= deriv( dxi(i,j,k,1,2)  *jacob(i,j,k),                 &
                        dxi(i+1,j,k,1,2)*jacob(i+1,j,k) )
        jcbi(3)= deriv( dxi(i,j,k,1,3)  *jacob(i,j,k),                 &
                        dxi(i+1,j,k,1,3)*jacob(i+1,j,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        css=sos(tmp(i,j,k))
        !
        kin=0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(xmax-xmin)
        !
        var1=1.e0_real_kind/sqrt( dxi(i,j,k,1,1)**2+dxi(i,j,k,1,2)**2+           &
                        dxi(i,j,k,1,3)**2 )
        !
        LODi(1)=0.e0_real_kind
        LODi(2)=kin*0.5e0_real_kind*                                             &
                   ( dxi(i,j,k,1,1)*var1*(vel(i,j,k,3)-vel_in(j,k,3))- &
                     dxi(i,j,k,1,3)*var1*(vel(i,j,k,1)-vel_in(j,k,1)) )
        LODi(3)=kin*0.5e0_real_kind*                                             &
                   (-dxi(i,j,k,1,1)*var1*(vel(i,j,k,2)-vel_in(j,k,2))+ &
                     dxi(i,j,k,1,2)*var1*(vel(i,j,k,1)-vel_in(j,k,1)) )
        LODi(4)=kin*(dxi(i,j,k,1,1)*var1*(vel(i,j,k,1)-vel_in(j,k,1))+ &
                     dxi(i,j,k,1,2)*var1*(vel(i,j,k,2)-vel_in(j,k,2))+ &
                     dxi(i,j,k,1,3)*var1*(vel(i,j,k,3)-vel_in(j,k,3))+ &
                     (prs(i,j,k)-prs_in(j,k))/rho(i,j,k)/css )
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        uu=dxi(i,j,k,1,1)*vel(i,j,k,1) +                               &
           dxi(i,j,k,1,2)*vel(i,j,k,2) +                               &
           dxi(i,j,k,1,3)*vel(i,j,k,3)
        do jspc=1,num_species
          var1=kin*0.5e0_real_kind*(spc(i,j,k,jspc)-spc_in(j,k,jspc))
          !
          dEcs(5+jspc)=jacob(i,j,k)*uu*var1
        enddo
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
      do k=ks,ke
        !
        do j=-hm,jm+hm
          !
          uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
             dxi(i,j,k,2,3)*vel(i,j,k,3)
          fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
          fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
          fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
          fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
        enddo
        !
        qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      ! !
      if(ndims==3) then
        allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
        do j=js,je
          !
          do k=-hm,km+hm
            !
            uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
               dxi(i,j,k,3,3)*vel(i,j,k,3)
            fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
            fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
            fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
            fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
          enddo
          !
          qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
      endif
      !
    endif
    !
  end subroutine inflow_nscbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine inflow_nscbc.                           |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply the extrapolation bc.                 |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 21-09-2022: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine zeroextrap(ndir)
    !
    use commvar,   only : nondimen
    use fludyna,   only : thermal,fvar2q,q2fvar,sos,postshock
    use commfunc,  only : extrapolate
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspec
    real(real_kind) :: css,csse,ub,pe,roe,ue,ve,we,spce(1:num_species),        &
               vnb,vtb,vne,vte,te
    real(real_kind) :: var1
    !
    logical,save :: lfirstcal=.true.
    !
    if(ndir==1 .and. irk==0) then
      !
      i=0
      !
      do k=0,km
      do j=0,jm
        !
        ue  =extrapolate(vel(i+1,j,k,1),vel(i+2,j,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i+1,j,k,2),vel(i+2,j,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i+1,j,k,3),vel(i+2,j,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i+1,j,k),  prs(i+2,j,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i+1,j,k),  rho(i+2,j,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i+1,j,k),  tmp(i+2,j,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i+1,j,k)),sos(tmp(i+2,j,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i+1,j,k,jspec),                  &
                                  spc(i+2,j,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        spc(i,j,k,:)=spce(:)
        !
        if(nondimen) then 
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        if(nondimen) then 
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),       &
                      species=spc(i,j,k,:)                               )
        else
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                      species=spc(i,j,k,:)                               )
        endif
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==2 .and. irk==irkm) then
      !
      i=im
      !
      do k=0,km
      do j=0,jm
        !
        ue  =extrapolate(vel(i-1,j,k,1),vel(i-2,j,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i-1,j,k,2),vel(i-2,j,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i-1,j,k,3),vel(i-2,j,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i-1,j,k),  prs(i-2,j,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i-1,j,k),  tmp(i-2,j,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i-1,j,k)),sos(tmp(i-2,j,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i-1,j,k,jspec),                  &
                                  spc(i-2,j,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        spc(i,j,k,:)=spce(:)
        !
        if(nondimen) then 
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        if(nondimen) then 
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),       &
                      species=spc(i,j,k,:)                               )
        else
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                      species=spc(i,j,k,:)                               )
        endif
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
        !
        ! css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j+1,k,1),vel(i,j+2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j+1,k,2),vel(i,j+2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j+1,k,3),vel(i,j+2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j+1,k),  prs(i,j+2,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j+1,k),  rho(i,j+2,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j+1,k)),sos(tmp(i,j+2,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j+1,k,jspec),                  &
                                  spc(i,j+2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        spc(i,j,k,:)=spce(:)
        !
        if(nondimen) then 
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),       &
                      species=spc(i,j,k,:)                               )
        else
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                      species=spc(i,j,k,:)                               )
        endif
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j-1,k,1),vel(i,j-2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j-1,k,2),vel(i,j-2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j-1,k,3),vel(i,j-2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j-1,k),  prs(i,j-2,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j-1,k),  rho(i,j-2,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j-1,k)),sos(tmp(i,j-2,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j-1,k,jspec),                  &
                                  spc(i,j-2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k),species=spc(i,j,k,:))
        spc(i,j,k,:)=spce(:)
        !
        call fvar2q(      q=  q(i,j,k,:),      density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==5 .and. krk==0) then
      !
      k=0
      !
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j,k+1,1),vel(i,j,k+2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k+1,2),vel(i,j,k+2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k+1,3),vel(i,j,k+2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k+1),  prs(i,j,k+2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k+1),  rho(i,j,k+2),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j,k+1)),sos(tmp(i,j,k+2)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k+1,jspec),                  &
                                  spc(i,j,k+2,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        spc(i,j,k,:)=spce(:)
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j,k-1,1),vel(i,j,k-2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k-1,2),vel(i,j,k-2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k-1,3),vel(i,j,k-2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k-1),  prs(i,j,k-2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k-1),  rho(i,j,k-2),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j,k-1)),sos(tmp(i,j,k-2)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k-1,jspec),                  &
                                  spc(i,j,k-2,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        spc(i,j,k,:)=spce(:)
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
  end subroutine zeroextrap
  !+-------------------------------------------------------------------+
  !| The end of the subroutine zeroextrap.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply the symmetrical bc.                   |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 04-08-2023: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine symmetry(ndir)
    !
    use commvar,   only : nondimen
    use fludyna,   only : thermal,fvar2q,q2fvar,sos,postshock
    use commfunc,  only : extrapolate
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspec
    real(real_kind) :: css,csse,ub,pe,roe,ue,ve,we,spce(1:num_species),        &
               vnb,vtb,vne,vte,te
    real(real_kind) :: var1,vec1(3)
    !
    logical,save :: lfirstcal=.true.
    !
    if(ndir==1 .and. irk==0) then
      !
      i=0
      !
      do k=0,km
      do j=0,jm
        !
        ue  =extrapolate(vel(i+1,j,k,1),vel(i+2,j,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i+1,j,k,2),vel(i+2,j,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i+1,j,k,3),vel(i+2,j,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i+1,j,k),  prs(i+2,j,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i+1,j,k),  rho(i+2,j,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i+1,j,k),  tmp(i+2,j,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i+1,j,k)),sos(tmp(i+2,j,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i+1,j,k,jspec),                  &
                                  spc(i+2,j,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        vne=dot_product(vec1,bnorm_i0(j,k,:))
        vec1=vec1-vne*bnorm_i0(j,k,:)
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        spc(i,j,k,:)=spce(:)
        !
        if(nondimen) then 
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==2 .and. irk==irkm) then
      !
      i=im
      !
      do k=0,km
      do j=0,jm
        !
        ue  =extrapolate(vel(i-1,j,k,1),vel(i-2,j,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i-1,j,k,2),vel(i-2,j,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i-1,j,k,3),vel(i-2,j,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i-1,j,k),  prs(i-2,j,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i-1,j,k),  tmp(i-2,j,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i-1,j,k)),sos(tmp(i-2,j,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i-1,j,k,jspec),                  &
                                  spc(i-2,j,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        !
        vne=dot_product(vec1,bnorm_im(j,k,:))
        vec1=vec1-vne*bnorm_im(j,k,:)
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        !
        spc(i,j,k,:)=spce(:)
        !
        if(nondimen) then 
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
        !
        ue  =extrapolate(vel(i,j+1,k,1),vel(i,j+2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j+1,k,2),vel(i,j+2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j+1,k,3),vel(i,j+2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j+1,k),  prs(i,j+2,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i,j+1,k),  tmp(i,j+2,k),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j+1,k,jspec),                  &
                                  spc(i,j+2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        vne=dot_product(vec1,bnorm_j0(i,k,:))
        vec1=vec1-vne*bnorm_j0(i,k,:)
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        spc(i,j,k,:)=spce(:)
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        if(nondimen) then 
          !
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                      species=spc(i,j,k,:)                                )
        else
          !
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),     &
                      species=spc(i,j,k,:)                                )
        endif
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      do k=0,km
      do i=0,im
        !
        ! css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j-1,k,1),vel(i,j-2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j-1,k,2),vel(i,j-2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j-1,k,3),vel(i,j-2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j-1,k),  prs(i,j-2,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i,j-1,k),  tmp(i,j-2,k),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j-1,k)),sos(tmp(i,j-2,k)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j-1,k,jspec),                  &
                                  spc(i,j-2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        vne=dot_product(vec1,bnorm_jm(i,k,:))
        vec1=vec1-vne*bnorm_jm(i,k,:)
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        !
        spc(i,j,k,:)=spce(:)
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        if(nondimen) then 
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        else
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==5 .and. krk==0) then
      !
      k=0
      !
      do j=0,jm
      do i=0,im
        !
        ue  =extrapolate(vel(i,j,k+1,1),vel(i,j,k+2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k+1,2),vel(i,j,k+2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k+1,3),vel(i,j,k+2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k+1),  prs(i,j,k+2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k+1),  rho(i,j,k+2),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i,j,k+1),  tmp(i,j,k+2),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k+1,jspec),                  &
                                  spc(i,j,k+2,jspec),dv=0.e0_real_kind)
        enddo
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        vne=dot_product(vec1,bnorm_k0(i,j,:))
        vec1=vec1-vne*bnorm_k0(i,j,:)
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        !
        spc(i,j,k,:)=spce(:)
        !
        prs(i,j,k)=pe
        tmp(i,j,k)=te
        !
        if(nondimen) then 
          !
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                      species=spc(i,j,k,:)                                )
        else
          !
          rho(i,j,k) =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),     &
                      species=spc(i,j,k,:)                                )
        endif
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j,k-1,1),vel(i,j,k-2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k-1,2),vel(i,j,k-2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k-1,3),vel(i,j,k-2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k-1),  prs(i,j,k-2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k-1),  rho(i,j,k-2),dv=0.e0_real_kind)
        ! csse=extrapolate(sos(tmp(i,j,k-1)),sos(tmp(i,j,k-2)),dv=0.d0)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k-1,jspec),                  &
                                  spc(i,j,k-2,jspec),dv=0.e0_real_kind)
        enddo
        !
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vec1(1)=ue
        vec1(2)=ve
        vec1(3)=we
        !
        vne=dot_product(vec1,bnorm_km(i,j,:))
        vec1=vec1-vne*bnorm_km(i,j,:)
        !
        vel(i,j,k,1)=vec1(1)
        vel(i,j,k,2)=vec1(2)
        vel(i,j,k,3)=vec1(3)
        !
        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        spc(i,j,k,:)=spce(:)
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
  end subroutine symmetry
  !+-------------------------------------------------------------------+
  !| The end of the subroutine symmetry.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply far-field bc.                         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 04-04-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine farfield(ndir)
    !
    use fludyna,   only : thermal,fvar2q,q2fvar,sos,postshock
    use commfunc,  only : extrapolate
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspec
    real(real_kind) :: css,csse,ub,pe,roe,ue,ve,we,spce(1:num_species),        &
               vnb,vtb,vne,vte
    real(real_kind) :: var1
    !
    logical,save :: lfirstcal=.true.
    !
    if(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      ! if(lfirstcal) then
      !   !
      !   allocate(bvec_jm(0:im,0:km,1:3))
      !   !
      !   do k=0,km
      !   do i=0,im
      !     var1=sqrt( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+              &
      !                dxi(i,j,k,2,3)**2 )
      !     !
      !     bvec_jm(i,k,1)=dxi(i,j,k,2,1)/var1
      !     bvec_jm(i,k,2)=dxi(i,j,k,2,2)/var1
      !     bvec_jm(i,k,3)=dxi(i,j,k,2,3)/var1
      !     !
      !     ! print*,bvec_im(:,j,k)
      !   enddo
      !   enddo
      !   !
      !   lfirstcal=.false.
      !   !
      ! endif
      !
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j+1,k,1),vel(i,j+2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j+1,k,2),vel(i,j+2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j+1,k,3),vel(i,j+2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j+1,k),  prs(i,j+2,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j+1,k),  rho(i,j+2,k),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i,j+1,k),spc(i,j+1,k,:)), &
                         sos(tmp(i,j+2,k),spc(i,j+2,k,:)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j+1,k,jspec),                  &
                                  spc(i,j+2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        if(vel(i,j,k,2)>=0.e0_real_kind) then
          ! subsonic inflow
          vel(i,j,k,1)=uinf
          vel(i,j,k,2)=0.5e0_real_kind*(pinf-pe)/(rho(i,j,k)*css)+0.5e0_real_kind*(vinf+ve)
          vel(i,j,k,3)=winf
          prs(i,j,k)  =0.5e0_real_kind*(pinf+pe)+0.5e0_real_kind*rho(i,j,k)*css*(vinf-ve)
          rho(i,j,k)  =roinf*(prs(i,j,k)/pinf)**(1.e0_real_kind/gamma)
          !
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          !
          spc(i,j,k,:)=0.e0_real_kind
          !
        else
          ! subsonic outflow
          !
          prs(i,j,k)=pinf
          rho(i,j,k)=roe+(prs(i,j,k)-pe)/csse/csse
          !
          vel(i,j,k,1)=ue
          vel(i,j,k,2)=ve-(pe-prs(i,j,k))/roe/Csse
          vel(i,j,k,3)=we
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          spc(i,j,k,:)=spce(:)
          !
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      if(lfirstcal) then
        !
        allocate(rho_far(0:im),vel_far(0:im,1:3),tmp_far(0:im),        & 
                 prs_far(0:im))
        !
        do i=0,im
          !
          if(trim(flowtype)=='swbli') then
            !
            if(x(i,j,0,1)<=xrhjump) then
              rho_far(i)=rho_prof(jm)
              vel_far(i,:)=vel_prof(jm,:)
              tmp_far(i)=tmp_prof(jm)
              prs_far(i)=prs_prof(jm)
            else
              ! angshk is a positive magnitude; upper-y incidence is negative.
              call postshock(rho_prof(jm),vel_prof(jm,1),vel_prof(jm,2), &
                             prs_prof(jm),tmp_prof(jm),                  &
                             rho_far(i),vel_far(i,1),vel_far(i,2),       &
                             prs_far(i),tmp_far(i),-abs(angshk))
            endif
            !
          elseif(trim(flowtype)=='bl') then
            !
            rho_far(i)=rho_prof(jm)
            vel_far(i,:)=vel_prof(jm,:)
            tmp_far(i)=tmp_prof(jm)
            prs_far(i)=prs_prof(jm)
            !
          else
            !
            rho_far(i)  =roinf
            vel_far(i,1)=uinf
            vel_far(i,2)=vinf
            vel_far(i,3)=winf
            tmp_far(i)  =tinf
            prs_far(i)  =pinf
            !
          endif
          !
        enddo
        !
        lfirstcal=.false.
        !
      endif
      !
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j-1,k,1),vel(i,j-2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j-1,k,2),vel(i,j-2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j-1,k,3),vel(i,j-2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j-1,k),  prs(i,j-2,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j-1,k),  rho(i,j-2,k),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i,j-1,k),spc(i,j-1,k,:)),  &
                         sos(tmp(i,j-2,k),spc(i,j-2,k,:)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j-1,k,jspec),                  &
                                  spc(i,j-2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        ! if(vel(i,j,k,2)<=0.d0) then
        !   ! subsonic inflow
        !   ! vel(i,j,k,1)=uinf
        !   ! vel(i,j,k,2)=-0.5d0*(pinf-pe)/(rho(i,j,k)*css)+0.5d0*(vinf+ve)
        !   ! vel(i,j,k,3)=winf
        !   ! prs(i,j,k)  =0.5d0*(pinf+pe)-0.5d0*rho(i,j,k)*css*(vinf-ve)
        !   ! rho(i,j,k)  =roinf*(prs(i,j,k)/pinf)**(1.d0/gamma)
        !   ! !
        !   ! tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        !   ! !
        !   ! spc(i,j,k,:)=0.d0
        !   !
        !   vel(i,j,k,1)=vel_far(i,1)
        !   vel(i,j,k,2)=-0.5d0*(prs_far(i)-pe)/(rho(i,j,k)*css) +       &
        !                                          0.5d0*(vel_far(i,2)+ve)
        !   vel(i,j,k,3)=0.d0
        !   prs(i,j,k)  =0.5d0*(prs_far(i)+pe) -                         &
        !                           0.5d0*rho(i,j,k)*css*(vel_far(i,2)-ve)
        !   rho(i,j,k)  =rho_far(i)*(prs(i,j,k)/prs_far(i))**(1.d0/gamma)
        !   !
        !   tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        !   !
        !   spc(i,j,k,:)=0.d0
        !   !
        ! else
        !   ! subsonic outflow
        !   !
        !   ! prs(i,j,k)=pinf
        !   prs(i,j,k)=prs_far(i)
        !   rho(i,j,k)=roe+(prs(i,j,k)-pe)/csse/csse
        !   !
        !   vel(i,j,k,1)=ue
        !   vel(i,j,k,2)=ve+(pe-prs(i,j,k))/roe/Csse
        !   vel(i,j,k,3)=we
        !   tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
        !   spc(i,j,k,:)=spce(:)
        !   !
        ! endif
        prs(i,j,k)=pe
        rho(i,j,k)=roe
        !
        vel(i,j,k,1)=ue
        vel(i,j,k,2)=ve
        vel(i,j,k,3)=we
        spc(i,j,k,:)=spce(:)


        tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k),species=spc(i,j,k,:))

        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                    velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),    &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif

    if(ndir==5 .and. krk==0) then
      !
      k=0
      !
      ! if(lfirstcal) then
      !   !
      !   allocate(bvec_jm(0:im,0:km,1:3))
      !   !
      !   do k=0,km
      !   do i=0,im
      !     var1=sqrt( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+              &
      !                dxi(i,j,k,2,3)**2 )
      !     !
      !     bvec_jm(i,k,1)=dxi(i,j,k,2,1)/var1
      !     bvec_jm(i,k,2)=dxi(i,j,k,2,2)/var1
      !     bvec_jm(i,k,3)=dxi(i,j,k,2,3)/var1
      !     !
      !     ! print*,bvec_im(:,j,k)
      !   enddo
      !   enddo
      !   !
      !   lfirstcal=.false.
      !   !
      ! endif
      !
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j,k+1,1),vel(i,j,k+2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k+1,2),vel(i,j,k+2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k+1,3),vel(i,j,k+2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k+1),  prs(i,j,k+2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k+1),  rho(i,j,k+2),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i,j,k+1)),sos(tmp(i,j,k+2)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k+1,jspec),                  &
                                  spc(i,j,k+2,jspec),dv=0.e0_real_kind)
        enddo
        !
        if(vel(i,j,k,3)>=0.e0_real_kind) then
          ! subsonic inflow
          vel(i,j,k,1)=uinf
          vel(i,j,k,2)=vinf
          vel(i,j,k,3)=0.5e0_real_kind*(pinf-pe)/(rho(i,j,k)*css)+0.5e0_real_kind*(winf+we)
          prs(i,j,k)  =0.5e0_real_kind*(pinf+pe)+0.5e0_real_kind*rho(i,j,k)*css*(winf-we)
          rho(i,j,k)  =roinf*(prs(i,j,k)/pinf)**(1.e0_real_kind/gamma)
          !
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          !
          spc(i,j,k,:)=0.e0_real_kind
          !
        else
          ! subsonic outflow
          !
          prs(i,j,k)=pinf
          rho(i,j,k)=roe+(prs(i,j,k)-pe)/csse/csse
          !
          vel(i,j,k,1)=ue
          vel(i,j,k,2)=ve
          vel(i,j,k,3)=we-(pe-prs(i,j,k))/roe/Csse
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          spc(i,j,k,:)=spce(:)
          !
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      ! if(lfirstcal) then
      !   !
      !   allocate(bvec_jm(0:im,0:km,1:3))
      !   !
      !   do k=0,km
      !   do i=0,im
      !     var1=sqrt( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+              &
      !                dxi(i,j,k,2,3)**2 )
      !     !
      !     bvec_jm(i,k,1)=dxi(i,j,k,2,1)/var1
      !     bvec_jm(i,k,2)=dxi(i,j,k,2,2)/var1
      !     bvec_jm(i,k,3)=dxi(i,j,k,2,3)/var1
      !     !
      !     ! print*,bvec_im(:,j,k)
      !   enddo
      !   enddo
      !   !
      !   lfirstcal=.false.
      !   !
      ! endif
      !
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k))
        ! ub =vel(i,j,k,1)*bvec_jm(i,k,1)+vel(i,j,k,2)*bvec_jm(i,k,2)+   &
        !     vel(i,j,k,3)*bvec_jm(i,k,3)
        !
        ue  =extrapolate(vel(i,j,k-1,1),vel(i,j,k-2,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j,k-1,2),vel(i,j,k-2,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j,k-1,3),vel(i,j,k-2,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j,k-1),  prs(i,j,k-2),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j,k-1),  rho(i,j,k-2),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i,j,k-1)),sos(tmp(i,j,k-2)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j,k-1,jspec),                  &
                                  spc(i,j,k-2,jspec),dv=0.e0_real_kind)
        enddo
        !
        if(vel(i,j,k,3)<=0.e0_real_kind) then
          ! subsonic inflow
          vel(i,j,k,1)=uinf
          vel(i,j,k,2)=vinf
          vel(i,j,k,3)=-0.5e0_real_kind*(pinf-pe)/(rho(i,j,k)*css)+0.5e0_real_kind*(winf+we)
          prs(i,j,k)  = 0.5e0_real_kind*(pinf+pe)-0.5e0_real_kind*rho(i,j,k)*css*(winf-we)
          rho(i,j,k)  =roinf*(prs(i,j,k)/pinf)**(1.e0_real_kind/gamma)
          !
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          !
          spc(i,j,k,:)=0.e0_real_kind
          !
        else
          ! subsonic outflow
          prs(i,j,k)=pinf
          rho(i,j,k)=roe+(prs(i,j,k)-pe)/csse/csse
          !
          vel(i,j,k,1)=ue
          vel(i,j,k,2)=ve
          vel(i,j,k,3)=we+(pe-prs(i,j,k))/roe/Csse
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          spc(i,j,k,:)=spce(:)
          !
        endif
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
      enddo
      enddo
      !
    endif
    !
  end subroutine farfield
  !+-------------------------------------------------------------------+
  !| The end of the subroutine farfield.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply outflow bc.                           |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine outflow(ndir)
    !
    use commvar,   only : turbmode,deltat,nondimen,spcinf
    use fludyna,   only : thermal,fvar2q,q2fvar,sos
    use commfunc,  only : extrapolate
    use commarray, only : tke,omg
#ifdef COMB
    use thermchem, only : aceval
#endif
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspec
    real(real_kind) :: css,csse,ub,pe,roe,ue,ve,we,spce(1:num_species),        &
               vnb,vtb,vne,vte,te,alpha,pwave_in,pwave_out
    real(real_kind) :: var1,css1,css2
    !
    logical,save :: lfirstcal=.true.
    !
    alpha=0.25e0_real_kind
    !
    if(ndir==2 .and. irk==irkm) then
      !
      i=im
      !
      if(lfirstcal) then
        !
        allocate(bvec_im(0:jm,0:km,1:3))
        !
        do k=0,km
        do j=0,jm
          var1=sqrt( dxi(i,j,k,1,1)**2+dxi(i,j,k,1,2)**2+              &
                     dxi(i,j,k,1,3)**2 )
          !
          bvec_im(j,k,1)=dxi(i,j,k,1,1)/var1
          bvec_im(j,k,2)=dxi(i,j,k,1,2)/var1
          bvec_im(j,k,3)=dxi(i,j,k,1,3)/var1
          !
          ! print*,bvec_im(:,j,k)
        enddo
        enddo
        !
        lfirstcal=.false.
        !
      endif
      !
      do k=0,km
      do j=0,jm
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
         ! 
        ub =vel(i,j,k,1)*bvec_im(j,k,1)+vel(i,j,k,2)*bvec_im(j,k,2)+   &
            vel(i,j,k,3)*bvec_im(j,k,3)
        !
        ue  =extrapolate(vel(i-1,j,k,1),vel(i-2,j,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i-1,j,k,2),vel(i-2,j,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i-1,j,k,3),vel(i-2,j,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i-1,j,k),  prs(i-2,j,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i-1,j,k),  tmp(i-2,j,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i-1,j,k),  rho(i-2,j,k),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i-1,j,k),spc(i-1,j,k,:)),&
                         sos(tmp(i-2,j,k),spc(i-2,j,k,:)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i-1,j,k,jspec),                  &
                                  spc(i-2,j,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        vne=ue*bvec_im(j,k,1)+ve*bvec_im(j,k,2)
        vte=ue*bvec_im(j,k,2)-ve*bvec_im(j,k,1)
        ! if(.true.) then
        if(ub>=css) then
          ! supersonic outlet
          !
          vel(i,j,k,1)=ue 
          vel(i,j,k,2)=ve 
          vel(i,j,k,3)=we
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          spc(i,j,k,:)=spce(:)
          !
        else !if(ub<css .and. ub>=0.d0) then
          ! subsonic outlet
          !
          prs(i,j,k)  = pinf*pout
          rho(i,j,k)  = roe+ (prs(i,j,k)-pe)/csse/csse
          vel(i,j,k,1)= ue + (pe-prs(i,j,k))/roe/csse
          vel(i,j,k,2)= ve
          vel(i,j,k,3)= we
          !
          ! pwave_in = (prs(i,j,k)+alpha*deltat*pinf+rho(i,j,k)*css*(ue-vel(i,j,k,1)))/(1.d0+alpha*deltat)
          ! ! RUDY & STRIKWERDA, 1981
          ! ! pwave_in = pinf
          ! ! pwave_out=pe
          ! ! !
          ! ! var1=ub/css
          ! prs(i,j,k)=pwave_in !var1*pwave_out+(1.d0-var1)*pwave_in
          ! ! rho(i,j,k)= roe+(pwave_in-pe)/csse/csse
          ! tmp(i,j,k)=te
          ! rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
          ! !
          ! spc(i,j,k,:)=spce(:)
          ! !
          ! vel(i,j,k,1)= ue 
          ! vel(i,j,k,2)= ve
          ! vel(i,j,k,3)= we
          ! !
        ! else
        !   stop ' !! velocity at outflow error !! @ outflow'
        endif
        !
        rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
        call fvar2q(      q=  q(i,j,k,:),     density=rho(i,j,k),       &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),   &
                      species=spc(i,j,k,:)                              )
        
        qrhs(i,j,k,:)=0.e0_real_kind
        !
        if(trim(turbmode)=='k-omega') then
          tke(i,j,k)=tke(i-1,j,k)
          omg(i,j,k)=omg(i-1,j,k)
        endif
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      if(lfirstcal) then
        !
      endif
      !
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
         ! 
        ub  =vel(i,j,k,2)
        !
        ue  =extrapolate(vel(i,j-1,k,1),vel(i,j-2,k,1),dv=0.e0_real_kind)
        ve  =extrapolate(vel(i,j-1,k,2),vel(i,j-2,k,2),dv=0.e0_real_kind)
        we  =extrapolate(vel(i,j-1,k,3),vel(i,j-2,k,3),dv=0.e0_real_kind)
        pe  =extrapolate(prs(i,j-1,k),  prs(i,j-2,k),dv=0.e0_real_kind)
        te  =extrapolate(tmp(i,j-1,k),  tmp(i,j-2,k),dv=0.e0_real_kind)
        roe =extrapolate(rho(i,j-1,k),  rho(i,j-2,k),dv=0.e0_real_kind)
        csse=extrapolate(sos(tmp(i,j-1,k),spc(i,j-1,k,:)),&
                         sos(tmp(i,j-2,k),spc(i,j-2,k,:)),dv=0.e0_real_kind)
        !
        do jspec=1,num_species
          spce(jspec)=extrapolate(spc(i,j-1,k,jspec),                  &
                                  spc(i,j-2,k,jspec),dv=0.e0_real_kind)
        enddo
        !
        ! if(.false.) then
        if(ub>=css) then
          ! supersonic outlet
          !
          vel(i,j,k,1)=ue 
          vel(i,j,k,2)=ve 
          vel(i,j,k,3)=we
          prs(i,j,k)  =pe
          rho(i,j,k)  =roe
          spc(i,j,k,:)=spce(:)
          !
        else !if(ub<css .and. ub>=0.d0) then
          ! subsonic outlet
          !
          pwave_in=(prs(i,j,k)+alpha*deltat*pinf+rho(i,j,k)*css*(ve-vel(i,j,k,2)))/(1.e0_real_kind+alpha*deltat)
          !
          prs(i,j,k)=  pwave_in
          tmp(i,j,k)=te
          rho(i,j,k)=thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
          !
          spc(i,j,k,:)=spce(:)
          !
          vel(i,j,k,1)= ue
          vel(i,j,k,2)= ve 
          vel(i,j,k,3)= we
          !
        ! else
        !   stop ' !! velocity at outflow error !! @ outflow'
        endif
        !
        if(nondimen) then 
          !
          tmp(i,j,k)  =thermal(pressure=prs(i,j,k),density=rho(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                      species=spc(i,j,k,:)                                )
        else
          !
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
          !
          call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),         &
                      velocity=vel(i,j,k,:),  temperature=tmp(i,j,k),     &
                      species=spc(i,j,k,:)                                )
        endif
        !
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
  end subroutine outflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine outflow.                                |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply farfield bc using nscbc.              |
  !+-------------------------------------------------------------------+
  !| ref: Jae Wook Kim, AIAA JOURNAL Vol. 38, No. 11, November 2000    |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 05-03-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine farfield_nscbc(ndir)
    !
    use commvar,   only : xmin,xmax,ymin,ymax,mach,lfilter,lcomb
    use fludyna,   only : thermal,fvar2q,q2fvar,sos
    use commfunc,  only : deriv
    use derivative,only : ddfc
    use filter,    only : spafilter6exp
    use parallel,  only : qswap
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,l,jspc,jmod,ii,n,m,jq
    real(real_kind) :: pinv(5,5),pnor(5,5),Pmult(5,5),E(5),F(5),G(5),Rest(5),  &
               jcbi(3),LODi1(5),LODi(5)
    real(real_kind),allocatable :: Ecs(:,:),dEcs(:),fcs(:,:),dfcs(:,:),qfilt(:,:)
    real(real_kind) :: uu,css,gmachmax2,kinout,kin,var1,var2,lambda(5),source(5)
    logical :: incoming(5),keep_corner
    !
    logical,save :: lfirstcal=.true.
    !
    if(high_order_boundary_enabled.and.ndir==4) return
    call configure_nscbc_farfield
    keep_corner=profile_nonreflecting_corner_enabled()
    if(nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_COMPATIBILITY .and. &
       ndir/=4) then
      stop 'target and nonreflecting NSCBC farfield modes support upper-y bctype=52 only'
    endif
    !
    if(lfirstcal) then
      !
      uinf_j0=uinf
      uinf_jm=uinf
      !
      lfirstcal=.false.
      !
    endif
    !
    gmachmax2=0.e0_real_kind
    if(nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_NONREFLECTING) then
    if(ndir==3 .and. jrk==0) then
      j=0
      do k=0,km
      do i=0,im
        var1=1.e0_real_kind/( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+               &
                    dxi(i,j,k,2,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,2,1)+vel(i,j,k,2)*dxi(i,j,k,2,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,2,3)
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
      enddo
      enddo
    endif
    if(ndir==4 .and. jrk==jrkm) then
      j=jm
      do k=0,km
      do i=0,im
        var1=1.e0_real_kind/( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+               &
                    dxi(i,j,k,2,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,2,1)+vel(i,j,k,2)*dxi(i,j,k,2,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,2,3)
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
      enddo
      enddo
    endif
    if(ndir==5 .and. krk==0) then
      k=0
      do j=0,jm
      do i=0,im
        var1=1.e0_real_kind/( dxi(i,j,k,3,1)**2+dxi(i,j,k,3,2)**2+               &
                    dxi(i,j,k,3,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,3,1)+vel(i,j,k,2)*dxi(i,j,k,3,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,3,3)
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
      enddo
      enddo
    endif
    if(ndir==6 .and. krk==krkm) then
      k=km
      do j=0,jm
      do i=0,im
        var1=1.e0_real_kind/( dxi(i,j,k,3,1)**2+dxi(i,j,k,3,2)**2+               &
                    dxi(i,j,k,3,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,3,1)+vel(i,j,k,2)*dxi(i,j,k,3,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,3,3)
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
      enddo
      enddo
    endif
    gmachmax2=pmax(gmachmax2)
    endif
    !
    if(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      ! allocate(qfilt(0:im,1:numq))
      ! do k=0,km
      !   !
      !   do jq=1,numq
      !     qfilt(:,jq)=spafilter6exp(q(:,j,k,jq),npdci,im)
      !     q(0:im,j,k,jq)=qfilt(:,jq)
      !   enddo
      !   call q2fvar(      q=  q(0:im,j,k,:),                   &
      !               density=rho(0:im,j,k),                     &
      !              velocity=vel(0:im,j,k,:),                   &
      !              pressure=prs(0:im,j,k),                     &
      !           temperature=tmp(0:im,j,k),                     &
      !               species=spc(0:im,j,k,:)                    )
      !   !
      ! enddo
      ! deallocate(qfilt)
      !
      ! if(ndims==3) then 
        !
        ! allocate(qfilt(0:km,1:numq))
        ! do i=0,im
        !   !
        !   do jq=1,numq
        !     qfilt(:,jq)=spafilter6exp(q(i,j,:,jq),npdck,km)
        !     q(i,j,0:km,jq)=qfilt(:,jq)
        !   enddo
        !   call q2fvar(      q=  q(i,j,0:km,:),                 &
        !               density=rho(i,j,0:km),                   &
        !              velocity=vel(i,j,0:km,:),                 &
        !              pressure=prs(i,j,0:km),                   &
        !           temperature=tmp(i,j,0:km),                   &
        !               species=spc(i,j,0:km,:)                  )
        !   !
        ! enddo
        ! deallocate(qfilt)
        !
      ! endif
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      ! do k=ks,ke
      ! do i=is,ie
      do k=0,km
      do i=0,im
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          uu=dxi(i,j+ii,k,2,1)*vel(i,j+ii,k,1) +                       &
             dxi(i,j+ii,k,2,2)*vel(i,j+ii,k,2) +                       &
             dxi(i,j+ii,k,2,3)*vel(i,j+ii,k,3)
          !
          Ecs(ii,1)=jacob(i,j+ii,k)*  q(i,j+ii,k,1)*uu
          Ecs(ii,2)=jacob(i,j+ii,k)*( q(i,j+ii,k,2)*uu+dxi(i,j+ii,k,2,1)*prs(i,j+ii,k) )
          Ecs(ii,3)=jacob(i,j+ii,k)*( q(i,j+ii,k,3)*uu+dxi(i,j+ii,k,2,2)*prs(i,j+ii,k) )
          Ecs(ii,4)=jacob(i,j+ii,k)*( q(i,j+ii,k,4)*uu+dxi(i,j+ii,k,2,3)*prs(i,j+ii,k) )
          Ecs(ii,5)=jacob(i,j+ii,k)*( q(i,j+ii,k,5)+prs(i,j+ii,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j+ii,k)*q(i,j+ii,k,5+jspc)*uu
          enddo
          !
          if(num_modequ>0) then
            n=5+num_species
            do jmod=1,num_modequ
              Ecs(ii,n+jmod)=jacob(i,j+ii,k)*q(i,j+ii,k,n+jmod)*uu
            enddo
          endif
          !
        enddo
        !
        do n=1,numq
          dEcs(n)= deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)= deriv( dxi(i,j,k,2,1)  *jacob(i,j,k),                 &
                        dxi(i,j+1,k,2,1)*jacob(i,j+1,k),                 &
                        dxi(i,j+2,k,2,1)*jacob(i,j+2,k) )
        jcbi(2)= deriv( dxi(i,j,k,2,2)  *jacob(i,j,k),                 &
                        dxi(i,j+1,k,2,2)*jacob(i,j+1,k),                 &
                        dxi(i,j+2,k,2,2)*jacob(i,j+2,k) )
        jcbi(3)= deriv( dxi(i,j,k,2,3)  *jacob(i,j,k),                 &
                        dxi(i,j+1,k,2,3)*jacob(i,j+1,k),                 &
                        dxi(i,j+2,k,2,3)*jacob(i,j+2,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        uu=-(dxi(i,j,k,2,1)*vel(i,j,k,1) +                            &
             dxi(i,j,k,2,2)*vel(i,j,k,2) +                            &
             dxi(i,j,k,2,3)*vel(i,j,k,3))
        ! if(uu>=0.d0) then
          kinout=0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(ymax-ymin)
          ! LODi(4)=kinout*(pinf-prs(i,j,k))/rho(i,j,k)/css
          ! LODi(4)=kinout*(prs(i,j,k)-pinf)/rho(i,j,k)/css
          LODi(4)=kinout*(prs(i,j,k)-pinf)
        ! else
        !   var1=1.d0/sqrt( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+         &
        !                   dxi(i,j,k,2,3)**2 )
        !   kin=0.25d0*(1.d0-gmachmax2)*css/(ymax-ymin)
        !   LODi(1)=0.d0
        !   LODi(2)=kin*0.5d0*                                           &
        !                     ( dxi(i,j,k,2,3)*var1*(vel(i,j,k,2)-vinf)- &
        !                       dxi(i,j,k,2,2)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(3)=kin*0.5d0*                                           &
        !                    (-dxi(i,j,k,2,1)*var1*(vel(i,j,k,2)-vinf)+  &
        !                      dxi(i,j,k,2,2)*var1*(vel(i,j,k,1)-uinf_j0) )
        !   LODi(4)=kin*(dxi(i,j,k,2,1)*var1*(vel(i,j,k,1)-uinf_j0)+        &
        !                dxi(i,j,k,2,2)*var1*(vel(i,j,k,2)-vinf)+        &
        !                dxi(i,j,k,2,3)*var1*(vel(i,j,k,3)-winf)+        &
        !                (prs(i,j,k)-pinf)/rho(i,j,k)/css )
        ! endif
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
      do k=ks,ke
        !
        do i=-hm,im+hm
          !
          uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3)
          fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
          fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
          fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
          fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
        enddo
        !
        qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      ! !
      if(ndims==3) then
        !
        allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
        do i=is,ie
          !
          do k=-hm,km+hm
            !
            uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
               dxi(i,j,k,3,3)*vel(i,j,k,3)
            fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
            fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
            fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
            fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
          enddo
          !
          qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
      endif
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      
      if(.not.lfilter .and. nscbc_farfield_policy/=                    &
         NSCBC_FARFIELD_POLICY_NONREFLECTING.and. &
         nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_GRCBC) then
        allocate(qfilt(0:im,1:numq))
        do k=0,km
          !
          do jq=1,numq
            qfilt(:,jq)=spafilter6exp(q(:,j,k,jq),npdci,im)
            q(0:im,j,k,jq)=qfilt(:,jq)
          enddo
          call q2fvar(      q=  q(0:im,j,k,:),                   &
                      density=rho(0:im,j,k),                     &
                     velocity=vel(0:im,j,k,:),                   &
                     pressure=prs(0:im,j,k),                     &
                  temperature=tmp(0:im,j,k),                     &
                      species=spc(0:im,j,k,:)                    )
          !
        enddo
        deallocate(qfilt)
        
      endif
      !
    endif

    ! All ranks must refresh the updated upper-face x-filter values before
    ! upper-y ranks use z-direction halos in the second transverse filter.
    if(ndir==4 .and. .not.lfilter .and. nscbc_farfield_policy/=        &
       NSCBC_FARFIELD_POLICY_NONREFLECTING.and. &
       nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_GRCBC) call qswap()

    if(ndir==4 .and. jrk==jrkm) then
      j=jm
      if(.not.lfilter .and. ndims==3 .and. nscbc_farfield_policy/=     &
         NSCBC_FARFIELD_POLICY_NONREFLECTING.and. &
         nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_GRCBC) then
        allocate(qfilt(0:km,1:numq))
        do i=0,im
          do jq=1,numq
            qfilt(:,jq)=spafilter6exp(q(i,j,:,jq),npdck,km)
            q(i,j,0:km,jq)=qfilt(:,jq)
          enddo
          call q2fvar(      q=  q(i,j,0:km,:),                 &
                      density=rho(i,j,0:km),                   &
                     velocity=vel(i,j,0:km,:),                 &
                     pressure=prs(i,j,0:km),                   &
                  temperature=tmp(i,j,0:km),                   &
                      species=spc(i,j,0:km,:)                  )
        enddo
        deallocate(qfilt)
      endif

    endif
    ! The boundary RHS must consume halos from both transverse filters.
    ! Every rank participates, including ranks not touching the upper face.
    if(ndir==4.and.ndims==3.and..not.lcomb.and.numq==5.and..not.lfilter.and. &
       nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_NONREFLECTING.and. &
       nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_GRCBC) call qswap()

    if(ndir==4.and.jrk==jrkm) then
      j=jm
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      ! do k=ks,ke
      ! do i=is,ie
      do k=0,km
      do i=0,im
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          !
          uu=dxi(i,j-ii,k,2,1)*vel(i,j-ii,k,1) +                       &
             dxi(i,j-ii,k,2,2)*vel(i,j-ii,k,2) +                       &
             dxi(i,j-ii,k,2,3)*vel(i,j-ii,k,3)
          !
          Ecs(ii,1)=jacob(i,j-ii,k)*  q(i,j-ii,k,1)*uu
          Ecs(ii,2)=jacob(i,j-ii,k)*( q(i,j-ii,k,2)*uu+dxi(i,j-ii,k,2,1)*prs(i,j-ii,k) )
          Ecs(ii,3)=jacob(i,j-ii,k)*( q(i,j-ii,k,3)*uu+dxi(i,j-ii,k,2,2)*prs(i,j-ii,k) )
          Ecs(ii,4)=jacob(i,j-ii,k)*( q(i,j-ii,k,4)*uu+dxi(i,j-ii,k,2,3)*prs(i,j-ii,k) )
          Ecs(ii,5)=jacob(i,j-ii,k)*( q(i,j-ii,k,5)+prs(i,j-ii,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j-ii,k)*q(i,j-ii,k,5+jspc)*uu
          enddo
          !
          if(num_modequ>0) then
            n=5+num_species
            do jmod=1,num_modequ
              Ecs(ii,n+jmod)=jacob(i,j-ii,k)*q(i,j-ii,k,n+jmod)*uu
            enddo
          endif
          !
        enddo
        !
        do n=1,numq
          dEcs(n)=-deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=-deriv( dxi(i,j,k,2,1)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,1)*jacob(i,j-1,k),               &
                        dxi(i,j-2,k,2,1)*jacob(i,j-2,k) )
        jcbi(2)=-deriv( dxi(i,j,k,2,2)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,2)*jacob(i,j-1,k) ,              &
                        dxi(i,j-2,k,2,2)*jacob(i,j-2,k))
        jcbi(3)=-deriv( dxi(i,j,k,2,3)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,3)*jacob(i,j-1,k),               &
                        dxi(i,j-2,k,2,3)*jacob(i,j-2,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        ! if(irk==0 .and. i==0) then
        !   print*,LODi(2),LODi(3),LODi(5)
        ! endif
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        ! uu=dxi(i,j,k,2,1)*vel(i,j,k,1) +                       &
        !    dxi(i,j,k,2,2)*vel(i,j,k,2) +                       &
        !    dxi(i,j,k,2,3)*vel(i,j,k,3)
        ! if(uu>=0.d0) then
        select case(nscbc_farfield_policy)
        case(NSCBC_FARFIELD_POLICY_NONREFLECTING)
          if(keep_corner.and.irk==0.and.i==0) cycle
          if(keep_corner.and.irk==irkm.and.i==im) then
            source=Rest
          else
            call nscbc_farfield_y_upper_source(i,j,k,Rest,source)
            call nscbc_farfield_balance_incoming_lodi(LODi,source,pinv,   &
                 jacob(i,j,k),dxi(i,j,k,2,:),vel(i,j,k,:),css,lambda,     &
                 incoming)
          endif
        case(NSCBC_FARFIELD_POLICY_TARGET_RELAXATION)
          call nscbc_farfield_y_upper_incoming_lodi(LODi,pinv,i,j,k,css,&
                                                     gmachmax2)
        case(NSCBC_FARFIELD_POLICY_GRCBC)
          ! Preserve raw normal waves; impose the new closure after diffusion.
          continue
        case default
          if(numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb) then
            call nscbc_farfield_y_upper_compat_lodi(LODi,pinv,i,j,k,css)
          else
            kinout=0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(ymax-ymin)
            LODi(5)=kinout*(prs(i,j,k)-pinf)
          endif
        end select
        ! else
        !   var1=1.d0/sqrt( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+         &
        !                   dxi(i,j,k,2,3)**2 )
        !   kin=-0.250*(1.d0-gmachmax2)*css/(ymax-ymin)
        !   !
        !   ! kin=1.d0
        !   !
        !   LODi(1)=0.d0 !0.25d0*rho(i,j,k)*css*css/gamma/(ymax-ymin)*(tmp(i,j,k)-tinf)
        !   !
        !   LODi(2)=kin*0.5d0*                                           &
        !                     ( dxi(i,j,k,2,3)*var1*(vel(i,j,k,2)-vinf)- &
        !                       dxi(i,j,k,2,2)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(3)=kin*0.5d0*                                           &
        !                    (-dxi(i,j,k,2,1)*var1*(vel(i,j,k,2)-vinf)+  &
        !                      dxi(i,j,k,2,2)*var1*(vel(i,j,k,1)-uinf_jm) )
        !   LODi(5)=kin*(dxi(i,j,k,2,1)*var1*(vel(i,j,k,1)-uinf_jm)+     &
        !                dxi(i,j,k,2,2)*var1*(vel(i,j,k,2)-vinf)+        &
        !                dxi(i,j,k,2,3)*var1*(vel(i,j,k,3)-winf)+        &
        !                (prs(i,j,k)-pinf)/rho(i,j,k)/css )
        !   ! if(irk==0 .and. i==0) then
        !   !   print*,dxi(i,j,k,2,1)*var1,gmachmax2
        !   ! endif
        !   !
        ! endif
        ! LODi(5)=0.d0
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        select case(nscbc_farfield_policy)
        case(NSCBC_FARFIELD_POLICY_NONREFLECTING)
          dEcs(:)=LODi1(:)+source(:)
        case default
          dEcs(1)=LODi1(1)+Rest(1)
          dEcs(2)=LODi1(2)+Rest(2)
          dEcs(3)=LODi1(3)+Rest(3)
          dEcs(4)=LODi1(4)+Rest(4)
          dEcs(5)=LODi1(5)+Rest(5)
        end select
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        ! !
        ! if(irk==0 .and. i==0) then
        !   print*,LODi(2),LODi(3),LODi(5)
        !   print*,'-------------------------'
        ! endif
        !
      enddo
      enddo
      !
      !
      deallocate(Ecs,dEcs)
      !
      if(nscbc_farfield_policy/=NSCBC_FARFIELD_POLICY_NONREFLECTING) then
      allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
      do k=ks,ke
        !
        do i=-hm,im+hm
          !
          uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3)
          fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
          fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
          fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
          fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
        enddo
        !
        qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
      if(ndims==3) then
        !
        allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
        do i=is,ie
          !
          do k=-hm,km+hm
            !
            uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
               dxi(i,j,k,3,3)*vel(i,j,k,3)
            fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
            fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
            fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
            fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
          enddo
          !
          qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
        !
      endif
      endif
      !
    endif
    !
    if(ndir==5 .and. krk==0) then
      !
      k=0
      !
      ! allocate(qfilt(0:im,1:numq))
      ! do j=0,jm
      !   !
      !   do jq=1,numq
      !     qfilt(:,jq)=spafilter6exp(q(:,j,k,jq),npdci,im)
      !     q(0:im,j,k,jq)=qfilt(:,jq)
      !   enddo
      !   call q2fvar(      q=  q(0:im,j,k,:),                   &
      !               density=rho(0:im,j,k),                     &
      !              velocity=vel(0:im,j,k,:),                   &
      !              pressure=prs(0:im,j,k),                     &
      !           temperature=tmp(0:im,j,k),                     &
      !               species=spc(0:im,j,k,:)                    )
      !   !
      ! enddo
      ! deallocate(qfilt)
      !
      ! allocate(qfilt(0:jm,1:numq))
      ! do i=0,im
      !   !
      !   do jq=1,numq
      !     qfilt(:,jq)=spafilter6exp(q(i,:,k,jq),npdcj,jm)
      !     q(i,0:jm,k,jq)=qfilt(:,jq)
      !   enddo
      !   call q2fvar(      q=  q(i,0:jm,k,:),                   &
      !               density=rho(i,0:jm,k),                     &
      !              velocity=vel(i,0:jm,k,:),                   &
      !              pressure=prs(i,0:jm,k),                     &
      !           temperature=tmp(i,0:jm,k),                     &
      !               species=spc(i,0:jm,k,:)                    )
      !   !
      ! enddo
      ! deallocate(qfilt)
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      do j=0,jm
      do i=0,im
        ! do j=js,je
        ! do i=is,ie
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0 .and. jrk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          uu=dxi(i,j,k+ii,3,1)*vel(i,j,k+ii,1) +                       &
             dxi(i,j,k+ii,3,2)*vel(i,j,k+ii,2) +                       &
             dxi(i,j,k+ii,3,3)*vel(i,j,k+ii,3)
          !
          Ecs(ii,1)=jacob(i,j,k+ii)*  q(i,j,k+ii,1)*uu
          Ecs(ii,2)=jacob(i,j,k+ii)*( q(i,j,k+ii,2)*uu+dxi(i,j,k+ii,3,1)*prs(i,j,k+ii) )
          Ecs(ii,3)=jacob(i,j,k+ii)*( q(i,j,k+ii,3)*uu+dxi(i,j,k+ii,3,2)*prs(i,j,k+ii) )
          Ecs(ii,4)=jacob(i,j,k+ii)*( q(i,j,k+ii,4)*uu+dxi(i,j,k+ii,3,3)*prs(i,j,k+ii) )
          Ecs(ii,5)=jacob(i,j,k+ii)*( q(i,j,k+ii,5)+prs(i,j,k+ii) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j,k+ii)*q(i,j,k+ii,5+jspc)*uu
          enddo
        enddo
        !
        do n=1,numq
          dEcs(n)= deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)= deriv( dxi(i,j,k,  3,1)*jacob(i,j,k),                 &
                        dxi(i,j,k+1,3,1)*jacob(i,j,k+1),               &
                        dxi(i,j,k+2,3,1)*jacob(i,j,k+2) )
        jcbi(2)= deriv( dxi(i,j,k,  3,2)*jacob(i,j,k),                 &
                        dxi(i,j,k+1,3,2)*jacob(i,j,k+1),               &
                        dxi(i,j,k+2,3,2)*jacob(i,j,k+2) )
        jcbi(3)= deriv( dxi(i,j,k,  3,3)*jacob(i,j,k),                 &
                        dxi(i,j,k+1,3,3)*jacob(i,j,k+1),               &
                        dxi(i,j,k+2,3,3)*jacob(i,j,k+2) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        ! uu=-(dxi(i,j,k,3,1)*vel(i,j,k,1) +                            &
        !      dxi(i,j,k,3,2)*vel(i,j,k,2) +                            &
        !      dxi(i,j,k,3,3)*vel(i,j,k,3))
        ! if(uu>=0.d0) then
          kinout=0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(zmax-zmin)
          LODi(4)=kinout*(prs(i,j,k)-pinf) !/rho(i,j,k)/css
        ! else
        !   var1=1.d0/sqrt( dxi(i,j,k,3,1)**2+dxi(i,j,k,3,2)**2+         &
        !                   dxi(i,j,k,3,3)**2 )
        !   kin=0.25d0*(1.d0-gmachmax2)*css/(zmax-zmin)
        !   LODi(1)=0.d0
        !   LODi(2)=kin*0.5d0*                                           &
        !                     (-dxi(i,j,k,3,3)*var1*(vel(i,j,k,2)-vinf)+ &
        !                       dxi(i,j,k,3,2)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(3)=kin*0.5d0*                                           &
        !                    ( dxi(i,j,k,3,3)*var1*(vel(i,j,k,1)-uinf)+  &
        !                      dxi(i,j,k,3,1)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(4)=kin*(dxi(i,j,k,3,1)*var1*(vel(i,j,k,1)-uinf)+        &
        !                dxi(i,j,k,3,2)*var1*(vel(i,j,k,2)-vinf)+        &
        !                dxi(i,j,k,3,3)*var1*(vel(i,j,k,3)-winf)+        &
        !                (prs(i,j,k)-pinf)/rho(i,j,k)/css )
        ! endif
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
      do j=js,je
        !
        do i=-hm,im+hm
          !
          uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3)
          fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
          fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
          fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
          fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
        enddo
        !
        qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
      allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
      do i=is,ie
        !
        do j=-hm,jm+hm
          !
          uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
             dxi(i,j,k,2,3)*vel(i,j,k,3)
          fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
          fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
          fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
          fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
        enddo
        !
        qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
    endif
    !
    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      ! allocate(qfilt(0:im,1:numq))
      ! do j=0,jm
      !   !
      !   do jq=1,numq
      !     qfilt(:,jq)=spafilter6exp(q(:,j,k,jq),npdci,im)
      !     q(0:im,j,k,jq)=qfilt(:,jq)
      !   enddo
      !   call q2fvar(      q=  q(0:im,j,k,:),                   &
      !               density=rho(0:im,j,k),                     &
      !              velocity=vel(0:im,j,k,:),                   &
      !              pressure=prs(0:im,j,k),                     &
      !           temperature=tmp(0:im,j,k),                     &
      !               species=spc(0:im,j,k,:)                    )
      !   !
      ! enddo
      ! deallocate(qfilt)
      ! !
      ! allocate(qfilt(0:jm,1:numq))
      ! do i=0,im
      !   !
      !   do jq=1,numq
      !     qfilt(:,jq)=spafilter6exp(q(i,:,k,jq),npdcj,jm)
      !     q(i,0:jm,k,jq)=qfilt(:,jq)
      !   enddo
      !   call q2fvar(      q=  q(i,0:jm,k,:),                   &
      !               density=rho(i,0:jm,k),                     &
      !              velocity=vel(i,0:jm,k,:),                   &
      !              pressure=prs(i,0:jm,k),                     &
      !           temperature=tmp(i,0:jm,k),                     &
      !               species=spc(i,0:jm,k,:)                    )
      !   !
      ! enddo
      ! deallocate(qfilt)
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      do j=0,jm
      do i=0,im
      ! do j=js,je
      ! do i=is,ie
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0) then
        !   print*,'-----------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          uu=dxi(i,j,k-ii,3,1)*vel(i,j,k-ii,1) +                       &
             dxi(i,j,k-ii,3,2)*vel(i,j,k-ii,2) +                       &
             dxi(i,j,k-ii,3,3)*vel(i,j,k-ii,3)
          !
          Ecs(ii,1)=jacob(i,j,k-ii)*  q(i,j,k-ii,1)*uu
          Ecs(ii,2)=jacob(i,j,k-ii)*( q(i,j,k-ii,2)*uu+dxi(i,j,k-ii,3,1)*prs(i,j,k-ii) )
          Ecs(ii,3)=jacob(i,j,k-ii)*( q(i,j,k-ii,3)*uu+dxi(i,j,k-ii,3,2)*prs(i,j,k-ii) )
          Ecs(ii,4)=jacob(i,j,k-ii)*( q(i,j,k-ii,4)*uu+dxi(i,j,k-ii,3,3)*prs(i,j,k-ii) )
          Ecs(ii,5)=jacob(i,j,k-ii)*( q(i,j,k-ii,5)+prs(i,j,k-ii) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j,k-ii)*q(i,j,k-ii,5+jspc)*uu
          enddo
        enddo
        !
        do n=1,numq
          dEcs(n)=-deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=-deriv( dxi(i,j,k,  3,1)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,1)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,1)*jacob(i,j,k-2) )
        jcbi(2)=-deriv( dxi(i,j,k,  3,2)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,2)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,2)*jacob(i,j,k-2) )
        jcbi(3)=-deriv( dxi(i,j,k,  3,3)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,3)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,3)*jacob(i,j,k-2) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        ! !
        ! uu= (dxi(i,j,k,3,1)*vel(i,j,k,1) +                            &
        !      dxi(i,j,k,3,2)*vel(i,j,k,2) +                            &
        !      dxi(i,j,k,3,3)*vel(i,j,k,3))
        ! if(uu>=0.d0) then
          kinout=0.25e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(zmax-zmin)
          LODi(5)=kinout*(prs(i,j,k)-pinf) !/rho(i,j,k)/css
        ! else
        !   var1=1.d0/sqrt( dxi(i,j,k,3,1)**2+dxi(i,j,k,3,2)**2+         &
        !                   dxi(i,j,k,3,3)**2 )
        !   kin=-0.25d0*(1.d0-gmachmax2)*css/(zmax-zmin)
        !   LODi(1)=0.d0
        !   LODi(2)=kin*0.5d0*                                           &
        !                     (-dxi(i,j,k,3,3)*var1*(vel(i,j,k,2)-vinf)+ &
        !                       dxi(i,j,k,3,2)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(3)=kin*0.5d0*                                           &
        !                    ( dxi(i,j,k,3,3)*var1*(vel(i,j,k,1)-uinf)+  &
        !                      dxi(i,j,k,3,1)*var1*(vel(i,j,k,3)-winf) )
        !   LODi(5)=kin*(dxi(i,j,k,3,1)*var1*(vel(i,j,k,1)-uinf)+        &
        !                dxi(i,j,k,3,2)*var1*(vel(i,j,k,2)-vinf)+        &
        !                dxi(i,j,k,3,3)*var1*(vel(i,j,k,3)-winf)+        &
        !                (prs(i,j,k)-pinf)/rho(i,j,k)/css )
        ! endif
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
      do j=js,je
        !
        do i=-hm,im+hm
          !
          uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3)
          fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
          fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
          fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
          fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
        enddo
        !
        qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
      allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
      do i=is,ie
        !
        do j=-hm,jm+hm
          !
          uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
             dxi(i,j,k,2,3)*vel(i,j,k,3)
          fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
          fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
          fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
          fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
        enddo
        !
        qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
    endif
    !
  end subroutine farfield_nscbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine farfield_nscbc.                         |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply outflow bc using nscbc.               |
  !+-------------------------------------------------------------------+
  !| ref: Jae Wook Kim, AIAA JOURNAL Vol. 38, No. 11, November 2000    |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine outflow_nscbc(ndir,filter_only,rhs_only)
    !
    use commvar,   only : xmin,xmax,mach,nondimen,conschm,difschm,lcomb
    use fludyna,   only : thermal,fvar2q,q2fvar,sos
    use commfunc,  only : deriv
    use derivative,only : ddfc
    use filter,    only : spafilter6exp
    use parallel,  only : psum,mpi_imax,qswap
#ifdef ASTR_BUILD_TESTING
    use boundary_high_order, only: h1_outlet_filter_candidate,boundary_positive_filter5
#endif
#ifdef COMB
    use thermchem, only : aceval
#endif
    !
    ! arguments
    integer,intent(in) :: ndir
    logical,intent(in),optional :: filter_only,rhs_only
    !
    ! local data
    integer :: i,j,k,l,jspc,jq,ii,n,m,spanwise_jfirst,spanwise_jlast
    real(real_kind) :: pinv(5,5),pnor(5,5),Pmult(5,5),E(5),F(5),G(5),Rest(5),  &
               jcbi(3),LODi1(5),LODi(5)
    real(real_kind),allocatable :: Ecs(:,:),dEcs(:),fcs(:,:),dfcs(:,:),qfilt(:,:)
    real(real_kind) :: uu,css,gmachmax2,kinout,kin,var1,var2,psonic,rncout,fdamp
    real(real_kind) :: normal_speed,wave_tolerance,metric_norm
    real(real_kind) :: back_rate,plus_rate,qtarget(5),dq(5)
    logical :: compact_plate_outlet,only_filter,only_rhs
#ifdef ASTR_BUILD_TESTING
    real(real_kind) :: filter_base(5),filter_trial(5),filter_theta
    integer :: filter_status
#endif
    !
    only_filter=.false.; only_rhs=.false.
    if(present(filter_only)) only_filter=filter_only
    if(present(rhs_only)) only_rhs=rhs_only
    compact_plate_outlet=ndir==2.and.numq==5.and..not.lcomb.and. &
      conschm=='743e'.and.difschm=='643c'
    compact_plate_outlet=compact_plate_outlet.or.(ndir==2.and.explicit_profile_nscbc_corrections_enabled())
    compact_plate_outlet=compact_plate_outlet.or.(ndir==2.and.profile_nscbc_outlet_enabled())
    compact_plate_outlet=compact_plate_outlet.or.(ndir==2.and.weno_profile_layout().and.profile_nonreflecting_corner_enabled())
    gmachmax2=0.e0_real_kind
    !
    if(ndir==1 .and. irk==0) then
      i=0
      do k=0,km
      do j=0,jm
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        var1=1.e0_real_kind/( dxi(i,j,k,1,1)**2+dxi(i,j,k,1,2)**2+               &
                    dxi(i,j,k,1,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,1,1)+vel(i,j,k,2)*dxi(i,j,k,1,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,1,3)
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
        !
      enddo
      enddo
    endif
    if(ndir==2 .and. irk==irkm) then
      i=im
      do k=0,km
      do j=0,jm
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        var1=1.e0_real_kind/( dxi(i,j,k,1,1)**2+dxi(i,j,k,1,2)**2+               &
                    dxi(i,j,k,1,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,1,1)+vel(i,j,k,2)*dxi(i,j,k,1,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,1,3)
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
        !
      enddo
      enddo
    endif
    gmachmax2=pmax(gmachmax2)
    !
    ! print*,' ** gmachmax2',gmachmax2
    !
    if(ndir==1 .and. irk==0) then
      !
      i=0
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))

      do k=0,km
      do j=0,jm
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.true.)
        !
        do ii=0,2
          uu=dxi(i+ii,j,k,1,1)*vel(i+ii,j,k,1) +                       &
             dxi(i+ii,j,k,1,2)*vel(i+ii,j,k,2) +                       &
             dxi(i+ii,j,k,1,3)*vel(i+ii,j,k,3)
          !
          Ecs(ii,1)=jacob(i+ii,j,k)*  q(i+ii,j,k,1)*uu
          Ecs(ii,2)=jacob(i+ii,j,k)*( q(i+ii,j,k,2)*uu+dxi(i+ii,j,k,1,1)*prs(i+ii,j,k) )
          Ecs(ii,3)=jacob(i+ii,j,k)*( q(i+ii,j,k,3)*uu+dxi(i+ii,j,k,1,2)*prs(i+ii,j,k) )
          Ecs(ii,4)=jacob(i+ii,j,k)*( q(i+ii,j,k,4)*uu+dxi(i+ii,j,k,1,3)*prs(i+ii,j,k) )
          Ecs(ii,5)=jacob(i+ii,j,k)*( q(i+ii,j,k,5)+prs(i+ii,j,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i+ii,j,k)*q(i+ii,j,k,5+jspc)*uu
          enddo
        enddo
        !
        do n=1,numq
          dEcs(n)=deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=deriv( dxi(i,  j,k,1,1)*jacob(i,j,k),                 &
                       dxi(i+1,j,k,1,1)*jacob(i+1,j,k),               &
                       dxi(i+2,j,k,1,1)*jacob(i+2,j,k) )
        jcbi(2)=deriv( dxi(i,  j,k,1,2)*jacob(i,j,k),                 &
                       dxi(i+1,j,k,1,2)*jacob(i+1,j,k),               &
                       dxi(i+2,j,k,1,2)*jacob(i+2,j,k) )
        jcbi(3)=deriv( dxi(i,  j,k,1,3)*jacob(i,j,k),                 &
                       dxi(i+1,j,k,1,3)*jacob(i+1,j,k),               &
                       dxi(i+2,j,k,1,3)*jacob(i+2,j,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        uu=-(dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3))
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        kinout=20.e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(xmax-xmin)
        LODi(4)=kinout*(prs(i,j,k)-pinf)
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      if(ndims>=2) then
        !
        allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
        do k=ks,ke
          !
          do j=-hm,jm+hm
            !
            uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
               dxi(i,j,k,2,3)*vel(i,j,k,3)
            fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
            fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
            fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
            fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
          enddo
          !
          qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
        !
        if(ndims==3) then

          allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
          do j=js,je

            do k=-hm,km+hm

              uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
                 dxi(i,j,k,3,3)*vel(i,j,k,3)
              fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
              fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
              fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
              fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
              fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
              do jspc=1,num_species
                fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
              enddo

            enddo

            do n=1,numq
              dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
            enddo

            qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)

          enddo
          deallocate(fcs,dfcs)

        endif
        !
      endif
      !
    endif
      !
    if(ndir==2 .and. irk==irkm.and..not.only_rhs) then
      !
      i=im

      allocate(qfilt(0:jm,1:numq))
      do k=0,km
        !
        do jq=1,numq
          qfilt(:,jq)=spafilter6exp(q(i,:,k,jq),npdcj,jm)
          if(compact_plate_outlet.and.bctype(3)==41.and.(npdcj==1.or.npdcj==4)) &
            qfilt(0,jq)=q(i,0,k,jq)
#ifdef ASTR_BUILD_TESTING
          if(.not.h1_outlet_filter_candidate) then
#endif
            q(i,0:jm,k,jq)=qfilt(:,jq)
#ifdef ASTR_BUILD_TESTING
          endif
#endif
        enddo
#ifdef ASTR_BUILD_TESTING
        if(h1_outlet_filter_candidate) then
          if(.not.allocated(h1_outlet_filter_theta)) allocate(h1_outlet_filter_theta(0:jm,0:km))
          do j=0,jm
            filter_base=q(i,j,k,1:5); filter_trial=qfilt(j,1:5)
            call boundary_positive_filter5(filter_base,filter_trial,filter_theta,filter_status)
            if(filter_status/=0) then
              print *, 'H1_OUTLET_FILTER_FAILURE CPU ',mpirank,[i,j,k],filter_status
              error stop 'H1 outlet filter requires finite candidates and admissible inputs/results'
            endif
            q(i,j,k,1:5)=filter_trial
            h1_outlet_filter_theta(j,k)=filter_theta
          enddo
        endif
#endif
        call q2fvar(      q=  q(i,0:jm,k,:),                   &
                    density=rho(i,0:jm,k),                     &
                   velocity=vel(i,0:jm,k,:),                   &
                   pressure=prs(i,0:jm,k),                     &
                temperature=tmp(i,0:jm,k),                     &
                    species=spc(i,0:jm,k,:)                    )
        !
      enddo
      deallocate(qfilt)
    endif
    ! All ranks participate: transverse derivatives must see the filtered face.
    if(compact_plate_outlet.or.(ndir==2.and.weno_profile_outlet_enabled())) call qswap()
    if(only_filter) return
    if(high_order_boundary_enabled.and.ndir==2) return
    if(ndir==2 .and. irk==irkm) then
      i=im

      allocate(Ecs(0:2,1:numq),dEcs(1:numq))

      do k=0,km
      do j=0,jm
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,1,:),inv=.true.)
        !
        ! Pmult=MatMul(pnor,Pinv)
        ! if(jrk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(1X,E15.7E3))")Pmult(1,:)
        !   write(*,"(5(1X,E15.7E3))")Pmult(2,:)
        !   write(*,"(5(1X,E15.7E3))")Pmult(3,:)
        !   write(*,"(5(1X,E15.7E3))")Pmult(4,:)
        !   write(*,"(5(1X,E15.7E3))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          uu=dxi(i-ii,j,k,1,1)*vel(i-ii,j,k,1) +                       &
             dxi(i-ii,j,k,1,2)*vel(i-ii,j,k,2) +                       &
             dxi(i-ii,j,k,1,3)*vel(i-ii,j,k,3)
          !
          Ecs(ii,1)=jacob(i-ii,j,k)*  q(i-ii,j,k,1)*uu
          Ecs(ii,2)=jacob(i-ii,j,k)*( q(i-ii,j,k,2)*uu+dxi(i-ii,j,k,1,1)*prs(i-ii,j,k) )
          Ecs(ii,3)=jacob(i-ii,j,k)*( q(i-ii,j,k,3)*uu+dxi(i-ii,j,k,1,2)*prs(i-ii,j,k) )
          Ecs(ii,4)=jacob(i-ii,j,k)*( q(i-ii,j,k,4)*uu+dxi(i-ii,j,k,1,3)*prs(i-ii,j,k) )
          Ecs(ii,5)=jacob(i-ii,j,k)*( q(i-ii,j,k,5)+prs(i-ii,j,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i-ii,j,k)*q(i-ii,j,k,5+jspc)*uu
          enddo
        enddo
        !
        do n=1,numq
          dEcs(n)=-deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=-deriv( dxi(i,j,k,1,1)  *jacob(i,j,k),                 &
                        dxi(i-1,j,k,1,1)*jacob(i-1,j,k),               &
                        dxi(i-2,j,k,1,1)*jacob(i-2,j,k) )
        jcbi(2)=-deriv( dxi(i,j,k,1,2)  *jacob(i,j,k),                 &
                        dxi(i-1,j,k,1,2)*jacob(i-1,j,k),               &
                        dxi(i-2,j,k,1,2)*jacob(i-2,j,k) )
        jcbi(3)=-deriv( dxi(i,j,k,1,3)  *jacob(i,j,k),                 &
                        dxi(i-1,j,k,1,3)*jacob(i-1,j,k),               &
                        dxi(i-2,j,k,1,3)*jacob(i-2,j,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        ! do m=1,5
        !   LODi(m)=0.d0
        !   do n=1,5
        !     LODi(m)=pinv(m,n)*LODi1(n)
        !   enddo
        ! enddo
        ! LODi=LODi/jacob(i,j,k)
        !
        ! uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
        !    dxi(i,j,k,1,3)*vel(i,j,k,3)
        !
        ! css=sos(tmp(i,j,k),spc(i,j,k,:))
        ! !
        ! ! if(uu>=0.d0) then
        ! !   !
        ! !   ! if(uu<css) then
        ! !   !   kinout=0.25d0*(1.d0-gmachmax2)*css/(xmax-xmin)
        ! !   !   LODi(5)=kinout*(prs(i,j,k)-pinf)/rho(i,j,k)/css
        ! !   ! endif
        ! !   ! else
        ! !   !   LODi(5)=0.d0
        ! !   ! endif
        ! !   !
        ! ! kinout=0.25d0*(1.d0-gmachmax2)*css/(xmax-xmin)
        
        ! var1=(uu/css-0.5d0)*10.d0

        ! fdamp=0.5d0*(1.d0-tanh(var1))

        ! ! kinout=100.d0*(1.d0-gmachmax2)*css/(xmax-xmin)
        ! kinout=0.5d0*(1.d0-gmachmax2)*css/(xmax-xmin)
        ! ! LODi(5)=kinout*(prs(i,j,k)-pinf*pout) !*fdamp
        ! LODi(5)=kinout*(prs(i,j,k)-pinf)
        
        ! LODi(5)=kinout*(prs(i,j,k)-pinf)
        ! LODi(5)=kinout*(pinf-prs(i,j,k))/rho(i,j,k)/css
        
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        if(numq==5.and.num_species==0.and.num_modequ==0.and..not.lcomb) then
          metric_norm=sqrt(sum(dxi(i,j,k,1,:)**2))
          normal_speed=sum(dxi(i,j,k,1,:)*vel(i,j,k,:))/metric_norm
          wave_tolerance=64.e0_real_kind*epsilon(1.e0_real_kind)*max(css,abs(normal_speed))
          if(normal_speed-css < -wave_tolerance) then
            kinout=3.75e0_real_kind*max(0.e0_real_kind,1.e0_real_kind-(normal_speed/css)**2)*css/(xmax-xmin)
            LODi(5)=kinout*((prs(i,j,k)-pinf*pout)/rho(i,j,k)/css)*sqrt(2.e0_real_kind)
          endif
          if(normal_speed < -wave_tolerance) then
            qtarget=[roinf*pout,roinf*pout*uinf,roinf*pout*vinf,roinf*pout*winf, &
              pinf*pout/(gamma-1.e0_real_kind)+0.5e0_real_kind*roinf*pout*(uinf*uinf+vinf*vinf+winf*winf)]
            dq=q(i,j,k,1:5)-qtarget
            back_rate=0.25e0_real_kind*(-normal_speed)/(xmax-xmin)
            do m=1,3
              LODi(m)=back_rate*sum(pinv(m,:)*dq)
            enddo
            LODi(5)=LODi(5)+back_rate*sum(pinv(5,:)*dq)
            if(normal_speed+css < -wave_tolerance) then
              plus_rate=0.25e0_real_kind*(-normal_speed-css)/(xmax-xmin)
              LODi(4)=plus_rate*sum(pinv(4,:)*dq)
            endif
          endif
        else
          kinout=3.75e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(xmax-xmin)
          LODi(5)=kinout*(prs(i,j,k)-pinf*pout)
        endif

        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      if(ndims>=2) then
        !
        allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
        do k=ks,ke

          do j=-hm,jm+hm
            !
            uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
               dxi(i,j,k,2,3)*vel(i,j,k,3)
            fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
            fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
            fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
            fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
          enddo
          !
          qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
        !
        if(ndims==3) then
          !
          allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
          spanwise_jfirst=js
          spanwise_jlast=je
          ! GRCBC retains the outlet's spanwise transport at the bottom intersection.
          if(jrk==0.and.any(bctype(3)==[41,421]).and.(low_order_incident_enabled().or.weno_grcbc_enabled())) spanwise_jfirst=0
          ! The top face excludes physical x endpoints: the outlet owns this z term.
          if(jrk==jrkm.and.nscbc_outlet_top_spanwise_enabled()) spanwise_jlast=jm
          do j=spanwise_jfirst,spanwise_jlast
            !
            do k=-hm,km+hm
              !
              uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
                 dxi(i,j,k,3,3)*vel(i,j,k,3)
              fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
              fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
              fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
              fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
              fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
              do jspc=1,num_species
                fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
              enddo
              !
            enddo
            !
            do n=1,numq
              dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
            enddo
            !
            qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
            !
          enddo
          !
          deallocate(fcs,dfcs)
          !
        endif

      endif
      !
      !
    endif
    !
    gmachmax2=0.e0_real_kind
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        var1=1.e0_real_kind/( dxi(i,j,k,2,1)**2+dxi(i,j,k,2,2)**2+               &
                    dxi(i,j,k,2,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,2,1)+vel(i,j,k,2)*dxi(i,j,k,2,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,2,3)
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
        !
      enddo
      enddo
      !
    endif
    gmachmax2=pmax(gmachmax2)
    ! !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      !
      do k=0,km
      do i=0,im
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,2,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          !
          uu=dxi(i,j-ii,k,2,1)*vel(i,j-ii,k,1) +                       &
             dxi(i,j-ii,k,2,2)*vel(i,j-ii,k,2) +                       &
             dxi(i,j-ii,k,2,3)*vel(i,j-ii,k,3)
          !
          Ecs(ii,1)=jacob(i,j-ii,k)*  q(i,j-ii,k,1)*uu
          Ecs(ii,2)=jacob(i,j-ii,k)*( q(i,j-ii,k,2)*uu+dxi(i,j-ii,k,2,1)*prs(i,j-ii,k) )
          Ecs(ii,3)=jacob(i,j-ii,k)*( q(i,j-ii,k,3)*uu+dxi(i,j-ii,k,2,2)*prs(i,j-ii,k) )
          Ecs(ii,4)=jacob(i,j-ii,k)*( q(i,j-ii,k,4)*uu+dxi(i,j-ii,k,2,3)*prs(i,j-ii,k) )
          Ecs(ii,5)=jacob(i,j-ii,k)*( q(i,j-ii,k,5)+prs(i,j-ii,k) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j-ii,k)*q(i,j-ii,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dEcs(n)=-deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=-deriv( dxi(i,j,k,2,1)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,1)*jacob(i,j-1,k),               &
                        dxi(i,j-2,k,2,1)*jacob(i,j-2,k) )
        jcbi(2)=-deriv( dxi(i,j,k,2,2)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,2)*jacob(i,j-1,k) ,              &
                        dxi(i,j-2,k,2,2)*jacob(i,j-2,k))
        jcbi(3)=-deriv( dxi(i,j,k,2,3)  *jacob(i,j,k),                 &
                        dxi(i,j-1,k,2,3)*jacob(i,j-1,k),               &
                        dxi(i,j-2,k,2,3)*jacob(i,j-2,k) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        ! if(irk==0 .and. i==0) then
        !   print*,LODi(2),LODi(3),LODi(5)
        ! endif
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        ! uu=dxi(i,j,k,2,1)*vel(i,j,k,1) +                       &
        !    dxi(i,j,k,2,2)*vel(i,j,k,2) +                       &
        !    dxi(i,j,k,2,3)*vel(i,j,k,3)
        ! if(uu>=0.d0) then
        kinout=0.5e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(ymax-ymin)
        ! LODi(5)=kinout*(prs(i,j,k)-pinf)/rho(i,j,k)/css
        LODi(5)=kinout*(prs(i,j,k)-pinf)
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      if(ndims>=2) then
        allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
        do k=ks,ke
          !
          do i=-hm,im+hm
            !
            uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
               dxi(i,j,k,1,3)*vel(i,j,k,3)
            fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
            fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
            fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
            fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
            fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
            do jspc=1,num_species
              fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
            enddo
            !
          enddo
          !
          do n=1,numq
            dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
          enddo
          !
          qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
          !
        enddo
        !
        deallocate(fcs,dfcs)
        !
        if(ndims==3) then
          !
          allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq))
          do i=is,ie
            !
            do k=-hm,km+hm
              !
              uu=dxi(i,j,k,3,1)*vel(i,j,k,1)+dxi(i,j,k,3,2)*vel(i,j,k,2) + &
                 dxi(i,j,k,3,3)*vel(i,j,k,3)
              fcs(k,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
              fcs(k,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,3,1)*prs(i,j,k) )
              fcs(k,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,3,2)*prs(i,j,k) )
              fcs(k,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,3,3)*prs(i,j,k) )
              fcs(k,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
              do jspc=1,num_species
                fcs(k,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
              enddo
              !
            enddo
            !
            do n=1,numq
              dfcs(:,n)=ddfc(fcs(:,n),'222e',npdck,km)
            enddo
            !
            qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
            !
          enddo
          !
          deallocate(fcs,dfcs)
          !
        endif

      endif
      ! !
      !
    endif
    !

    gmachmax2=0.e0_real_kind
    !
    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      do j=0,jm
      do i=0,im
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        var1=1.e0_real_kind/( dxi(i,j,k,3,1)**2+dxi(i,j,k,3,2)**2+               &
                    dxi(i,j,k,3,3)**2 )
        var2=vel(i,j,k,1)*dxi(i,j,k,3,1)+vel(i,j,k,2)*dxi(i,j,k,3,2)+  &
             vel(i,j,k,3)*dxi(i,j,k,3,3)
        gmachmax2=max(gmachmax2,var2*var2*var1/css/css)
        !
      enddo
      enddo
      !
    endif
    gmachmax2=pmax(gmachmax2)
    !


    if(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      allocate(Ecs(0:2,1:numq),dEcs(1:numq))
      !
      do j=0,jm
      do i=0,im
        !
        pnor=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.false.)
        pinv=pmatrix(rho(i,j,k),vel(i,j,k,1),vel(i,j,k,2),            &
                     vel(i,j,k,3),tmp(i,j,k),spc(i,j,k,:),dxi(i,j,k,3,:),inv=.true.)
        !
        ! Pmult=MatMul(Pinv,pnor)
        ! if(irk==0) then
        !   print*,'---------------------------------------------------------'
        !   write(*,"(5(F7.4))")Pmult(1,:)
        !   write(*,"(5(F7.4))")Pmult(2,:)
        !   write(*,"(5(F7.4))")Pmult(3,:)
        !   write(*,"(5(F7.4))")Pmult(4,:)
        !   write(*,"(5(F7.4))")Pmult(5,:)
        ! end if
        !
        do ii=0,2
          !
          uu=dxi(i,j,k-ii,3,1)*vel(i,j,k-ii,1) +                       &
             dxi(i,j,k-ii,3,2)*vel(i,j,k-ii,2) +                       &
             dxi(i,j,k-ii,3,3)*vel(i,j,k-ii,3)
          !
          Ecs(ii,1)=jacob(i,j,k-ii)*  q(i,j,k-ii,1)*uu
          Ecs(ii,2)=jacob(i,j,k-ii)*( q(i,j,k-ii,2)*uu+dxi(i,j,k-ii,3,1)*prs(i,j,k-ii) )
          Ecs(ii,3)=jacob(i,j,k-ii)*( q(i,j,k-ii,3)*uu+dxi(i,j,k-ii,3,2)*prs(i,j,k-ii) )
          Ecs(ii,4)=jacob(i,j,k-ii)*( q(i,j,k-ii,4)*uu+dxi(i,j,k-ii,3,3)*prs(i,j,k-ii) )
          Ecs(ii,5)=jacob(i,j,k-ii)*( q(i,j,k-ii,5)+prs(i,j,k-ii) )*uu
          do jspc=1,num_species
            Ecs(ii,5+jspc)=jacob(i,j,k-ii)*q(i,j,k-ii,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dEcs(n)=-deriv( Ecs(0,n),Ecs(1,n),Ecs(2,n) )
        enddo
        !
        E(1)= q(i,j,k,2)
        E(2)= q(i,j,k,2)*vel(i,j,k,1)+prs(i,j,k)
        E(3)= q(i,j,k,3)*vel(i,j,k,1)
        E(4)= q(i,j,k,4)*vel(i,j,k,1)
        E(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,1)
        !
        F(1)= q(i,j,k,3)
        F(2)= q(i,j,k,2)*vel(i,j,k,2)
        F(3)= q(i,j,k,3)*vel(i,j,k,2)+prs(i,j,k)
        F(4)= q(i,j,k,4)*vel(i,j,k,2)
        F(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,2)
        !
        G(1)= q(i,j,k,4)
        G(2)= q(i,j,k,2)*vel(i,j,k,3)
        G(3)= q(i,j,k,3)*vel(i,j,k,3)
        G(4)= q(i,j,k,4)*vel(i,j,k,3)+prs(i,j,k)
        G(5)=(q(i,j,k,5)+prs(i,j,k))*vel(i,j,k,3)
        !
        jcbi(1)=-deriv( dxi(i,j,k,  3,1)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,1)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,1)*jacob(i,j,k-2) )
        jcbi(2)=-deriv( dxi(i,j,k,  3,2)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,2)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,2)*jacob(i,j,k-2) )
        jcbi(3)=-deriv( dxi(i,j,k,  3,3)*jacob(i,j,k),                 &
                        dxi(i,j,k-1,3,3)*jacob(i,j,k-1),               &
                        dxi(i,j,k-2,3,3)*jacob(i,j,k-2) )
        !
        Rest(1)=E(1)*Jcbi(1)+F(1)*Jcbi(2)+G(1)*Jcbi(3)
        Rest(2)=E(2)*Jcbi(1)+F(2)*Jcbi(2)+G(2)*Jcbi(3)
        Rest(3)=E(3)*Jcbi(1)+F(3)*Jcbi(2)+G(3)*Jcbi(3)
        Rest(4)=E(4)*Jcbi(1)+F(4)*Jcbi(2)+G(4)*Jcbi(3)
        Rest(5)=E(5)*Jcbi(1)+F(5)*Jcbi(2)+G(5)*Jcbi(3)
        !
        LODi1(1)=dEcs(1)-Rest(1)
        LODi1(2)=dEcs(2)-Rest(2)
        LODi1(3)=dEcs(3)-Rest(3)
        LODi1(4)=dEcs(4)-Rest(4)
        LODi1(5)=dEcs(5)-Rest(5)
        !
        LODi=MatMul(pinv,LODi1)/jacob(i,j,k)
        !
        css=sos(tmp(i,j,k),spc(i,j,k,:))
        !
        ! uu=dxi(i,j,k,3,1)*vel(i,j,k,1) +                       &
        !    dxi(i,j,k,3,2)*vel(i,j,k,2) +                       &
        !    dxi(i,j,k,3,3)*vel(i,j,k,3)
        ! if(uu>=0.d0) then
        kinout=0.5e0_real_kind*(1.e0_real_kind-gmachmax2)*css/(zmax-zmin)
        ! LODi(5)=kinout*(prs(i,j,k)-pinf)/rho(i,j,k)/css
        LODi(5)=kinout*(prs(i,j,k)-pinf)
        !
        LODi1=MatMul(pnor,LODi)*jacob(i,j,k)
        !
        dEcs(1)=LODi1(1)+Rest(1)
        dEcs(2)=LODi1(2)+Rest(2)
        dEcs(3)=LODi1(3)+Rest(3)
        dEcs(4)=LODi1(4)+Rest(4)
        dEcs(5)=LODi1(5)+Rest(5)
        !
        qrhs(i,j,k,:)=qrhs(i,j,k,:)+dEcs(:)
        !
      enddo
      enddo
      !
      deallocate(Ecs,dEcs)
      !
      allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq))
      do j=js,je
        !
        do i=-hm,im+hm
          !
          uu=dxi(i,j,k,1,1)*vel(i,j,k,1)+dxi(i,j,k,1,2)*vel(i,j,k,2) + &
             dxi(i,j,k,1,3)*vel(i,j,k,3)
          fcs(i,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(i,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,1,1)*prs(i,j,k) )
          fcs(i,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,1,2)*prs(i,j,k) )
          fcs(i,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,1,3)*prs(i,j,k) )
          fcs(i,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(i,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdci,im)
        enddo
        !
        qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
      !
      allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq))
      do i=is,ie
        !
        do j=-hm,jm+hm
          !
          uu=dxi(i,j,k,2,1)*vel(i,j,k,1)+dxi(i,j,k,2,2)*vel(i,j,k,2) + &
             dxi(i,j,k,2,3)*vel(i,j,k,3)
          fcs(j,1)=jacob(i,j,k)*  q(i,j,k,1)*uu
          fcs(j,2)=jacob(i,j,k)*( q(i,j,k,2)*uu+dxi(i,j,k,2,1)*prs(i,j,k) )
          fcs(j,3)=jacob(i,j,k)*( q(i,j,k,3)*uu+dxi(i,j,k,2,2)*prs(i,j,k) )
          fcs(j,4)=jacob(i,j,k)*( q(i,j,k,4)*uu+dxi(i,j,k,2,3)*prs(i,j,k) )
          fcs(j,5)=jacob(i,j,k)*( q(i,j,k,5)+prs(i,j,k) )*uu
          do jspc=1,num_species
            fcs(j,5+jspc)=jacob(i,j,k)*q(i,j,k,5+jspc)*uu
          enddo
          !
        enddo
        !
        do n=1,numq
          dfcs(:,n)=ddfc(fcs(:,n),'222e',npdcj,jm)
        enddo
        !
        qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
        !
      enddo
      !
      deallocate(fcs,dfcs)
        !
    endif

  end subroutine outflow_nscbc
  !
  function pmatrix(rho,u,v,w,t,sp,ddi,inv)
    !
    use commvar, only : gamma
    use fludyna, only : sos
    !
    ! arguments
    real(real_kind) :: pmatrix(5,5)
    logical,intent(in) :: inv
    real(real_kind),intent(in) :: rho,u,v,w,t,sp(:),ddi(3)
    !
    ! local data
    real(real_kind) :: var1,nx,ny,nz,a1,a2,a3,a4,a5,a6,c,VV,phi
    !
    c=sos(t,sp)
    var1=1.e0_real_kind/sqrt(ddi(1)*ddi(1)+ddi(2)*ddi(2)+ddi(3)*ddi(3))
    nx=ddi(1)*var1
    ny=ddi(2)*var1
    nz=ddi(3)*var1
    phi=0.5e0_real_kind*(gamma-1.e0_real_kind)*(u*u+v*v+w*w)
    VV=nx*u+ny*v+nz*w
    a1=gamma-1.e0_real_kind
    a2=1.e0_real_kind/(sqrt(2.e0_real_kind)*rho*c)
    a3=rho/(c*sqrt(2.e0_real_kind))
    a4=(phi+c*c)/(gamma-1.e0_real_kind)
    a5=1.e0_real_kind-phi/(c*c)
    a6=phi/(gamma-1.e0_real_kind)
    !
    ! pmatrix=0.d0
    !
    if(inv) then
      !
      pmatrix(1,1)= nx*a5-(nz*v-ny*w)/rho
      pmatrix(1,2)= nx*a1*u/(c*c)
      pmatrix(1,3)= nx*a1*v/(c*c)+nz/rho
      pmatrix(1,4)= nx*a1*w/(c*c)-ny/rho
      pmatrix(1,5)=-nx*a1/(c*c)
      ! 
      pmatrix(2,1)= ny*a5-(nx*w-nz*u)/rho
      pmatrix(2,2)= ny*a1*u/(c*c)-nz/rho
      pmatrix(2,3)= ny*a1*v/(c*c)
      pmatrix(2,4)= ny*a1*w/(c*c)+nx/rho
      pmatrix(2,5)=-ny*a1/(c*c)
      ! 
      pmatrix(3,1)= nz*a5-(ny*u-nx*v)/rho
      pmatrix(3,2)= nz*a1*u/(c*c)+ny/rho
      pmatrix(3,3)= nz*a1*v/(c*c)-nx/rho
      pmatrix(3,4)= nz*a1*w/(c*c)
      pmatrix(3,5)=-nz*a1/(c*c)
      ! 
      pmatrix(4,1)= a2*(phi-c*VV)
      pmatrix(4,2)=-a2*(a1*u-nx*c)
      pmatrix(4,3)=-a2*(a1*v-ny*c)
      pmatrix(4,4)=-a2*(a1*w-nz*c)
      pmatrix(4,5)= a1*a2
      ! 
      pmatrix(5,1)= a2*(phi+c*VV)
      pmatrix(5,2)=-a2*(a1*u+nx*c)
      pmatrix(5,3)=-a2*(a1*v+ny*c)
      pmatrix(5,4)=-a2*(a1*w+nz*c)
      pmatrix(5,5)= a1*a2
      ! 
    else
      !
      pmatrix(1,1)=nx
      pmatrix(1,2)=ny
      pmatrix(1,3)=nz
      pmatrix(1,4)=a3
      pmatrix(1,5)=a3
      !
      pmatrix(2,1)=nx*u
      pmatrix(2,2)=ny*u-nz*rho
      pmatrix(2,3)=nz*u+ny*rho
      pmatrix(2,4)=a3*(u+nx*c)
      pmatrix(2,5)=a3*(u-nx*c)
      ! 
      pmatrix(3,1)=nx*v+nz*rho
      pmatrix(3,2)=ny*v
      pmatrix(3,3)=nz*v-nx*rho
      pmatrix(3,4)=a3*(v+ny*c)
      pmatrix(3,5)=a3*(v-ny*c)
      !
      pmatrix(4,1)=nx*w-ny*rho
      pmatrix(4,2)=ny*w+nx*rho
      pmatrix(4,3)=nz*w
      pmatrix(4,4)=a3*(w+nz*c)
      pmatrix(4,5)=a3*(w-nz*c)
      !
      pmatrix(5,1)=nx*a6+rho*(nz*v-ny*w)
      pmatrix(5,2)=ny*a6+rho*(nx*w-nz*u)
      pmatrix(5,3)=nz*a6+rho*(ny*u-nx*v)
      pmatrix(5,4)=a3*(a4+c*VV)
      pmatrix(5,5)=a3*(a4-c*VV)
      !
    endif
    !
  end function pmatrix
  !
  ! function pmatrix2(rho,u,v,w,t,ddi,inv) result(pmatrix)
  !   !
  !   use commvar, only : gamma
  !   use fludyna, only : sos
  !   !
  !   ! arguments
  !   real(8) :: pmatrix(5,5)
  !   logical,intent(in) :: inv
  !   real(8),intent(in) :: rho,u,v,w,t,ddi(3)
  !   !
  !   ! local data
  !   real(8) :: ke,ma2,css,cs2,b0(3),lxi(3),vlxi(3),cplus(3),cminu(3),  &
  !              b(3)
  !   real(8) :: var1,gamm1,rhi,h,cvlxi
  !   !
  !   gamm1=gamma-1.d0
  !   rhi  =1.d0/rho
  !   !
  !   ke=(u**2+v**2+w**2)
  !   css=sos(t)
  !   cs2=css*css
  !   ma2=ke/cs2
  !   !
  !   var1=1.d0/sqrt(ddi(1)*ddi(1)+ddi(2)*ddi(2)+ddi(3)*ddi(3))
  !   lxi(1)=ddi(1)*var1
  !   lxi(2)=ddi(2)*var1
  !   lxi(3)=ddi(3)*var1
  !   !
  !   vlxi(1)=lxi(3)*v-lxi(2)*w
  !   vlxi(2)=lxi(1)*w-lxi(3)*u
  !   vlxi(3)=lxi(2)*u-lxi(1)*v
  !   !
  !   pmatrix=0.d0
  !   !
  !   if(inv) then
  !     !
  !     b0(1)=(1.d0-0.5d0*gamm1*ma2)*lxi(1)-vlxi(1)*rhi
  !     b0(2)=(1.d0-0.5d0*gamm1*ma2)*lxi(2)-vlxi(2)*rhi
  !     b0(3)=(1.d0-0.5d0*gamm1*ma2)*lxi(3)-vlxi(3)*rhi
  !     !
  !     cplus(1)=(lxi(1)-gamm1/css*u)*rhi
  !     cplus(2)=(lxi(2)-gamm1/css*v)*rhi
  !     cplus(3)=(lxi(3)-gamm1/css*w)*rhi
  !     !
  !     cminu(1)=(-lxi(1)-gamm1/css*u)*rhi
  !     cminu(2)=(-lxi(2)-gamm1/css*v)*rhi
  !     cminu(3)=(-lxi(3)-gamm1/css*w)*rhi
  !     !
  !     pmatrix(1,1)= b0(1)
  !     pmatrix(1,2)= gamm1*u/cs2*lxi(1)
  !     pmatrix(1,3)= gamm1*v/cs2*lxi(1)+lxi(3)*rhi
  !     pmatrix(1,4)= gamm1*w/cs2*lxi(1)-lxi(2)*rhi
  !     pmatrix(1,5)=-gamm1/cs2*lxi(1)
  !     !
  !     pmatrix(2,1)= b0(2)
  !     pmatrix(2,2)= gamm1*u/cs2*lxi(2)-lxi(3)*rhi
  !     pmatrix(2,3)= gamm1*v/cs2*lxi(2)
  !     pmatrix(2,4)= gamm1*w/cs2*lxi(2)+lxi(1)*rhi
  !     pmatrix(2,5)=-gamm1/cs2*lxi(2)
  !     !
  !     pmatrix(3,1)= b0(3)
  !     pmatrix(3,2)= gamm1*u/cs2*lxi(3)+lxi(2)*rhi
  !     pmatrix(3,3)= gamm1*v/cs2*lxi(3)-lxi(1)*rhi
  !     pmatrix(3,4)= gamm1*w/cs2*lxi(3)
  !     pmatrix(3,5)=-gamm1/cs2*lxi(3)
  !     !
  !     pmatrix(4,1)= css*rhi*(0.5d0*gamm1*ma2-(u*lxi(1)+v*lxi(2)+w*lxi(3))/css)
  !     pmatrix(4,2)= cplus(1)
  !     pmatrix(4,3)= cplus(2)
  !     pmatrix(4,4)= cplus(3)
  !     pmatrix(4,5)= gamm1/css*rhi
  !     !
  !     pmatrix(5,1)= css*rhi*(0.5d0*gamm1*ma2+(u*lxi(1)+v*lxi(2)+w*lxi(3))/css)
  !     pmatrix(5,2)= cminu(1)
  !     pmatrix(5,3)= cminu(2)
  !     pmatrix(5,4)= cminu(3)
  !     pmatrix(5,5)= gamm1/css*rhi
  !     !
  !   else
  !     !
  !     pmatrix(1,1)=lxi(1)
  !     pmatrix(1,2)=lxi(2)
  !     pmatrix(1,3)=lxi(3)
  !     pmatrix(1,4)=0.5d0*rho/css
  !     pmatrix(1,5)=0.5d0*rho/css
  !     !
  !     pmatrix(2,1)=lxi(1)*u
  !     pmatrix(2,2)=lxi(2)*u-lxi(3)*rho
  !     pmatrix(2,3)=lxi(3)*u+lxi(2)*rho
  !     pmatrix(2,4)=0.5d0*rho/css*(u+lxi(1)*css)
  !     pmatrix(2,5)=0.5d0*rho/css*(u-lxi(1)*css)
  !     !
  !     pmatrix(3,1)=lxi(1)*v+lxi(3)*rho
  !     pmatrix(3,2)=lxi(2)*v
  !     pmatrix(3,3)=lxi(3)*v-lxi(1)*rho
  !     pmatrix(3,4)=0.5d0*rho/css*(v+lxi(2)*css)
  !     pmatrix(3,5)=0.5d0*rho/css*(v-lxi(2)*css)
  !     !
  !     pmatrix(4,1)=lxi(1)*w-lxi(2)*rho
  !     pmatrix(4,2)=lxi(2)*w+lxi(1)*rho
  !     pmatrix(4,3)=lxi(3)*w
  !     pmatrix(4,4)=0.5d0*rho/css*(w+lxi(3)*css)
  !     pmatrix(4,5)=0.5d0*rho/css*(w-lxi(3)*css)
  !     !
  !     b(1)=0.5d0*ke*lxi(1)+rho*vlxi(1)
  !     b(2)=0.5d0*ke*lxi(2)+rho*vlxi(2)
  !     b(3)=0.5d0*ke*lxi(3)+rho*vlxi(3)
  !     !
  !     h=0.5d0*ke+css*css/gamm1
  !     cvlxi=css*(lxi(1)*u+lxi(2)*v+lxi(3)*w)
  !     !
  !     pmatrix(5,1)=b(1)
  !     pmatrix(5,2)=b(2)
  !     pmatrix(5,3)=b(3)
  !     pmatrix(5,4)=0.5d0*rho/css*(h+cvlxi)
  !     pmatrix(5,5)=0.5d0*rho/css*(h-cvlxi)
  !     !
  !   endif
  !   !
  ! end function pmatrix2
  !
  ! subroutine outflow_nscbc(ndir)
  !   !
  !   use commarray, only : prs,vel,tmp,rho,spc,q,qrhs,dxi,jacob
  !   use fludyna,   only : thermal,fvar2q,q2fvar,sos
  !   use commfunc,  only : deriv
  !   !
  !   ! arguments
  !   integer,intent(in) :: ndir
  !   !
  !   ! local data
  !   integer :: i,j,k,l,jspec
  !   real(8) :: css,ri,uu,vv,ww,qq,gm
  !   real(8),allocatable :: qinf(:),vel_inf(:),spc_inf(:)
  !   real(8) :: jac(5,5),jacinv(5,5),el(5,5),er(5,5),ev(5),             &
  !              dwdxi(5),dwdxo(5),dwcdxi(5),dwcdxo(5),dwcdx(5),df(5)
  !   !
  !   if(ndir==2 .and. irk==irkm) then
  !     !
  !     i=im
  !     !
  !     allocate(qinf(numq),vel_inf(3),spc_inf(num_species))
  !     !
  !     vel_inf(1)=uinf
  !     vel_inf(2)=vinf
  !     vel_inf(3)=winf
  !     spc_inf(1)=0.d0
  !     !
  !     call fvar2q(      q=  qinf, density=roinf, velocity=vel_inf,     &
  !                                 pressure=pinf,  species=spc_inf      )
  !     !
  !     do k=0,km
  !     do j=0,jm
  !       !
  !       css=sos(tmp(i,j,k))
  !       !
  !       ri  =  1.d0/rho(i,j,k)
  !       uu  =  vel(i,j,k,1)
  !       vv  =  vel(i,j,k,2)
  !       ww  =  vel(i,j,k,3)
  !       qq  =  0.5d0 * (uu*uu  + vv*vv + ww*ww)
  !       !
  !       !   Jacobian of conservative/primitive transformation          
  !       !   (Eqn. (A.5) of Lodato et al, JCP 2008)
  !       jac(1,1)  =  1.d0
  !       jac(1,2)  =  0.d0
  !       jac(1,3)  =  0.d0
  !       jac(1,4)  =  0.d0
  !       jac(1,5)  =  0.d0
  !       jac(2,1)  =  uu
  !       jac(2,2)  =  rho(i,j,k)
  !       jac(2,3)  =  0.d0
  !       jac(2,4)  =  0.d0
  !       jac(2,5)  =  0.d0
  !       jac(3,1)  =  vv
  !       jac(3,2)  =  0.d0
  !       jac(3,3)  =  rho(i,j,k)
  !       jac(3,4)  =  0.d0
  !       jac(3,5)  =  0.d0
  !       jac(4,1)  =  ww
  !       jac(4,2)  =  0.d0
  !       jac(4,3)  =  0.d0
  !       jac(4,4)  =  rho(i,j,k)
  !       jac(4,5)  =  0.d0
  !       jac(5,1)  =  qq
  !       jac(5,2)  =  q(i,j,k,2)
  !       jac(5,3)  =  q(i,j,k,3)
  !       jac(5,4)  =  q(i,j,k,4)
  !       jac(5,5)  =  1.d0/(gamma-1.d0)
  !       !
  !       ! Jacobian of inverse conservative/primitive transformation 
  !       ! (Eqn. (A.5) of Lodato et al, JCP 2008)
  !       jacinv(1,1) =  1.d0
  !       jacinv(1,2) =  0.d0
  !       jacinv(1,3) =  0.d0
  !       jacinv(1,4) =  0.d0
  !       jacinv(1,5) =  0.d0
  !       jacinv(2,1) = -uu*ri
  !       jacinv(2,2) =  ri
  !       jacinv(2,3) =  0.d0
  !       jacinv(2,4) =  0.d0
  !       jacinv(2,5) =  0.d0
  !       jacinv(3,1) = -vv*ri
  !       jacinv(3,2) =  0.d0
  !       jacinv(3,3) =  ri
  !       jacinv(3,4) =  0.d0
  !       jacinv(3,5) =  0.d0
  !       jacinv(4,1) = -ww*ri
  !       jacinv(4,2) =  0.d0
  !       jacinv(4,3) =  0.d0
  !       jacinv(4,4) =  ri
  !       jacinv(4,5) =  0.d0
  !       jacinv(5,1) =  (gamma-1.d0)*qq
  !       jacinv(5,2) = -(gamma-1.d0)*uu
  !       jacinv(5,3) = -(gamma-1.d0)*vv
  !       jacinv(5,4) = -(gamma-1.d0)*ww
  !       jacinv(5,5) =  (gamma-1.d0)
  !       !
  !       ! left eigenvectors matrix (Eqn.d0 (A.12d0) of 
  !       ! Lodato et al, JCP 2008)
  !       el(1,1) =  0.d0
  !       el(1,2) = -rho(i,j,k)*css
  !       el(1,3) =  0.d0
  !       el(1,4) =  0.d0
  !       el(1,5) =  1.d0
  !       el(2,1) =  css*css
  !       el(2,2) =  0.d0
  !       el(2,3) =  0.d0
  !       el(2,4) =  0.d0
  !       el(2,5) = -1.d0
  !       el(3,1) =  0.d0
  !       el(3,2) =  0.d0
  !       el(3,3) =  1.d0
  !       el(3,4) =  0.d0
  !       el(3,5) =  0.d0
  !       el(4,1) =  0.d0
  !       el(4,2) =  0.d0
  !       el(4,3) =  0.d0
  !       el(4,4) =  1.d0
  !       el(4,5) =  0.d0
  !       el(5,1) =  0.d0
  !       el(5,2) =  rho(i,j,k)*css
  !       el(5,3) =  0.d0
  !       el(5,4) =  0.d0
  !       el(5,5) =  1.d0
  !       !
  !       ! left eigenvectors matrix (Eqn.d0 (A.11d0) of Lodato et al, JCP 2008)
  !       er(1,1) =  0.5d0/css/css
  !       er(2,1) = -0.5d0*ri/css
  !       er(3,1) =  0.d0
  !       er(4,1) =  0.d0
  !       er(5,1) =  0.5d0
  !       er(1,2) =  1.d0/css/css
  !       er(2,2) =  0.d0
  !       er(3,2) =  0.d0
  !       er(4,2) =  0.d0
  !       er(5,2) =  0.d0
  !       er(1,3) =  0.d0
  !       er(2,3) =  0.d0
  !       er(3,3) =  1.d0
  !       er(4,3) =  0.d0
  !       er(5,3) =  0.d0
  !       er(1,4) =  0.d0
  !       er(2,4) =  0.d0
  !       er(3,4) =  0.d0
  !       er(4,4) =  1.d0
  !       er(5,4) =  0.d0
  !       er(1,5) =  0.5d0/css/css
  !       er(2,5) =  0.5d0*ri/css
  !       er(3,5) =  0.d0
  !       er(4,5) =  0.d0
  !       er(5,5) =  0.5d0
  !       !
  !       !  Eigenvalues 
  !       ev(1)    =  uu-css
  !       ev(2)    =  uu
  !       ev(3)    =  uu
  !       ev(4)    =  uu
  !       ev(5)    =  uu+css
  !       !
  !       ! Derivatives of conservative variables
  !       ! Inner derivatives
  !       dwdxi(1) = -deriv(q(i,j,k,1),q(i-1,j,k,1),q(i-2,j,k,1))
  !       dwdxi(2) = -deriv(q(i,j,k,2),q(i-1,j,k,2),q(i-2,j,k,2))
  !       dwdxi(3) = -deriv(q(i,j,k,3),q(i-1,j,k,3),q(i-2,j,k,3))
  !       dwdxi(4) = -deriv(q(i,j,k,4),q(i-1,j,k,4),q(i-2,j,k,4))
  !       dwdxi(5) = -deriv(q(i,j,k,5),q(i-1,j,k,5),q(i-2,j,k,5))
  !       !
  !       ! Outer derivatives
  !       dwdxo(1) = -deriv(qinf(1),q(i,j,k,1))
  !       dwdxo(2) = -deriv(qinf(2),q(i,j,k,2))
  !       dwdxo(3) = -deriv(qinf(3),q(i,j,k,3))
  !       dwdxo(4) = -deriv(qinf(4),q(i,j,k,4))
  !       dwdxo(5) = -deriv(qinf(5),q(i,j,k,5))
  !       !
  !       !   Derivatives of characteristic variables
  !       dwcdxi = 0.d0
  !       dwcdxo = 0.d0
  !       !m=1
  !       !mm=1
  !       dwcdxi(1) = dwcdxi(1) +el(1,1)*jacinv(1,1)*dwdxi(1) !  inner
  !       dwcdxi(1) = dwcdxi(1) +el(1,1)*jacinv(1,2)*dwdxi(2) !  inner
  !       dwcdxi(1) = dwcdxi(1) +el(1,1)*jacinv(1,3)*dwdxi(3) !  inner
  !       dwcdxi(1) = dwcdxi(1) +el(1,1)*jacinv(1,4)*dwdxi(4) !  inner
  !       dwcdxi(1) = dwcdxi(1) +el(1,1)*jacinv(1,5)*dwdxi(5) !  inner
  !       !mm=2
  !       dwcdxi(1) =dwcdxi(1) +el(1,2)*jacinv(2,1)*dwdxi(1) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,2)*jacinv(2,2)*dwdxi(2) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,2)*jacinv(2,3)*dwdxi(3) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,2)*jacinv(2,4)*dwdxi(4) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,2)*jacinv(2,5)*dwdxi(5) !  inner
  !       !mm=3
  !       dwcdxi(1) =dwcdxi(1) +el(1,3)*jacinv(3,1)*dwdxi(1) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,3)*jacinv(3,2)*dwdxi(2) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,3)*jacinv(3,3)*dwdxi(3) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,3)*jacinv(3,4)*dwdxi(4) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,3)*jacinv(3,5)*dwdxi(5) !  inner
  !       !mm=4
  !       dwcdxi(1) =dwcdxi(1) +el(1,4)*jacinv(4,1)*dwdxi(1) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,4)*jacinv(4,2)*dwdxi(2) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,4)*jacinv(4,3)*dwdxi(3) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,4)*jacinv(4,4)*dwdxi(4) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,4)*jacinv(4,5)*dwdxi(5) !  inner
  !       !mm=5
  !       dwcdxi(1) =dwcdxi(1) +el(1,5)*jacinv(5,1)*dwdxi(1) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,5)*jacinv(5,2)*dwdxi(2) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,5)*jacinv(5,3)*dwdxi(3) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,5)*jacinv(5,4)*dwdxi(4) !  inner
  !       dwcdxi(1) =dwcdxi(1) +el(1,5)*jacinv(5,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxo(1) =dwcdxo(1) +el(1,5)*jacinv(5,1)*dwdxo(1) !  outer
  !       dwcdxo(1) =dwcdxo(1) +el(1,5)*jacinv(5,2)*dwdxo(2) !  outer
  !       dwcdxo(1) =dwcdxo(1) +el(1,5)*jacinv(5,3)*dwdxo(3) !  outer
  !       dwcdxo(1) =dwcdxo(1) +el(1,5)*jacinv(5,4)*dwdxo(4) !  outer
  !       dwcdxo(1) =dwcdxo(1) +el(1,5)*jacinv(5,5)*dwdxo(5) !  outer
  !       !
  !       !m=2
  !       !
  !       !mm=1
  !       dwcdxi(2) =dwcdxi(2) +el(2,1)*jacinv(1,1)*dwdxi(1) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,1)*jacinv(1,2)*dwdxi(2) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,1)*jacinv(1,3)*dwdxi(3) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,1)*jacinv(1,4)*dwdxi(4) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,1)*jacinv(1,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(2) =dwcdxi(2) +el(2,2)*jacinv(2,1)*dwdxi(1) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,2)*jacinv(2,2)*dwdxi(2) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,2)*jacinv(2,3)*dwdxi(3) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,2)*jacinv(2,4)*dwdxi(4) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,2)*jacinv(2,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(2) =dwcdxi(2) +el(2,3)*jacinv(3,1)*dwdxi(1) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,3)*jacinv(3,2)*dwdxi(2) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,3)*jacinv(3,3)*dwdxi(3) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,3)*jacinv(3,4)*dwdxi(4) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,3)*jacinv(3,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(2) =dwcdxi(2) +el(2,4)*jacinv(4,1)*dwdxi(1) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,4)*jacinv(4,2)*dwdxi(2) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,4)*jacinv(4,3)*dwdxi(3) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,4)*jacinv(4,4)*dwdxi(4) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,4)*jacinv(4,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(2) =dwcdxi(2) +el(2,5)*jacinv(5,1)*dwdxi(1) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,5)*jacinv(5,2)*dwdxi(2) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,5)*jacinv(5,3)*dwdxi(3) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,5)*jacinv(5,4)*dwdxi(4) !  inner
  !       dwcdxi(2) =dwcdxi(2) +el(2,5)*jacinv(5,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxo(2) =dwcdxo(2) +el(2,5)*jacinv(5,1)*dwdxo(1) !  outer
  !       dwcdxo(2) =dwcdxo(2) +el(2,5)*jacinv(5,2)*dwdxo(2) !  outer
  !       dwcdxo(2) =dwcdxo(2) +el(2,5)*jacinv(5,3)*dwdxo(3) !  outer
  !       dwcdxo(2) =dwcdxo(2) +el(2,5)*jacinv(5,4)*dwdxo(4) !  outer
  !       dwcdxo(2) =dwcdxo(2) +el(2,5)*jacinv(5,5)*dwdxo(5) !  outer
  !       !
  !       !m=3
  !       !
  !       !mm=1
  !       dwcdxi(3) =dwcdxi(3) +el(3,1)*jacinv(1,1)*dwdxi(1) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,1)*jacinv(1,2)*dwdxi(2) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,1)*jacinv(1,3)*dwdxi(3) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,1)*jacinv(1,4)*dwdxi(4) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,1)*jacinv(1,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(3) =dwcdxi(3) +el(3,2)*jacinv(2,1)*dwdxi(1) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,2)*jacinv(2,2)*dwdxi(2) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,2)*jacinv(2,3)*dwdxi(3) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,2)*jacinv(2,4)*dwdxi(4) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,2)*jacinv(2,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(3) =dwcdxi(3) +el(3,3)*jacinv(3,1)*dwdxi(1) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,3)*jacinv(3,2)*dwdxi(2) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,3)*jacinv(3,3)*dwdxi(3) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,3)*jacinv(3,4)*dwdxi(4) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,3)*jacinv(3,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(3) =dwcdxi(3) +el(3,4)*jacinv(4,1)*dwdxi(1) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,4)*jacinv(4,2)*dwdxi(2) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,4)*jacinv(4,3)*dwdxi(3) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,4)*jacinv(4,4)*dwdxi(4) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,4)*jacinv(4,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(3) =dwcdxi(3) +el(3,5)*jacinv(5,1)*dwdxi(1) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,5)*jacinv(5,2)*dwdxi(2) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,5)*jacinv(5,3)*dwdxi(3) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,5)*jacinv(5,4)*dwdxi(4) !  inner
  !       dwcdxi(3) =dwcdxi(3) +el(3,5)*jacinv(5,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxo(3) =dwcdxo(3) +el(3,5)*jacinv(5,1)*dwdxo(1) !  outer
  !       dwcdxo(3) =dwcdxo(3) +el(3,5)*jacinv(5,2)*dwdxo(2) !  outer
  !       dwcdxo(3) =dwcdxo(3) +el(3,5)*jacinv(5,3)*dwdxo(3) !  outer
  !       dwcdxo(3) =dwcdxo(3) +el(3,5)*jacinv(5,4)*dwdxo(4) !  outer
  !       dwcdxo(3) =dwcdxo(3) +el(3,5)*jacinv(5,5)*dwdxo(5) !  outer
  !       !
  !       !m=4
  !       !
  !       !mm=1
  !       dwcdxi(4) =dwcdxi(4) +el(4,1)*jacinv(1,1)*dwdxi(1) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,1)*jacinv(1,2)*dwdxi(2) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,1)*jacinv(1,3)*dwdxi(3) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,1)*jacinv(1,4)*dwdxi(4) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,1)*jacinv(1,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(4) =dwcdxi(4) +el(4,2)*jacinv(2,1)*dwdxi(1) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,2)*jacinv(2,2)*dwdxi(2) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,2)*jacinv(2,3)*dwdxi(3) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,2)*jacinv(2,4)*dwdxi(4) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,2)*jacinv(2,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(4) =dwcdxi(4) +el(4,3)*jacinv(3,1)*dwdxi(1) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,3)*jacinv(3,2)*dwdxi(2) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,3)*jacinv(3,3)*dwdxi(3) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,3)*jacinv(3,4)*dwdxi(4) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,3)*jacinv(3,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(4) =dwcdxi(4) +el(4,4)*jacinv(4,1)*dwdxi(1) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,4)*jacinv(4,2)*dwdxi(2) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,4)*jacinv(4,3)*dwdxi(3) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,4)*jacinv(4,4)*dwdxi(4) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,4)*jacinv(4,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(4) =dwcdxi(4) +el(4,5)*jacinv(5,1)*dwdxi(1) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,5)*jacinv(5,2)*dwdxi(2) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,5)*jacinv(5,3)*dwdxi(3) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,5)*jacinv(5,4)*dwdxi(4) !  inner
  !       dwcdxi(4) =dwcdxi(4) +el(4,5)*jacinv(5,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxo(4) =dwcdxo(4) +el(4,5)*jacinv(5,1)*dwdxo(1) !  outer
  !       dwcdxo(4) =dwcdxo(4) +el(4,5)*jacinv(5,2)*dwdxo(2) !  outer
  !       dwcdxo(4) =dwcdxo(4) +el(4,5)*jacinv(5,3)*dwdxo(3) !  outer
  !       dwcdxo(4) =dwcdxo(4) +el(4,5)*jacinv(5,4)*dwdxo(4) !  outer
  !       dwcdxo(4) =dwcdxo(4) +el(4,5)*jacinv(5,5)*dwdxo(5) !  outer
  !       !
  !       !m=5
  !       !
  !       !mm=1
  !       dwcdxi(5) =dwcdxi(5) +el(5,1)*jacinv(1,1)*dwdxi(1) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,1)*jacinv(1,2)*dwdxi(2) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,1)*jacinv(1,3)*dwdxi(3) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,1)*jacinv(1,4)*dwdxi(4) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,1)*jacinv(1,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(5) =dwcdxi(5) +el(5,2)*jacinv(2,1)*dwdxi(1) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,2)*jacinv(2,2)*dwdxi(2) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,2)*jacinv(2,3)*dwdxi(3) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,2)*jacinv(2,4)*dwdxi(4) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,2)*jacinv(2,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(5) =dwcdxi(5) +el(5,3)*jacinv(3,1)*dwdxi(1) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,3)*jacinv(3,2)*dwdxi(2) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,3)*jacinv(3,3)*dwdxi(3) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,3)*jacinv(3,4)*dwdxi(4) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,3)*jacinv(3,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(5) =dwcdxi(5) +el(5,4)*jacinv(4,1)*dwdxi(1) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,4)*jacinv(4,2)*dwdxi(2) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,4)*jacinv(4,3)*dwdxi(3) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,4)*jacinv(4,4)*dwdxi(4) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,4)*jacinv(4,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxi(5) =dwcdxi(5) +el(5,5)*jacinv(5,1)*dwdxi(1) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,5)*jacinv(5,2)*dwdxi(2) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,5)*jacinv(5,3)*dwdxi(3) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,5)*jacinv(5,4)*dwdxi(4) !  inner
  !       dwcdxi(5) =dwcdxi(5) +el(5,5)*jacinv(5,5)*dwdxi(5) !  inner
  !       !
  !       dwcdxo(5) =dwcdxo(5) +el(5,5)*jacinv(5,1)*dwdxo(1) !  outer
  !       dwcdxo(5) =dwcdxo(5) +el(5,5)*jacinv(5,2)*dwdxo(2) !  outer
  !       dwcdxo(5) =dwcdxo(5) +el(5,5)*jacinv(5,3)*dwdxo(3) !  outer
  !       dwcdxo(5) =dwcdxo(5) +el(5,5)*jacinv(5,4)*dwdxo(4) !  outer
  !       dwcdxo(5) =dwcdxo(5) +el(5,5)*jacinv(5,5)*dwdxo(5) !  outer
  !       !
  !       !   Enforce LODI relations
  !       !m=1
  !       if (ev(1)>0.d0) then
  !         ! Waves pointing out of the domain
  !         dwcdx(1) = dwcdxi(1)
  !       else
  !         ! Waves entering the domain
  !         dwcdx(1) = dwcdxo(1) ! n.r with or without relaxation
  !       endif
  !       !m=2
  !       if (ev(2)>0.d0) then
  !         ! Waves pointing out of the domain
  !         dwcdx(2) = dwcdxi(2)
  !       else
  !         ! Waves entering the domain
  !         dwcdx(2) = dwcdxo(2) ! n.r. with or without relaxation
  !       endif
  !       !m=3
  !       if (ev(3)>0.d0) then
  !         ! Waves pointing out of the domain
  !         dwcdx(3) = dwcdxi(3)
  !       else
  !         ! Waves entering the domain
  !         dwcdx(3) = dwcdxo(3) ! n.r with or without relaxation
  !       endif
  !       !m=4
  !       if (ev(4)>0.d0) then
  !         ! Waves pointing out of the domain
  !         dwcdx(4) = dwcdxi(4)
  !       else
  !         ! Waves entering the domain
  !         dwcdx(4) = dwcdxo(4) ! n.r with or without relaxation
  !       endif
  !       !m=5
  !       if (ev(5)>0.d0) then
  !         ! Waves pointing out of the domain
  !         dwcdx(5) = dwcdxi(5)
  !       else
  !         ! Waves entering the domain
  !         dwcdx(5) = dwcdxo(5) ! n.r with or without relaxation
  !       endif
  !       !
  !       !   Amplitude of characteristic waves
  !       dwcdx = dwcdx * ev
  !       !
  !       !  Return to conservative variables 
  !       df=0.d0
  !       !
  !       !mm=1
  !       df(1) = df(1) + jac(1,1)*er(1,1)*dwcdx(1)
  !       df(1) = df(1) + jac(1,1)*er(1,2)*dwcdx(2)
  !       df(1) = df(1) + jac(1,1)*er(1,3)*dwcdx(3)
  !       df(1) = df(1) + jac(1,1)*er(1,4)*dwcdx(4)
  !       df(1) = df(1) + jac(1,1)*er(1,5)*dwcdx(5)
  !       df(1) = df(1) + jac(1,2)*er(2,1)*dwcdx(1)
  !       df(1) = df(1) + jac(1,2)*er(2,2)*dwcdx(2)
  !       df(1) = df(1) + jac(1,2)*er(2,3)*dwcdx(3)
  !       df(1) = df(1) + jac(1,2)*er(2,4)*dwcdx(4)
  !       df(1) = df(1) + jac(1,2)*er(2,5)*dwcdx(5)
  !       df(1) = df(1) + jac(1,3)*er(3,1)*dwcdx(1)
  !       df(1) = df(1) + jac(1,3)*er(3,2)*dwcdx(2)
  !       df(1) = df(1) + jac(1,3)*er(3,3)*dwcdx(3)
  !       df(1) = df(1) + jac(1,3)*er(3,4)*dwcdx(4)
  !       df(1) = df(1) + jac(1,3)*er(3,5)*dwcdx(5)
  !       df(1) = df(1) + jac(1,4)*er(4,1)*dwcdx(1)
  !       df(1) = df(1) + jac(1,4)*er(4,2)*dwcdx(2)
  !       df(1) = df(1) + jac(1,4)*er(4,3)*dwcdx(3)
  !       df(1) = df(1) + jac(1,4)*er(4,4)*dwcdx(4)
  !       df(1) = df(1) + jac(1,4)*er(4,5)*dwcdx(5)
  !       df(1) = df(1) + jac(1,5)*er(5,1)*dwcdx(1)
  !       df(1) = df(1) + jac(1,5)*er(5,2)*dwcdx(2)
  !       df(1) = df(1) + jac(1,5)*er(5,3)*dwcdx(3)
  !       df(1) = df(1) + jac(1,5)*er(5,4)*dwcdx(4)
  !       df(1) = df(1) + jac(1,5)*er(5,5)*dwcdx(5)
  !       !
  !       df(2) = df(2) + jac(2,1)*er(1,1)*dwcdx(1)
  !       df(2) = df(2) + jac(2,1)*er(1,2)*dwcdx(2)
  !       df(2) = df(2) + jac(2,1)*er(1,3)*dwcdx(3)
  !       df(2) = df(2) + jac(2,1)*er(1,4)*dwcdx(4)
  !       df(2) = df(2) + jac(2,1)*er(1,5)*dwcdx(5)
  !       df(2) = df(2) + jac(2,2)*er(2,1)*dwcdx(1)
  !       df(2) = df(2) + jac(2,2)*er(2,2)*dwcdx(2)
  !       df(2) = df(2) + jac(2,2)*er(2,3)*dwcdx(3)
  !       df(2) = df(2) + jac(2,2)*er(2,4)*dwcdx(4)
  !       df(2) = df(2) + jac(2,2)*er(2,5)*dwcdx(5)
  !       df(2) = df(2) + jac(2,3)*er(3,1)*dwcdx(1)
  !       df(2) = df(2) + jac(2,3)*er(3,2)*dwcdx(2)
  !       df(2) = df(2) + jac(2,3)*er(3,3)*dwcdx(3)
  !       df(2) = df(2) + jac(2,3)*er(3,4)*dwcdx(4)
  !       df(2) = df(2) + jac(2,3)*er(3,5)*dwcdx(5)
  !       df(2) = df(2) + jac(2,4)*er(4,1)*dwcdx(1)
  !       df(2) = df(2) + jac(2,4)*er(4,2)*dwcdx(2)
  !       df(2) = df(2) + jac(2,4)*er(4,3)*dwcdx(3)
  !       df(2) = df(2) + jac(2,4)*er(4,4)*dwcdx(4)
  !       df(2) = df(2) + jac(2,4)*er(4,5)*dwcdx(5)
  !       df(2) = df(2) + jac(2,5)*er(5,1)*dwcdx(1)
  !       df(2) = df(2) + jac(2,5)*er(5,2)*dwcdx(2)
  !       df(2) = df(2) + jac(2,5)*er(5,3)*dwcdx(3)
  !       df(2) = df(2) + jac(2,5)*er(5,4)*dwcdx(4)
  !       df(2) = df(2) + jac(2,5)*er(5,5)*dwcdx(5)

  !       df(3) = df(3) + jac(3,1)*er(1,1)*dwcdx(1)
  !       df(3) = df(3) + jac(3,1)*er(1,2)*dwcdx(2)
  !       df(3) = df(3) + jac(3,1)*er(1,3)*dwcdx(3)
  !       df(3) = df(3) + jac(3,1)*er(1,4)*dwcdx(4)
  !       df(3) = df(3) + jac(3,1)*er(1,5)*dwcdx(5)
  !       df(3) = df(3) + jac(3,2)*er(2,1)*dwcdx(1)
  !       df(3) = df(3) + jac(3,2)*er(2,2)*dwcdx(2)
  !       df(3) = df(3) + jac(3,2)*er(2,3)*dwcdx(3)
  !       df(3) = df(3) + jac(3,2)*er(2,4)*dwcdx(4)
  !       df(3) = df(3) + jac(3,2)*er(2,5)*dwcdx(5)
  !       df(3) = df(3) + jac(3,3)*er(3,1)*dwcdx(1)
  !       df(3) = df(3) + jac(3,3)*er(3,2)*dwcdx(2)
  !       df(3) = df(3) + jac(3,3)*er(3,3)*dwcdx(3)
  !       df(3) = df(3) + jac(3,3)*er(3,4)*dwcdx(4)
  !       df(3) = df(3) + jac(3,3)*er(3,5)*dwcdx(5)
  !       df(3) = df(3) + jac(3,4)*er(4,1)*dwcdx(1)
  !       df(3) = df(3) + jac(3,4)*er(4,2)*dwcdx(2)
  !       df(3) = df(3) + jac(3,4)*er(4,3)*dwcdx(3)
  !       df(3) = df(3) + jac(3,4)*er(4,4)*dwcdx(4)
  !       df(3) = df(3) + jac(3,4)*er(4,5)*dwcdx(5)
  !       df(3) = df(3) + jac(3,5)*er(5,1)*dwcdx(1)
  !       df(3) = df(3) + jac(3,5)*er(5,2)*dwcdx(2)
  !       df(3) = df(3) + jac(3,5)*er(5,3)*dwcdx(3)
  !       df(3) = df(3) + jac(3,5)*er(5,4)*dwcdx(4)
  !       df(3) = df(3) + jac(3,5)*er(5,5)*dwcdx(5)
  !       !
  !       df(4) = df(4) + jac(4,1)*er(1,1)*dwcdx(1)
  !       df(4) = df(4) + jac(4,1)*er(1,2)*dwcdx(2)
  !       df(4) = df(4) + jac(4,1)*er(1,3)*dwcdx(3)
  !       df(4) = df(4) + jac(4,1)*er(1,4)*dwcdx(4)
  !       df(4) = df(4) + jac(4,1)*er(1,5)*dwcdx(5)
  !       df(4) = df(4) + jac(4,2)*er(2,1)*dwcdx(1)
  !       df(4) = df(4) + jac(4,2)*er(2,2)*dwcdx(2)
  !       df(4) = df(4) + jac(4,2)*er(2,3)*dwcdx(3)
  !       df(4) = df(4) + jac(4,2)*er(2,4)*dwcdx(4)
  !       df(4) = df(4) + jac(4,2)*er(2,5)*dwcdx(5)
  !       df(4) = df(4) + jac(4,3)*er(3,1)*dwcdx(1)
  !       df(4) = df(4) + jac(4,3)*er(3,2)*dwcdx(2)
  !       df(4) = df(4) + jac(4,3)*er(3,3)*dwcdx(3)
  !       df(4) = df(4) + jac(4,3)*er(3,4)*dwcdx(4)
  !       df(4) = df(4) + jac(4,3)*er(3,5)*dwcdx(5)
  !       df(4) = df(4) + jac(4,4)*er(4,1)*dwcdx(1)
  !       df(4) = df(4) + jac(4,4)*er(4,2)*dwcdx(2)
  !       df(4) = df(4) + jac(4,4)*er(4,3)*dwcdx(3)
  !       df(4) = df(4) + jac(4,4)*er(4,4)*dwcdx(4)
  !       df(4) = df(4) + jac(4,4)*er(4,5)*dwcdx(5)
  !       df(4) = df(4) + jac(4,5)*er(5,1)*dwcdx(1)
  !       df(4) = df(4) + jac(4,5)*er(5,2)*dwcdx(2)
  !       df(4) = df(4) + jac(4,5)*er(5,3)*dwcdx(3)
  !       df(4) = df(4) + jac(4,5)*er(5,4)*dwcdx(4)
  !       df(4) = df(4) + jac(4,5)*er(5,5)*dwcdx(5)
  !       !
  !       df(5) = df(5) + jac(5,1)*er(1,1)*dwcdx(1)
  !       df(5) = df(5) + jac(5,1)*er(1,2)*dwcdx(2)
  !       df(5) = df(5) + jac(5,1)*er(1,3)*dwcdx(3)
  !       df(5) = df(5) + jac(5,1)*er(1,4)*dwcdx(4)
  !       df(5) = df(5) + jac(5,1)*er(1,5)*dwcdx(5)
  !       df(5) = df(5) + jac(5,2)*er(2,1)*dwcdx(1)
  !       df(5) = df(5) + jac(5,2)*er(2,2)*dwcdx(2)
  !       df(5) = df(5) + jac(5,2)*er(2,3)*dwcdx(3)
  !       df(5) = df(5) + jac(5,2)*er(2,4)*dwcdx(4)
  !       df(5) = df(5) + jac(5,2)*er(2,5)*dwcdx(5)
  !       df(5) = df(5) + jac(5,3)*er(3,1)*dwcdx(1)
  !       df(5) = df(5) + jac(5,3)*er(3,2)*dwcdx(2)
  !       df(5) = df(5) + jac(5,3)*er(3,3)*dwcdx(3)
  !       df(5) = df(5) + jac(5,3)*er(3,4)*dwcdx(4)
  !       df(5) = df(5) + jac(5,3)*er(3,5)*dwcdx(5)
  !       df(5) = df(5) + jac(5,4)*er(4,1)*dwcdx(1)
  !       df(5) = df(5) + jac(5,4)*er(4,2)*dwcdx(2)
  !       df(5) = df(5) + jac(5,4)*er(4,3)*dwcdx(3)
  !       df(5) = df(5) + jac(5,4)*er(4,4)*dwcdx(4)
  !       df(5) = df(5) + jac(5,5)*er(5,1)*dwcdx(1)
  !       df(5) = df(5) + jac(5,5)*er(5,2)*dwcdx(2)
  !       df(5) = df(5) + jac(5,5)*er(5,3)*dwcdx(3)
  !       df(5) = df(5) + jac(5,5)*er(5,4)*dwcdx(4)
  !       df(5) = df(5) + jac(5,5)*er(5,5)*dwcdx(5)
  !       !
  !       qrhs(i,j,k,1) = df(1)*dxi(i,j,k,1,1)/jacob(i,j,k)
  !       qrhs(i,j,k,2) = df(2)*dxi(i,j,k,1,1)/jacob(i,j,k)
  !       qrhs(i,j,k,3) = df(3)*dxi(i,j,k,1,1)/jacob(i,j,k)
  !       qrhs(i,j,k,4) = df(4)*dxi(i,j,k,1,1)/jacob(i,j,k)
  !       qrhs(i,j,k,5) = df(5)*dxi(i,j,k,1,1)/jacob(i,j,k)
  !       !
  !     enddo
  !     enddo
  !     !
  !   endif
  !   !
  ! end subroutine outflow_nscbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine outflow_nscbc.                          |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply nonslip bc.                           |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine noslip(ndir,tw,supplied_velocity,outlet_only)
    !
    use commvar,   only : Reynolds,turbmode,nondimen,spcinf
    use commarray, only : tke,omg
    use fludyna,   only : thermal,fvar2q,miucal
    use commfunc,  only : dis2point2
    use tecio
    !
    ! arguments
    integer,intent(in) :: ndir
    real(real_kind),intent(in) :: tw
    real(real_kind),intent(in),optional :: supplied_velocity(0:im,0:km)
    logical,intent(in),optional :: outlet_only
    !
    ! local data
    integer :: i,j,k,jspec,first_i
    real(real_kind) :: pe,te,ue,delta_d1,miu,beta1
    real(real_kind) :: vwall(0:im,0:km)
    real(real_kind) :: xtran
    !
    beta1=0.075e0_real_kind
    if(high_order_wall_enabled.and.(ndir==2*high_order_wall_axis-1.or.ndir==2*high_order_wall_axis)) then
      call apply_high_order_wall_state(ndir)
      return
    endif
    !
    if(ndir==1) then

      if(irk==0) then
        !
        i=0
        do k=0,km
        do j=0,jm
          pe=num1d3*(4.e0_real_kind*prs(i+1,j,k)-prs(i+2,j,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =tw
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i+1,j,k,1)-spc(i+2,j,k,1))
          endif
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
        enddo
        enddo
        !
      endif

    elseif(ndir==2) then

      if(irk==irkm) then
        !
        i=im
        do k=0,km
        do j=0,jm
          pe=num1d3*(4.e0_real_kind*prs(i-1,j,k)-prs(i-2,j,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =tw
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i-1,j,k,1)-spc(i-2,j,k,1))
          endif
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
        enddo
        enddo
        !
      endif
      
    elseif(ndir==3) then
      !
      if(jrk==0) then
        first_i=0
        if(present(outlet_only)) then
          if(outlet_only) then
            if(irk/=irkm) return
            first_i=im
          endif
        endif
        !
        call configure_wall_blowing
        if(present(supplied_velocity)) then
          vwall=supplied_velocity
        elseif(ndims==3 .and. abs(wall_blowing_amplitude)>1.e-10_real_kind) then
          vwall=wall_blowing_velocity()
        else
          vwall=0.e0_real_kind
        endif

        j=0
        
        xtran=1.e0_real_kind

        do k=0,km
        do i=first_i,im
          !
          if(high_order_boundary_enabled) then
            pe=boundary_neumann7(prs(i,1:7,k),0.e0_real_kind)
          else
            pe=num1d3*(4.e0_real_kind*prs(i,1,k)-prs(i,2,k))
          endif
          !
          ! if(x(i,j,k,1)<=0.d0) then
          !   vel(i,j,k,1)=num1d3*(4.d0*vel(i,1,k,1)-vel(i,2,k,1))
          !   tmp(i,j,k)  =num1d3*(4.d0*tmp(i,1,k)-tmp(i,2,k))
          ! elseif(x(i,j,k,1)<=xtran) then
          !   ue=num1d3*(4.d0*vel(i,1,k,1)-vel(i,2,k,1))
          !   te=num1d3*(4.d0*tmp(i,1,k)-tmp(i,2,k))

          !   vel(i,j,k,1)=0.5d0*(cos(x(i,j,k,1)/xtran*pi)+1.d0)*ue
          !   tmp(i,j,k)  =0.5d0*(cos(x(i,j,k,1)/xtran*pi)+1.d0)*(te-tw)+tw

          ! else
          vel(i,j,k,1)=vwall(i,k)*bnorm_j0(i,k,1)
          tmp(i,j,k)  =tw
          ! endif

          vel(i,j,k,2)=vwall(i,k)*bnorm_j0(i,k,2)
          vel(i,j,k,3)=vwall(i,k)*bnorm_j0(i,k,3)
          prs(i,j,k)  =pe

          do jspec=1,num_species
            spc(i,j,k,jspec)=num1d3*(4.e0_real_kind*spc(i,1,k,jspec)-spc(i,2,k,jspec))
          enddo
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j+1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==4) then
      !
      if(jrk==jrkm) then
        !
        j=jm
        do k=0,km
        do i=0,im
          pe=num1d3*(4.e0_real_kind*prs(i,j-1,k)-prs(i,j-2,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =tw
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i,j-1,k,1)-spc(i,j-2,k,1))
          endif
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j-1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==5) then
      !
      if(krk==0) then

        k=0
        
        xtran=1.e0_real_kind

        do j=0,jm
        do i=0,im
          !
          pe=num1d3*(4.e0_real_kind*prs(i,j,k+1)-prs(i,j,k+2))

          vel(i,j,k,:)=0.e0_real_kind
          tmp(i,j,k)  =tw
          prs(i,j,k)  =pe

          do jspec=1,num_species
            spc(i,j,k,jspec)=num1d3*(4.e0_real_kind*spc(i,j,k+1,jspec)-spc(i,j,k+2,jspec))
          enddo
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==6) then
      !
      if(krk==krkm) then
        !
        k=km
        do j=0,jm
        do i=0,im
          pe=num1d3*(4.e0_real_kind*prs(i,j,k-1)-prs(i,j,k-2))
          !
          vel(i,j,k,:)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =tw
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i,j,k-1,1)-spc(i,j,k-2,1))
          endif
          !
          if(nondimen) then
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                      velocity=vel(i,j,k,:),                            &
                      pressure=prs(i,j,k),                              &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    else
      print*,' !! ndir',ndir
      stop ' !! ndir not defined @ noslip'
    endif
    !
  end subroutine noslip

  !+-------------------------------------------------------------------+
  !| Subroutine: noslip_adibatic                                       |
  !|                                                                   |
  !| Purpose:                                                          |
  !|   Applies no-slip adiabatic wall boundary conditions along        |
  !|   a given normal direction (ndir). Supports optional wall         |
  !|   blowing/suction from input file and includes k-omega turbulence |
  !|   model variable initialization if enabled.                       |
  !|                                                                   |
  !| Input:                                                            |
  !|   ndir : integer, direction index (1=Xmin, 2=Xmax, 3=Ymin, 4=Ymax)|
  !|                                                                   |
  !| Author: Fang Jian                                                 |
  !|-------------------------------------------------------------------+
  subroutine noslip_adibatic(ndir)
    !
    use commvar,   only : Reynolds,turbmode,nondimen,spcinf
    use commarray, only : tke,omg
    use fludyna,   only : thermal,fvar2q,miucal
    use commfunc,  only : dis2point2
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,jspec
    real(real_kind) :: pe,te,delta_d1,miu,beta1
    real(real_kind) :: vwall(0:im,0:km)
    !
    beta1=0.075e0_real_kind

    if(high_order_wall_enabled.and.(ndir==2*high_order_wall_axis-1.or.ndir==2*high_order_wall_axis)) then
      call apply_high_order_wall_state(ndir)
      return
    endif

    call configure_wall_blowing
    if(ndims==3 .and. abs(wall_blowing_amplitude)>1.e-10_real_kind) then
      vwall=wall_blowing_velocity()
    else
      vwall=0.e0_real_kind
    endif

    !---------------------------------------------------------------
    ! Apply no-slip adiabatic conditions
    !---------------------------------------------------------------
    if(ndir==1) then
      ! Xmin
      !
      if(irk==0) then
        !
        i=0
        do k=0,km
        do j=0,jm
          pe=num1d3*(4.e0_real_kind*prs(i+1,j,k)-prs(i+2,j,k))
          te=num1d3*(4.e0_real_kind*tmp(i+1,j,k)-tmp(i+2,j,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i+1,j,k,1)-spc(i+2,j,k,1))
          endif
          !
          if(nondimen) then 
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        pressure=prs(i,j,k),                             &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif

        enddo
        enddo
        !
      endif

    elseif(ndir==2) then
      !
      if(irk==irkm) then
        !
        i=im

        do k=0,km
        do j=0,jm
          pe=num1d3*(4.e0_real_kind*prs(i-1,j,k)-prs(i-2,j,k))
          te=num1d3*(4.e0_real_kind*tmp(i-1,j,k)-tmp(i-2,j,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i-1,j,k,1)-spc(i-2,j,k,1))
          endif
          !
          if(nondimen) then 
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        pressure=prs(i,j,k),                             &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          
        enddo
        enddo
        !
      endif

    elseif(ndir==3) then
      !
      if(jrk==0) then
        !
        
        !
        j=0
        !
        do k=0,km
        do i=0,im
          !
          pe=num1d3*(4.e0_real_kind*prs(i,1,k)-prs(i,2,k))
          te=num1d3*(4.e0_real_kind*tmp(i,1,k)-tmp(i,2,k))
          !
          vel(i,j,k,1)=vwall(i,k)*bnorm_j0(i,k,1)
          vel(i,j,k,2)=vwall(i,k)*bnorm_j0(i,k,2)
          vel(i,j,k,3)=vwall(i,k)*bnorm_j0(i,k,3)
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          !
          do jspec=1,num_species
            spc(i,j,k,jspec)=num1d3*(4.e0_real_kind*spc(i,1,k,jspec)-spc(i,2,k,jspec))
          enddo
          !
          if(nondimen) then 
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        pressure=prs(i,j,k),                             &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j+1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==4) then
      !
      if(jrk==jrkm) then
        !
        j=jm
        do k=0,km
        do i=0,im
          pe=num1d3*(4.e0_real_kind*prs(i,j-1,k)-prs(i,j-2,k))
          te=num1d3*(4.e0_real_kind*tmp(i,j-1,k)-tmp(i,j-2,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i,j-1,k,1)-spc(i,j-2,k,1))
          endif
          !
          if(nondimen) then 
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        pressure=prs(i,j,k),                             &
                        species=spc(i,j,k,:)                             )
            !
          else
            !
            rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k),species=spc(i,j,k,:))
            !
            call fvar2q(      q=  q(i,j,k,:),                            &
                        density=rho(i,j,k),                              &
                        velocity=vel(i,j,k,:),                           &
                        temperature=tmp(i,j,k),                          &
                        species=spc(i,j,k,:)                             )
            !
          endif
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j-1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    else
      stop ' !! ndir not defined @ noslip'
    endif
    !
  end subroutine noslip_adibatic
  !
  subroutine slipisotwall(ndir,tw)
    !
    use commvar,   only : Reynolds,turbmode
    use commarray, only : tke,omg
    use fludyna,   only : thermal,fvar2q,miucal
    use commfunc,  only : dis2point2
    !
    ! arguments
    integer,intent(in) :: ndir
    real(real_kind),intent(in) :: tw
    !
    ! local data
    integer :: i,j,k,jspec
    real(real_kind) :: pe,ue,ve,we,vnormal,te,delta_d1,miu,beta1
    real(real_kind) :: vwall(0:im,0:km)
    !
    beta1=0.075e0_real_kind
    !
    if(ndir==3) then
      !
      if(jrk==0) then
        !
        call configure_wall_blowing
        if(ndims==3 .and. abs(wall_blowing_amplitude)>1.e-10_real_kind) then
          vwall=wall_blowing_velocity()
        else
          vwall=0.e0_real_kind
        endif
        !
        j=0
        !
        do k=0,km
        do i=0,im
          !
          pe=num1d3*(4.e0_real_kind*prs(i,1,k)-prs(i,2,k))
          !
          if(x(i,j,k,1)<=xslip) then
            ue=num1d3*(4.e0_real_kind*vel(i,1,k,1)-vel(i,2,k,1))
            ve=num1d3*(4.e0_real_kind*vel(i,1,k,2)-vel(i,2,k,2))
            we=num1d3*(4.e0_real_kind*vel(i,1,k,3)-vel(i,2,k,3))
            te=num1d3*(4.e0_real_kind*tmp(i,1,k)-tmp(i,2,k))
            vnormal=ue*bnorm_j0(i,k,1)+ve*bnorm_j0(i,k,2)+            &
                    we*bnorm_j0(i,k,3)
            !
            vel(i,j,k,1)=ue-vnormal*bnorm_j0(i,k,1)
            vel(i,j,k,2)=ve-vnormal*bnorm_j0(i,k,2)
            vel(i,j,k,3)=we-vnormal*bnorm_j0(i,k,3)
            tmp(i,j,k)  =te
            !
          else
            !
            vel(i,j,k,1)=vwall(i,k)*bnorm_j0(i,k,1)
            vel(i,j,k,2)=vwall(i,k)*bnorm_j0(i,k,2)
            vel(i,j,k,3)=vwall(i,k)*bnorm_j0(i,k,3)
            tmp(i,j,k)  =tw
            !
          endif
          !
          !
          prs(i,j,k)  =pe
          !
          do jspec=1,num_species
            spc(i,j,k,jspec)=num1d3*(4.e0_real_kind*spc(i,1,k,jspec)-spc(i,2,k,jspec))
          enddo
          !
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),                            &
                      density=rho(i,j,k),                              &
                     velocity=vel(i,j,k,:),                            &
                     pressure=prs(i,j,k),                              &
                      species=spc(i,j,k,:)                             )
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j+1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
            !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==4) then
      !
      if(jrk==jrkm) then
        !
        j=jm
        do k=0,km
        do i=0,im
          pe=num1d3*(4.e0_real_kind*prs(i,j-1,k)-prs(i,j-2,k))
          !
          vel(i,j,k,1)=0.e0_real_kind
          vel(i,j,k,2)=0.e0_real_kind
          vel(i,j,k,3)=0.e0_real_kind
          prs(i,j,k)  =pe
          tmp(i,j,k)  =tw
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i,j-1,k,1)-spc(i,j-2,k,1))
          endif
          !
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),                            &
                      density=rho(i,j,k),                              &
                     velocity=vel(i,j,k,:),                            &
                     pressure=prs(i,j,k),                              &
                      species=spc(i,j,k,:)                             )
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j-1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    else
      stop ' !! ndir not defined @ noslip'
    endif
    !
  end subroutine slipisotwall
  !
  subroutine slipadibwall(ndir)
    !
    use commvar,   only : Reynolds,turbmode
    use commarray, only : tke,omg
    use fludyna,   only : thermal,fvar2q,miucal
    use commfunc,  only : dis2point2
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k,jspec
    real(real_kind) :: pe,ue,ve,we,vnormal,te,delta_d1,miu,beta1
    real(real_kind) :: vwall(0:im,0:km)
    !
    beta1=0.075e0_real_kind
    if(high_order_slip_wall_enabled.and.(ndir==3.or.ndir==4)) then
      call apply_high_order_wall_state(ndir)
      return
    endif
    !
    if(ndir==3) then
      !
      if(jrk==0) then
        !
        call configure_wall_blowing
        if(ndims==3 .and. abs(wall_blowing_amplitude)>1.e-10_real_kind) then
          vwall=wall_blowing_velocity()
        else
          vwall=0.e0_real_kind
        endif
        !
        j=0
        !
        do k=0,km
        do i=0,im
          !
          pe=num1d3*(4.e0_real_kind*prs(i,1,k)-prs(i,2,k))
          te=num1d3*(4.e0_real_kind*tmp(i,1,k)-tmp(i,2,k))
          !
          ! if(x(i,j,k,1)<=xslip) then
          !   ue=num1d3*(4.d0*vel(i,1,k,1)-vel(i,2,k,1))
          !   !
          !   vel(i,j,k,1)=ue
          !   vel(i,j,k,2)=0.d0
          !   !
          ! else
          !   !
          !   vel(i,j,k,1)=0.d0
          !   vel(i,j,k,2)=0.d0
          !   !
          ! endif
          !
          ue=num1d3*(4.e0_real_kind*vel(i,1,k,1)-vel(i,2,k,1))
          ve=num1d3*(4.e0_real_kind*vel(i,1,k,2)-vel(i,2,k,2))
          we=num1d3*(4.e0_real_kind*vel(i,1,k,3)-vel(i,2,k,3))
          if(high_order_boundary_enabled) then
            pe=boundary_neumann7(prs(i,1:7,k),0.e0_real_kind)
            te=boundary_neumann7(tmp(i,1:7,k),0.e0_real_kind)
            ue=boundary_neumann7(vel(i,1:7,k,1),0.e0_real_kind)
            ve=boundary_neumann7(vel(i,1:7,k,2),0.e0_real_kind)
            we=boundary_neumann7(vel(i,1:7,k,3),0.e0_real_kind)
          endif
          vnormal=ue*bnorm_j0(i,k,1)+ve*bnorm_j0(i,k,2)+              &
                  we*bnorm_j0(i,k,3)
          vel(i,j,k,1)=ue-vnormal*bnorm_j0(i,k,1)+                    &
                       vwall(i,k)*bnorm_j0(i,k,1)
          vel(i,j,k,2)=ve-vnormal*bnorm_j0(i,k,2)+                    &
                       vwall(i,k)*bnorm_j0(i,k,2)
          vel(i,j,k,3)=we-vnormal*bnorm_j0(i,k,3)+                    &
                       vwall(i,k)*bnorm_j0(i,k,3)
          tmp(i,j,k)  =te
          prs(i,j,k)  =pe
          !
          do jspec=1,num_species
            spc(i,j,k,jspec)=num1d3*(4.e0_real_kind*spc(i,1,k,jspec)-spc(i,2,k,jspec))
          enddo
          !
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),                            &
                      density=rho(i,j,k),                              &
                     velocity=vel(i,j,k,:),                            &
                     pressure=prs(i,j,k),                              &
                      species=spc(i,j,k,:)                             )
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j+1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
            !
        enddo
        enddo
        !
      endif
      !
    elseif(ndir==4) then
      !
      if(jrk==jrkm) then
        !
        j=jm
        !
        do k=0,km
        do i=0,im
          pe=num1d3*(4.e0_real_kind*prs(i,j-1,k)-prs(i,j-2,k))
          te=num1d3*(4.e0_real_kind*tmp(i,j-1,k)-tmp(i,j-2,k))
          !
          ue=num1d3*(4.e0_real_kind*vel(i,j-1,k,1)-vel(i,j-2,k,1))
          ve=num1d3*(4.e0_real_kind*vel(i,j-1,k,2)-vel(i,j-2,k,2))
          we=num1d3*(4.e0_real_kind*vel(i,j-1,k,3)-vel(i,j-2,k,3))
          vnormal=ue*bnorm_jm(i,k,1)+ve*bnorm_jm(i,k,2)+              &
                  we*bnorm_jm(i,k,3)
          !
          vel(i,j,k,1)=ue-vnormal*bnorm_jm(i,k,1)
          vel(i,j,k,2)=ve-vnormal*bnorm_jm(i,k,2)
          vel(i,j,k,3)=we-vnormal*bnorm_jm(i,k,3)
          prs(i,j,k)  =pe
          tmp(i,j,k)  =te
          !
          if(num_species>0) then
            spc(i,j,k,1)=num1d3*(4.e0_real_kind*spc(i,j-1,k,1)-spc(i,j-2,k,1))
          endif
          !
          rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
          !
          call fvar2q(      q=  q(i,j,k,:),                            &
                      density=rho(i,j,k),                              &
                     velocity=vel(i,j,k,:),                            &
                     pressure=prs(i,j,k),                              &
                      species=spc(i,j,k,:)                             )
          !
          if(trim(turbmode)=='k-omega') then
            tke(i,j,k)=0.e0_real_kind
            !
            delta_d1=dis2point2(x(i,j,k,:),x(i,j-1,k,:))
            miu=miucal(tmp(i,j,k))/Reynolds
            omg(i,j,k)=50.e0_real_kind*miu/rho(i,j,k)/beta1/delta_d1
            !
            q(i,j,k,5+num_species+1)=tke(i,j,k)*rho(i,j,k)
            q(i,j,k,5+num_species+2)=omg(i,j,k)*rho(i,j,k)
            !
          endif
          !
        enddo
        enddo
        !
      endif
      !
    else
      stop ' !! ndir not defined @ noslip'
    endif
    !
  end subroutine slipadibwall
  !+-------------------------------------------------------------------+
  !| The end of the subroutine noslip.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This function is to get wall normall blowing and suction velocity.|
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 27-09-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  function wall_blowing_velocity() result(vwall)
    use wall_blowing_random, only: sample_legacy_wall_velocity
    implicit none
    real(real_kind) :: vwall(0:im,0:km)

    if(wall_blowing_legacy_random) then
      vwall=0.e0_real_kind
      if(ndims==3 .and. wall_blowing_amplitude>1.e-10_real_kind) &
        call sample_legacy_wall_velocity(mpirank,x(0:im,0,0:km,1),x(0:im,0,0:km,3), &
          zmax-zmin,uinf,wall_blowing_amplitude,wall_blowing_xa, &
          wall_blowing_xb,wall_blowing_xc,wall_blowing_nmod_z,vwall)
      return
    endif
    if(wall_blowing_nmod_t>0) then
      vwall=wallbs(wall_blowing_beta,wall_blowing_amplitude,          &
                   wall_blowing_xa,wall_blowing_xb,                   &
                   wall_blowing_nmod_t,wall_blowing_nmod_z)
    else
      vwall=wallbs_rand(wall_blowing_beta,wall_blowing_amplitude,     &
                        wall_blowing_xa,wall_blowing_xb,              &
                        wall_blowing_xc,wall_blowing_nmod_t,          &
                        wall_blowing_nmod_z)
    endif
  end function wall_blowing_velocity

  function wallbs(beter,wallamplit,xa,xb,nmod_t,nmod_z) result(vwall)
    !
    ! arguments
    real(real_kind),intent(in) :: beter,wallamplit,xa,xb
    integer,intent(in) :: nmod_t,nmod_z
    real(real_kind) :: vwall(0:im,0:km)
    !
    ! local data
    integer :: i,k,l,m
    real(real_kind) :: theter,fx,gz,ht,zl,tm
    !
    real(real_kind) :: sqrt27,z0,t0,lz
    !
    lz=zmax-zmin
    sqrt27=1.e0_real_kind/sqrt(27.e0_real_kind)
    z0=0.2e0_real_kind/(1.e0_real_kind-0.8e0_real_kind**nmod_z)
    t0=0.2e0_real_kind/(1.e0_real_kind-0.8e0_real_kind**nmod_t)
    !
    do k=0,km
    do i=0,im
      !
      if(x(i,0,k,1)<=xb .and. x(i,0,k,1)>=xa) then
        !
        theter=2.e0_real_kind*pi*(x(i,0,k,1)-xa)/(xb-xa)
        fx=4.e0_real_kind*sin(theter)*(1.e0_real_kind-cos(theter))*sqrt27
        !
        if(km==0) then
          gz=1.e0_real_kind
        else
          gz=0.e0_real_kind
          do l=1,nmod_z
            !
            if(l==1) then
              zl=z0
            else
              zl=zl*0.8e0_real_kind
            end if
            !
            gz=gz+zl*sin(2.e0_real_kind*pi*l*                             &
                 ((x(i,0,k,3)-zmin)/lz+wall_blowing_phase(l)))
            !
          end do
        endif
        !
        if(nmod_t==0) then
          ht=1.e0_real_kind
        else
          ht=0.e0_real_kind
          do m=1,nmod_t
            !
            if(m==1) then
              tm=t0
            else
              tm=tm*0.8e0_real_kind
            end if
            !
            ht=ht+tm*sin(2.e0_real_kind*pi*m*                              &
                 (beter*time+wall_blowing_phase(m+10)))
            !
          end do
        endif
        !
        vwall(i,k)=wallamplit*uinf*fx*gz*ht
        !
      else
        vwall(i,k)=0.e0_real_kind
      end if
      !
    end do
    end do
    !
    return
    !
  end function wallbs
  !
  function wallbs_rand(beter,wallamplit,xa,xb,xc,nmod_t,nmod_z) result(vwall)

    ! arguments
    real(real_kind),intent(in) :: beter,wallamplit,xa,xb,xc
    integer,intent(in) :: nmod_t,nmod_z
    real(real_kind) :: vwall(0:im,0:km)
    !
    ! local data
    integer :: i,k
    integer(8) :: gi,gk,hash_value
    real(real_kind) :: theter,fx,gz,lz,rfluc
    real(real_kind),parameter :: hash_modulus=2147483629.e0_real_kind
    !
    lz=zmax-zmin
    !
    do k=0,km
    do i=0,im
      !
      if(x(i,0,k,1)<=xb .and. x(i,0,k,1)>=xa) then
        !
        theter=2.e0_real_kind*pi*(x(i,0,k,1)-xa)/(xb-xa)
        fx=4.e0_real_kind*sin(theter)*(1.e0_real_kind-cos(theter))/sqrt(27.e0_real_kind)
        !
        gz=sin(2.e0_real_kind*nmod_z*pi*(x(i,0,k,3)/lz))
        !
        gi=int(ig0+i,8)
        gk=int(kg0+k,8)
        if(ka>0) gk=modulo(gk,int(ka,8))
        hash_value=104729_8*(gi+1_8)+130363_8*(gk+1_8)+433494437_8
        hash_value=hash_value-(hash_value/2147483629_8)*2147483629_8
        rfluc=0.1e0_real_kind*(2.e0_real_kind*real(hash_value,kind=real_kind)/hash_modulus-1.e0_real_kind)
        !
        vwall(i,k)=wallamplit*uinf*fx*gz*(1.e0_real_kind+rfluc)
        !
      elseif(x(i,0,k,1)<=xc .and. x(i,0,k,1)>=xb) then
        !
        theter=2.e0_real_kind*pi*(x(i,0,k,1)-xb)/(xc-xb)
        fx=4.e0_real_kind*sin(theter)*(1.e0_real_kind-cos(theter))/sqrt(27.e0_real_kind)
        !
        gz=sin(2.e0_real_kind*nmod_z*pi*(x(i,0,k,3)/lz)+0.5e0_real_kind*pi)
        !
        gi=int(ig0+i,8)
        gk=int(kg0+k,8)
        if(ka>0) gk=modulo(gk,int(ka,8))
        hash_value=104729_8*(gi+1_8)+130363_8*(gk+1_8)+433494437_8
        hash_value=hash_value-(hash_value/2147483629_8)*2147483629_8
        rfluc=0.1e0_real_kind*(2.e0_real_kind*real(hash_value,kind=real_kind)/hash_modulus-1.e0_real_kind)
        !
        vwall(i,k)=wallamplit*uinf*fx*gz*(1.e0_real_kind+rfluc)
        !
      else
        vwall(i,k)=0.e0_real_kind
      end if
      !
    end do
    end do

    return
    !
  end function wallbs_rand
  !+-------------------------------------------------------------------+
  !| The end of the subroutine wallbs.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to apply a fixed b.c.                          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-05-2022: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine fixbc(ndir)
    !
    use fludyna, only : fvar2q,thermal
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k
    !
    if(ndir==1 .and. irk==0) then
      !
      i=0
      !
      do k=0,km
      do j=0,jm
      enddo
      enddo
      !
    elseif(ndir==2 .and. irk==irkm) then
      !
      i=im
      !
      do k=0,km
      do j=0,jm
      enddo
      enddo
      !
    elseif(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
        !
        rho(i,j,k)  =2.e0_real_kind
        vel(i,j,k,:)=0.e0_real_kind
        prs(i,j,k)  =1.e0_real_kind
        !
        tmp(i,j,k)  =thermal(density=rho(i,j,k),pressure=prs(i,j,k))
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k)         )
        !
      enddo
      enddo
      !
    elseif(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      do k=0,km
      do i=0,im
        !
        rho(i,j,k)  =1.e0_real_kind
        vel(i,j,k,:)=0.e0_real_kind
        prs(i,j,k)  =2.5e0_real_kind
        !
        tmp(i,j,k)  =thermal(density=rho(i,j,k),pressure=prs(i,j,k))
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k)         )
        !
      enddo
      enddo
      !
    elseif(ndir==5 .and. krk==0) then
      !
      k=0
      !
      do j=0,jm
      do i=0,im
      enddo
      enddo
      !
    elseif(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      do j=0,jm
      do i=0,im
      enddo
      enddo
      !
    endif
    !
  end subroutine fixbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine fixbc.                                  |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to obtain the inlet flow for jet.              |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 24-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine jetinflow
    !
    use fludyna, only : jetvel,thermal
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: radi
    !
    i=0
    do k=0,km
    do j=0,jm
      !
      rho_in(j,k)  =roinf
      !
      radi=sqrt(x(i,j,k,2)**2+x(i,j,k,3)**2)
      ! radi=abs(x(i,j,k,2))
      !
      vel_in(j,k,:)=jetvel(radi)
      tmp_in(j,k)  =tinf
      prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
      !
      if(num_species>0) then
        if(vel_in(j,k,1)>(1.e0_real_kind+1.e-10_real_kind)*uinf) then
          spc_in(j,k,1)=1.e0_real_kind
        else
          spc_in(j,k,1)=0.e0_real_kind
        endif
        !
        spc_in(j,k,2)=1.e0_real_kind-spc_in(j,k,1)
      endif
      !
    enddo
    enddo
    !
  end subroutine jetinflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine jetinflow.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to obtain the inlet flow for mixing layer.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 19-03-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine mixlayerinflow
    !
    use fludyna, only : mixinglayervel,thermal
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: radi
    !
    i=0
    do k=0,km
    do j=0,jm
      !
      call mixinglayervel(x(i,j,k,2),vel_in(j,k,:),tmp_in(j,k),rho_in(j,k),lio)
      !
      ! rho_in(j,k)  =roinf
      ! vel_in(j,k,:)=mixinglayervel(x(i,j,k,2))
      ! tmp_in(j,k)  =tinf
      ! rho_in(j,k)   = rho_prof(j)
      ! vel_in(j,k,:) = vel_prof(j,:)
      ! tmp_in(j,k)   = tmp_prof(j)
      prs_in(j,k)   = thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
      !
      if(num_species>0) then
        if(vel_in(j,k,1)>(1.e0_real_kind+1.e-10_real_kind)*uinf) then
          spc_in(j,k,1)=1.e0_real_kind
        else
          spc_in(j,k,1)=0.e0_real_kind
        endif
        !
        spc_in(j,k,2)=1.e0_real_kind-spc_in(j,k,1)
      endif
      !
    enddo
    enddo
    !
  end subroutine mixlayerinflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine mixlayerinflow.                         |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to obtain the inlet flow for spatial channel   |
  !| flow.                                                             |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 06-10-2023: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine channelinflow
    !
    use fludyna, only : mixinglayervel,thermal
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: radi
    !
    i=0
    do k=0,km
    do j=0,jm
      !
      rho_in(j,k)   = rho_prof(j)
      vel_in(j,k,:) = vel_prof(j,:)
      tmp_in(j,k)   = tmp_prof(j)
      !
      prs_in(j,k)   = thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
      !
    enddo
    enddo
    !
  end subroutine channelinflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine channelinflow.                         |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to obtain the inlet flow by reading a inlet    |
  !| profile.                                                          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 27-09-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine profileinflow
    !
    use commvar,  only: nondimen,spcinf
    use fludyna, only : mixinglayervel,thermal
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: radi
    ! real(8),allocatable
    !
    i=0
    do k=0,km
    do j=0,jm
      !
      rho_in(j,k)  =rho_prof(j)
      vel_in(j,k,1)=vel_prof(j,1)
      vel_in(j,k,2)=vel_prof(j,2)
      vel_in(j,k,3)=0.e0_real_kind
      tmp_in(j,k)  =tmp_prof(j)
      if(nondimen) then
        prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
        !
        if(num_species>0) then
          spc_in(j,k,:)=1.e0_real_kind
        endif
        !
      else
        spc_in(j,k,:)= spc_prof(j,:)
        prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k),species=spc_in(j,k,:))
      endif
    enddo
    enddo
    !
  end subroutine profileinflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine profileinflow.                          |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to obtain the inlet of freestream flow.        |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-02-2021: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine freestreaminflow
    !
    use fludyna, only : jetvel,thermal
    use commvar, only : nondimen
    !
    ! local data
    integer :: i,j,k,jspec
    !
    i=0
    do k=0,km
    do j=0,jm
      !
      rho_in(j,k)  =roinf
      vel_in(j,k,1)=uinf
      vel_in(j,k,2)=vinf
      vel_in(j,k,3)=winf
      tmp_in(j,k)  =tinf
      if(nondimen) then
        prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k))
        !
      else
#ifdef COMB
        spc_in(j,k,:)=spcinf(:)
        prs_in(j,k)  =thermal(density=rho_in(j,k),temperature=tmp_in(j,k),species=spc_in(j,k,:))
#endif
      endif
      !
    enddo
    enddo
    !
    if(.not.allocated(rho_prof)) allocate( rho_prof(0:jm),tmp_prof(0:jm),prs_prof(0:jm),          &
              vel_prof(0:jm,1:3),spc_prof(0:jm,1:num_species) )
    !
    do j=0,jm
      !
      rho_prof(j)  =roinf
      vel_prof(j,1)=uinf
      vel_prof(j,2)=vinf
      vel_prof(j,3)=winf
      tmp_prof(j)  =tinf
      if(nondimen) then
        prs_prof(j)  =thermal(density=rho_prof(j),temperature=tmp_prof(j))
        !
      else
#ifdef COMB
        spc_prof(j,:)=spcinf(:)
        prs_prof(j)  =thermal(density=rho_prof(j),temperature=tmp_prof(j),species=spc_prof(j,:))
#endif
      endif
      !
    enddo
    !
    !
  end subroutine freestreaminflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine freestreaminflow.                       |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to implement NSCBC for ghost cells.            |
  !| pq1-----pq2---|---gq1-----gq2                                     |
  !+-------------------------------------------------------------------+
  !| ref: Motheau, Almgreny & Bell, Navier-StokesCharacteristic        |
  !|      Boundary Conditions Using Ghost Cells, AIAA J., 2017, 55(10) |
  !| ref: Gross & Fasel, Characteristic Ghost-Cell Boundary Condition, |
  !|      AIAA J., 2007, 45(1).                                        |
  !| ref: Yoo,et al. Characteristic boundary conditions for direct     |
  !|      simulations of turbulent counterflow flames. Combustion      |
  !|      Theory and Modelling, 2005, 9(4): 617-646.                   |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 14-Jul-2020  | Created by J. Fang @ STFC Daresbury Laboratory     |
  !+-------------------------------------------------------------------+
  subroutine gcnscbc(ndir,prs_t)
    !
    use fludyna,   only : fvar2q,q2fvar,thermal,sos
    use commfunc,  only : deriv
    !
    ! arguments
    integer,intent(in) :: ndir
    real(real_kind),intent(in) :: prs_t
    !
    ! local data
    real(real_kind),parameter :: eps=1.e-10_real_kind
    integer :: vnorm,css,css2,i,j,k,jspc
    real(real_kind) :: mavg,lambda(numq)
    real(real_kind) :: dvel(3),dprs,drho,dtmp,dspc(num_species),              &
               lodi(5+num_species),tran(5)
    real(real_kind) :: dx,sigma,beter,kamma,dpdy,dudy,dvdy,dy,eta
    !
    if(ndir==2 .and. irk==irkm) then
      !
      i=im
      do k=0,km
      do j=0,jm
        !
        css=sos(tmp(i-1,j,k))
        css2=css*css
        vnorm=vel(i-1,j,k,1)
        !
        mavg=vnorm/css
        !
        ! characteristic velocities
        lambda(1)        =vnorm-css
        lambda(2:4)      =vnorm
        lambda(5)        =vnorm+css
        lambda(5:numq)   =vnorm ! for scalars
        !
        lambda = lambda + eps
        !
        dx=(x(i-1,j,k,1)-x(i-2,j,k,1))
        dvel(1)=-deriv(vel(i-1,j,k,1),vel(i-2,j,k,1) )/dx
        dvel(2)=-deriv(vel(i-1,j,k,2),vel(i-2,j,k,2) )/dx
        dvel(3)=-deriv(vel(i-1,j,k,3),vel(i-2,j,k,3) )/dx
        !
        dprs   =-deriv(prs(i-1,j,k),prs(i-2,j,k) )/dx
        drho   =-deriv(rho(i-1,j,k),rho(i-2,j,k) )/dx
        dtmp   =-deriv(tmp(i-1,j,k),tmp(i-2,j,k) )/dx
        !
        if(num_species>0) then
          do jspc=1,num_species
            dspc(jspc)=-deriv(spc(i-1,j,k,jspc),spc(i-2,j,k,jspc) )/dx
          enddo
        endif
        !
        ! if(jrk==0 .and. j==0) then
        !   dy=x(i-1,j+1,k,2)-x(i-1,j,k,2)
        !   dpdy=(prs(i-1,j+1,k)  -prs(i-1,j,k))/dy
        !   dudy=(vel(i-1,j+1,k,1)-vel(i-1,j,k,1))/dy
        !   dvdy=(vel(i-1,j+1,k,2)-vel(i-1,j,k,2))/dy
        ! elseif(jrk==jrkm .and. j==jm) then
        !   dy=x(i-1,j,k,2)-x(i-1,j-1,k,2)
        !   dpdy=(prs(i-1,j,k)-prs(i-1,j-1,k))/dy
        !   dudy=(vel(i-1,j,k,1)-vel(i-1,j-1,k,1))/dy
        !   dvdy=(vel(i-1,j,k,2)-vel(i-1,j-1,k,2))/dy
        ! else
        !   dy=0.5d0*(x(i-1,j+1,k,2)-x(i-1,j-1,k,2))
        !   dpdy=0.5d0*(prs(i-1,j+1,k)-prs(i-1,j-1,k))/dy
        !   dudy=0.5d0*(vel(i-1,j+1,k,1)-vel(i-1,j-1,k,1))/dy
        !   dvdy=0.5d0*(vel(i-1,j+1,k,2)-vel(i-1,j-1,k,2))/dy
        ! endif
        !
        ! LODI with 1-side difference
        lodi(1) = lambda(1) *(dprs-rho(i-1,j,k)*css*dvel(1))
        lodi(2) = lambda(2) *(css2*drho-dprs)
        lodi(3) = lambda(3) *dvel(2)
        lodi(4) = lambda(4) *dvel(3)
        lodi(5) = lambda(5) *(dprs+rho(i-1,j,k)*css*dvel(1))
        !
        if(num_species>0) then
          do jspc=1,num_species
            lodi(5+jspc)=lambda(5+jspc)*dspc(jspc)
          enddo
        endif
        !
        ! soft outflow condition
        sigma=0.25e0_real_kind
        beter=0.5e0_real_kind
        kamma=sigma*css*(1.e0_real_kind-mavg**2)/(xmax-xmin)
        !
        ! tran(1)=vel(i-1,j,k,2)*(dpdy-rho(i-1,j,k)*css*dudy)+           &
        !                                          gamma*prs(i-1,j,k)*dvdy
        !
        lodi(1)=kamma*(prs(i-1,j,k)-prs_t) !-(1.d0-beter)*tran(1)
        !
        ! project back to physical gradient
        ! ref: Eqs(33-36), Poinsot, T. J., Lele, S. K. 1992 Boundary
        !|Conditions for Direct Simulations of Compressible Viscous Flows.
        ! J COMPUT PHYS. 101.
        !
        lodi(:) = lodi(:)/lambda(:)
        !
        drho = 1.e0_real_kind/css**2*(lodi(2)+0.5e0_real_kind*(lodi(1)+lodi(5)))
        dtmp = tmp(i-1,j,k)/rho(i-1,j,k)/css*(-lodi(2)+0.5e0_real_kind*(gamma-1.e0_real_kind)*(lodi(1)+lodi(5)))
        dprs = 0.5e0_real_kind*(lodi(1)+lodi(5))
        dvel(1) = 1.e0_real_kind/(2.e0_real_kind*rho(i-1,j,k)*css)*(lodi(5)-lodi(1))
        dvel(2) = lodi(3)
        dvel(3) = lodi(4)
        dspc(:) = lodi(5:5+num_species)
        !
        tmp(i,j,k)  =tmp(i-1,j,k)  +2.e0_real_kind*dx*dtmp
        rho(i,j,k)  =rho(i-1,j,k)  +2.e0_real_kind*dx*drho
        prs(i,j,k)  =prs(i-1,j,k)  +2.e0_real_kind*dx*dprs
        vel(i,j,k,:)=vel(i-1,j,k,:)+2.e0_real_kind*dx*dvel(:)
        spc(i,j,k,:)=spc(i-1,j,k,:)+2.e0_real_kind*dx*dspc(:)
        !
        rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
    if(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      do k=0,km
      do i=0,im
        !
        css=sos(tmp(i,j-1,k))
        css2=css*css
        vnorm=vel(i,j-1,k,2)
        !
        mavg=vnorm/css
        !
        ! characteristic velocities
        lambda(1)        =vnorm-css
        lambda(2:4)      =vnorm
        lambda(5)        =vnorm+css
        lambda(5:numq)   =vnorm ! for scalars
        !
        lambda = lambda + eps
        !
        dy=(x(i,j-1,k,2)-x(i,j-2,k,2))
        dvel(1)=-deriv(vel(i,j-1,k,1),vel(i,j-2,k,1) )/dy
        dvel(2)=-deriv(vel(i,j-1,k,2),vel(i,j-2,k,2) )/dy
        dvel(3)=-deriv(vel(i,j-1,k,3),vel(i,j-2,k,3) )/dy
        !
        dprs   =-deriv(prs(i,j-1,k),prs(i,j-2,k) )/dy
        drho   =-deriv(rho(i,j-1,k),rho(i,j-2,k) )/dy
        dtmp   =-deriv(tmp(i,j-1,k),tmp(i,j-2,k) )/dy
        !
        if(num_species>0) then
          do jspc=1,num_species
            dspc(jspc)=-deriv(spc(i,j-1,k,jspc),spc(i,j-2,k,jspc) )/dy
          enddo
        endif
        !
        ! LODI with 1-side difference
        lodi(1) = lambda(1) *(dprs-rho(i,j-1,k)*css*dvel(2))
        lodi(2) = lambda(2) *(css2*drho-dprs)
        lodi(3) = lambda(3) *dvel(1)
        lodi(4) = lambda(4) *dvel(3)
        lodi(5) = lambda(5) *(dprs+rho(i,j-1,k)*css*dvel(2))
        !
        if(num_species>0) then
          do jspc=1,num_species
            lodi(5+jspc)=lambda(5+jspc)*dspc(jspc)
          enddo
        endif
        !
        ! soft outflow condition
        ! tran(1)=vel(i-1,j,k,2)*(dpdy-rho(i-1,j,k)*css*dudy)+           &
        !                                          gamma*prs(i-1,j,k)*dvdy
        !
        if(vnorm>=0.e0_real_kind) then
          sigma=0.25e0_real_kind
          beter=0.5e0_real_kind
          kamma=sigma*css*(1.e0_real_kind-mavg**2)/(ymax-ymin)
          !
          lodi(1)=kamma*(prs(i,j-1,k)-prs_t) !-(1.d0-beter)*tran(1)
        else
          eta=0.25e0_real_kind
          !
          lodi(1)=eta*rho(i,j-1,k)*css2*(1.e0_real_kind-mavg**2)/(ymax-ymin)*(vel(i,j-1,k,2)-vinf)
          lodi(2)=eta*rho(i,j-1,k)*css2/gamma/(ymax-ymin)*(tmp(i,j-1,k)-tinf)
          lodi(3)=eta*css/(ymax-ymin)*(vel(i,j-1,k,1)-uinf)
          lodi(4)=eta*css/(ymax-ymin)*(vel(i,j-1,k,3)-winf)
          do jspc=1,num_species
            lodi(5+jspc)=eta*css/(ymax-ymin)*(spc(i,j-1,k,jspc)-0.e0_real_kind)
          enddo
        endif
        !
        ! project back to physical gradient
        ! ref: Eqs(33-36), Poinsot, T. J., Lele, S. K. 1992 Boundary
        !|Conditions for Direct Simulations of Compressible Viscous Flows.
        ! J COMPUT PHYS. 101.
        !
        lodi(:) = lodi(:)/lambda(:)
        !
        drho = 1.e0_real_kind/css**2*(lodi(2)+0.5e0_real_kind*(lodi(1)+lodi(5)))
        dtmp = tmp(i,j-1,k)/rho(i,j-1,k)/css*(-lodi(2)+0.5e0_real_kind*(gamma-1.e0_real_kind)*(lodi(1)+lodi(5)))
        dprs = 0.5e0_real_kind*(lodi(1)+lodi(5))
        dvel(2) = 1.e0_real_kind/(2.e0_real_kind*rho(i,j-1,k)*css)*(lodi(5)-lodi(1))
        dvel(1) = lodi(3)
        dvel(3) = lodi(4)
        dspc(:) = lodi(5:5+num_species)
        !
        tmp(i,j,k)  =tmp(i,j-1,k)  +2.e0_real_kind*dy*dtmp
        rho(i,j,k)  =rho(i,j-1,k)  +2.e0_real_kind*dy*drho
        prs(i,j,k)  =prs(i,j-1,k)  +2.e0_real_kind*dy*dprs
        vel(i,j,k,:)=vel(i,j-1,k,:)+2.e0_real_kind*dy*dvel(:)
        spc(i,j,k,:)=spc(i,j-1,k,:)+2.e0_real_kind*dy*dspc(:)
        !
        rho(i,j,k)  =thermal(pressure=prs(i,j,k),temperature=tmp(i,j,k))
        !
        call fvar2q(      q=  q(i,j,k,:),   density=rho(i,j,k),        &
                   velocity=vel(i,j,k,:),  pressure=prs(i,j,k),        &
                    species=spc(i,j,k,:)                               )
        !
        qrhs(i,j,k,:)=0.e0_real_kind
        !
      enddo
      enddo
      !
    endif
    !
  end subroutine gcnscbc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine gcnscbc.                                |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is a templet of designing b.c.                    |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-05-2022: Created by J. Fang @ Warrington                       |
  !+-------------------------------------------------------------------+
  subroutine bc_template(ndir)
    !
    ! arguments
    integer,intent(in) :: ndir
    !
    ! local data
    integer :: i,j,k
    !
    if(ndir==1 .and. irk==0) then
      !
      i=0
      !
      do k=0,km
      do j=0,jm
      enddo
      enddo
      !
    elseif(ndir==2 .and. irk==irkm) then
      !
      i=im
      !
      do k=0,km
      do j=0,jm
      enddo
      enddo
      !
    elseif(ndir==3 .and. jrk==0) then
      !
      j=0
      !
      do k=0,km
      do i=0,im
      enddo
      enddo
      !
    elseif(ndir==4 .and. jrk==jrkm) then
      !
      j=jm
      !
      do k=0,km
      do i=0,im
      enddo
      enddo
      !
    elseif(ndir==5 .and. krk==0) then
      !
      k=0
      !
      do j=0,jm
      do i=0,im
      enddo
      enddo
      !
    elseif(ndir==6 .and. krk==krkm) then
      !
      k=km
      !
      do j=0,jm
      do i=0,im
      enddo
      enddo
      !
    endif
    !
  end subroutine bc_template
  !+-------------------------------------------------------------------+
  !| The end of the subroutine bc_template.                            |
  !+-------------------------------------------------------------------+
  !!
end module bc
!+---------------------------------------------------------------------+
!| The end of the module bc.                                           |
!+---------------------------------------------------------------------+
