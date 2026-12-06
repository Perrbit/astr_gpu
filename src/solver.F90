!+---------------------------------------------------------------------+
!| This module contains some solver related subroutines.               |
!+---------------------------------------------------------------------+
!| CHANGE RECORD                                                       |
!| -------------                                                       |
!| 08-02-2021  | Created by J. Fang                                    |
!+---------------------------------------------------------------------+
module solver
  use astr_precision, only: real_kind,clock_kind
  !
  use constdef
  use boundary_high_order, only: high_order_boundary_enabled,high_order_wall_enabled,high_order_wall_axis, &
    boundary_mp_flux6,boundary_mp_flux6_limited,boundary_inlet_flux6,boundary_interface_position,boundary_derivative6,boundary_pressure_gradient7, &
    h1_internal_candidate,h1_near_candidate,h1_blend_candidate,h1_metric_eps_candidate, &
    boundary_pressure_neumann6,high_order_adiabatic_wall_enabled
  use parallel, only : mpirankname,mpistop,mpirank,lio,dataswap,       &
                       datasync,ptime,irk,jrk,krk,irkm,jrkm,krkm
  use commvar,  only : ndims,ks,ke,hm,lfftk,ctime,nondimen,lreport,    &
                       ltimrpt
  use utility,  only : timereporter
  !
  implicit none
  private :: real_kind,clock_kind
  !
  contains
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to calculate some constant parameters          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 08-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine refcal
    !
    use commvar, only : numq,num_species,prandtl,gamma,rgas,cp,cv,     &
                        ia,ja,ka,uinf,vinf,winf,roinf,pinf,tinf,const1,&
                        const2,const3,const4,const5,const6,const7,     &
                        tempconst,tempconst1,reynolds,mach,num_modequ, &
                        turbmode,spcinf,nondimen,ref_tem,ref_vel,      &
                        ref_len,ref_den,ref_miu,ref_tim,lcomb,lfilter
    use thermchem, only: spcindex
    use fludyna,   only: thermal,sos,miucal
    use userdefine,only: udf_setflowenv
    use parallel,  only: mpisize,bcast
    use perfect_gas_transport, only: read_transport_environment
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_state_layout, only: air5_layout_status_ok, &
                                      air5_configure_runtime_layout
    use chemistry_air5_data, only: air5_num_species,air5_idx_n2,air5_idx_o2
    use chemistry_model, only: chemistry_status_ok
    use chemistry_thermo, only: air5_species_gas_constant,air5_species_cv_tr, &
                                air5_pressure
    use chemistry_transport, only: air5_transport_properties
#endif
    !
    ! local data
    character(len=8) :: mpimaxname
    real(real_kind) :: sutherland_k
    integer :: transport_status
    logical :: transport_changed
#ifdef ASTR_AIR5_CHEMISTRY
    integer :: air5_layout_status
    integer :: air5_status,air5_species
    real(real_kind) :: air5_rho_species(air5_num_species),air5_mu,air5_ktr,air5_kv
    real(real_kind) :: air5_species_mu(air5_num_species)
    real(real_kind) :: air5_binary_diff(air5_num_species,air5_num_species)
    real(real_kind) :: air5_mixture_diff(air5_num_species),air5_sound_speed
#endif
    !
    if(trim(turbmode)=='k-omega') then
      num_modequ=2
    else
      num_modequ=0
    endif
    !
    numq=5+num_species+num_modequ
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    if(lcomb) then
      ndims=3
      ref_tim=ref_len/ref_vel
      return
    endif
#endif
#ifdef ASTR_AIR5_CHEMISTRY
    call air5_configure_runtime_layout(lcomb,nondimen,lfilter,turbmode,num_species, &
      num_modequ,numq,air5_layout_status)
    if(air5_layout_status /= air5_layout_status_ok) then
      if(lio) write(*,'(A,I0)') &
        ' Invalid fixed air5 runtime layout, status=',air5_layout_status
      error stop 'invalid fixed air5 runtime layout'
    endif
    if(lcomb) then
      if(.not.(ia>0 .and. ja>0 .and. ka>0)) &
        error stop 'fixed air5 C4 transport requires a three-dimensional grid'
      if(ia<hm .or. ja<hm .or. ka<hm) &
        error stop 'fixed air5 C4 grid is smaller than the halo width'
      ndims=3
      prandtl=0.72e0_real_kind
      allocate(spcinf(air5_num_species))
      spcinf=0.e0_real_kind
      spcinf(air5_idx_n2)=0.7653e0_real_kind
      spcinf(air5_idx_o2)=0.2347e0_real_kind
      rgas=0.e0_real_kind
      cv=0.e0_real_kind
      do air5_species=1,air5_num_species
        rgas=rgas+spcinf(air5_species)*air5_species_gas_constant(air5_species)
        cv=cv+spcinf(air5_species)*air5_species_cv_tr(air5_species)
      enddo
      cp=cv+rgas
      gamma=cp/cv
      uinf=ref_vel
      vinf=0.e0_real_kind
      winf=0.e0_real_kind
      tinf=ref_tem
      roinf=ref_den
      air5_rho_species=roinf*spcinf
      call air5_pressure(air5_rho_species,tinf,pinf,air5_status)
      if(air5_status/=chemistry_status_ok) &
        error stop 'fixed air5 reference pressure is outside the validated domain'
      call air5_transport_properties(tinf,tinf,pinf,spcinf,air5_mu,air5_ktr, &
        air5_kv,air5_species_mu,air5_binary_diff,air5_mixture_diff,air5_status)
      if(air5_status/=chemistry_status_ok) &
        error stop 'fixed air5 reference transport state is outside the validated domain'
      ref_miu=air5_mu
      ref_tim=ref_len/ref_vel
      air5_sound_speed=sqrt(gamma*pinf/roinf)
      mach=ref_vel/air5_sound_speed
      reynolds=ref_den*ref_vel*ref_len/ref_miu
      const1=1.e0_real_kind/(gamma*(gamma-1.e0_real_kind)*mach**2)
      const2=gamma*mach**2
      const3=(gamma-1.e0_real_kind)/3.e0_real_kind*prandtl*mach**2
      const4=(gamma-1.e0_real_kind)*mach**2*reynolds*prandtl
      const5=(gamma-1.e0_real_kind)*mach**2
      const6=1.e0_real_kind/(gamma-1.e0_real_kind)
      const7=(gamma-1.e0_real_kind)*mach**2*reynolds*prandtl
      call udf_setflowenv
      if(lio .and. ltimrpt) then
        write(mpimaxname,'(i8.8)')mpisize
        call timereporter(message=mpimaxname)
      endif
      return
    endif
#endif
    !
    if(ia>0 .and. ja>0 .and. ka>0) then
      ndims=3
      !
      if(ia<hm .or. ja<hm .or. ka<hm) then
        print*,' !! input dimension smaller than the halo cells'
      endif
      !
    elseif(ka==0 .and. ja==0 .and. ia==0) then
      ndims=0
    elseif(ka==0 .and. ja==0) then
      ndims=1
      !
      if(ia<hm) then
        print*,' !! input dimension smaller than the halo cells'
      endif
      !
    elseif(ka==0) then
      ndims=2
      !
      if(ia<hm .or. ja<hm) then
        print*,' !! input dimension smaller than the halo cells'
      endif
      !
    else
      print*,ndims
      stop ' !! ndims error @ refcal'
    endif
    !
    prandtl=0.72e0_real_kind
    if(mpirank==0) call read_transport_environment(prandtl,sutherland_k, &
                                                  transport_changed,transport_status)
    call bcast(transport_status)
    call bcast(transport_changed)
    call bcast(prandtl)
    call bcast(sutherland_k)
    if(transport_status/=0) then
      if(lio) print*,'Invalid ASTR perfect-gas transport environment parameter'
      error stop 1
    endif
#ifdef COMB
    if(transport_changed) error stop 'Perfect-gas transport override is not supported with COMB'
#else
    if(transport_changed.and.(.not.nondimen)) &
      error stop 'Perfect-gas transport override requires nondimensional mode'
#endif
    if(transport_changed.and.lio) &
      print*,'Perfect-gas transport: Pr, Sutherland K = ',prandtl,sutherland_k
    !
#ifdef COMB
    rgas=287.1e0_real_kind
    uinf=1.e0_real_kind
    vinf=0.e0_real_kind
    winf=0.e0_real_kind
    pinf=1.01325e5_real_kind
    tinf=300.e0_real_kind

    allocate(spcinf(num_species))
    
    spcinf(:)=0.e0_real_kind
    spcinf(spcindex('O2'))=0.233e0_real_kind
    spcinf(spcindex('N2'))=1.e0_real_kind-sum(spcinf(:))

    roinf=thermal(temperature=tinf,pressure=pinf,species=spcinf)

    ref_tim=1.e0_real_kind
    
#else
    !
    gamma=1.4e0_real_kind
    !
    if(nondimen) then 
      !
      const1=1.e0_real_kind/(gamma*(gamma-1.e0_real_kind)*mach**2)
      const2=gamma*mach**2
      const3=(gamma-1.e0_real_kind)/3.e0_real_kind*prandtl*(mach**2)
      const4=(gamma-1.e0_real_kind)*mach**2*reynolds*prandtl
      const5=(gamma-1.e0_real_kind)*mach**2
      const6=1.e0_real_kind/(gamma-1.e0_real_kind)
      const7=(gamma-1.e0_real_kind)*mach**2*Reynolds*prandtl
      !
      roinf=1.e0_real_kind
      uinf=1.e0_real_kind
      vinf=0.e0_real_kind
      winf=0.e0_real_kind
      tinf=1.e0_real_kind
      !
      pinf=roinf*tinf/const2
      !
      tempconst=sutherland_k/ref_tem
      tempconst1=1.e0_real_kind+tempconst
      !
      ref_vel=1.e0_real_kind
      ref_len=1.e0_real_kind
      ref_tim=ref_len/ref_vel
      !
    else 
      !
      rgas=287.1e0_real_kind
      
      cp  =gamma/(gamma-1.e0_real_kind)*rgas
      cv  = rgas/(gamma-1.e0_real_kind)
      !
      uinf =ref_vel
      vinf =0.e0_real_kind
      winf =0.e0_real_kind
      tinf =ref_tem
      roinf=ref_den
      pinf =thermal(temperature=tinf,density=roinf)
      !
      ref_miu=miucal(ref_tem)
      ref_tim=ref_len/ref_vel
      !
      mach    =ref_vel/sos(ref_tem)
      reynolds=ref_den*ref_vel*ref_len/ref_miu
      !
      if(num_species>1) then
        allocate(spcinf(num_species))
        spcinf=0.e0_real_kind
      endif
      !
      const1=1.e0_real_kind/(gamma*(gamma-1.e0_real_kind)*mach**2)
      const2=gamma*mach**2
      const3=(gamma-1.e0_real_kind)/3.e0_real_kind*prandtl*(mach**2)
      const4=(gamma-1.e0_real_kind)*mach**2*reynolds*prandtl
      const5=(gamma-1.e0_real_kind)*mach**2
      const6=1.e0_real_kind/(gamma-1.e0_real_kind)
      const7=(gamma-1.e0_real_kind)*mach**2*Reynolds*prandtl
      !
    endif 
    !
#endif
    !
    call udf_setflowenv
    !
    if(lio .and. ltimrpt) then
      write(mpimaxname,'(i8.8)')mpisize
      call timereporter(message=mpimaxname)
    endif
    !
  end subroutine refcal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine refcal.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to calulate the rhs of N-S equations.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine rhscal(timerept,physical_halo_rhs,metric_consistent_eps,common_source)
    use keep_sbp63_runtime, only: keep_sbp63_enabled,keep_sbp63_convection_cpu
#ifdef ASTR_BUILD_TESTING
    use keep_sbp63_runtime, only: keep_sbp63_mms_enabled,keep_sbp63_source_cpu
#endif
    !
    use numerical_forms, only: convection_form,viscous_form
    use me6opti_runtime, only: me6_diffusion_cpu
    use keep_operator, only: keep_explicit_volume
    use keep_geometry, only: validate_keep_wall_geometry
    use compact_runtime, only: global_keep_convection_cpu
    use commarray, only: rho,vel,prs,jacob,dxi
    use commvar, only: hm,gamma
    use commarray, only : qrhs,x,q
    use commvar,   only : flowtype,conschm,diffterm,im,jm,             &
                          recon_schem,limmbou,lchardecomp,lihomo,ljhomo,lkhomo,lcomb,km,npdci,npdcj,npdck,is,ie,js,je
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_flow_solver, only: air5_convection_rhs,air5_diffusion_rhs, &
      air5_limit_full_state_convection,air5_characteristic_top_rhs
    use chemistry_flow_runtime, only: air5_shock_capturing_enabled
#endif
    use commcal,   only : ShockSolid,ducrossensor,shock_sensor_validation_enabled
    use comsolver, only : gradcal
    use userdefine,only : udf_src
    use tecio
    use validation_io, only: write_rhs_validation_snapshot
    use bc, only: nscbc_farfield_viscous_source_enabled,              &
                  capture_nscbc_farfield_y_upper_prediff_rhs,         &
                  apply_nscbc_farfield_y_upper_viscous_source,apply_nscbc_incident_complete_rhs, &
                  apply_high_order_wall_rhs,low_order_incident_enabled,weno_grcbc_enabled
    !
    ! arguments
    logical,intent(in),optional :: timerept
    logical,intent(in),optional :: physical_halo_rhs,metric_consistent_eps
    real(real_kind),intent(out),optional :: common_source(0:,0:,0:,:)
    logical,save :: firstcall=.true.
    !
    ! local data
    integer :: j,common_i0,common_j0
    integer :: nconv
    logical :: air5_shock_path,defer_full_snapshot
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    air5_shock_path=.false.
#ifdef ASTR_AIR5_CHEMISTRY
    air5_shock_path=lcomb .and. air5_shock_capturing_enabled()
#endif
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    if(flowtype(1:2)/='0d') then
      !
      read(conschm(1:1),*) nconv
      !
      if(firstcall) then
        call validate_keep_wall_geometry()
        if(limmbou) call ShockSolid
        firstcall=.false.
      endif
      !
      if(air5_shock_path) then
#ifdef ASTR_AIR5_CHEMISTRY
        call ducrossensor(timerept=ltimrpt)
        call air5_convection_rhs()
#endif
      elseif(convection_form=='keep') then
        if(keep_sbp63_enabled) then
          call keep_sbp63_convection_cpu()
        elseif(conschm=='643c') then
          call global_keep_convection_cpu()
        else
          call keep_explicit_volume(im,jm,km,hm,[npdci,npdcj,npdck],[is,js,ks],[ie,je,ke], &
            q,rho,vel,prs,jacob,dxi,gamma,qrhs)
        endif
      elseif(mod(nconv,2)==0) then
        call convrsdcal6(timerept=ltimrpt)
      else
        !
        if(conschm(4:4)=='e') then
          !
          if(recon_schem==5 .or. lchardecomp .or. shock_sensor_validation_enabled()) &
            call ducrossensor(timerept=ltimrpt)
          !
          call convrsduwd(timerept=ltimrpt,physical_halo_rhs=physical_halo_rhs, &
                         metric_consistent_eps=metric_consistent_eps)
          !
        elseif(conschm(4:4)=='c') then
          !
          if(lchardecomp) call ducrossensor(timerept=ltimrpt)
          !
          call convrsdcmp(timerept=ltimrpt)
          !
        else
          stop ' !! error @ conschm'
        endif
        !
      endif
      !
    endif !flowtype
    !
    !
    if(high_order_boundary_enabled) call high_order_boundary_face_convection()
    qrhs=-qrhs
#ifdef ASTR_AIR5_CHEMISTRY
    if(lcomb .and. flowtype(1:2)/='0d') call write_rhs_validation_snapshot('conv_raw')
    if(lcomb .and. flowtype(1:2)/='0d') call air5_limit_full_state_convection()
    if(lcomb) call air5_characteristic_top_rhs()
#endif
    call write_rhs_validation_snapshot('conv')
    if(present(common_source)) then
      common_i0=0; common_j0=0
      if(npdci==1.or.npdci==4) common_i0=1
      if(npdcj==1.or.npdcj==4) common_j0=1
      common_source=0.e0_real_kind
      common_source(common_i0:im,common_j0:jm,0:km,:)=-qrhs(common_i0:im,common_j0:jm,0:km,:)
    endif
    !
    if(nscbc_farfield_viscous_source_enabled())                       &
      call capture_nscbc_farfield_y_upper_prediff_rhs()
    if(diffterm) then
#ifdef ASTR_AIR5_CHEMISTRY
      if(lcomb) then
        call air5_diffusion_rhs()
      else
#endif
        if(viscous_form=='me6_opti') then
          if(.not.(lihomo.and.ljhomo.and.lkhomo)) call diffrsdcal6(timerept=ltimrpt,wall_band_only=.true.)
          call me6_diffusion_cpu()
        elseif(high_order_boundary_enabled) then
          call diffrsdcal6(timerept=ltimrpt,physical_boundary_rhs=.true.)
        else
          call diffrsdcal6(timerept=ltimrpt,physical_boundary_rhs=physical_halo_rhs)
        endif
#ifdef ASTR_AIR5_CHEMISTRY
      endif
#endif
    endif
    if(nscbc_farfield_viscous_source_enabled())                       &
      call apply_nscbc_farfield_y_upper_viscous_source()
    defer_full_snapshot=high_order_boundary_enabled.or.high_order_wall_enabled.or. &
      convection_form=='keep'.or.low_order_incident_enabled().or.weno_grcbc_enabled()
    if(.not.defer_full_snapshot) call write_rhs_validation_snapshot('full')
    !
    if(trim(flowtype)=='channel') then 
      if(lihomo) call src_chan
    elseif(trim(flowtype)=='rti') then 
      call src_rti
    elseif(trim(flowtype)=='tbl') then 
      call src_tbl
    endif
    !
    call udf_src
#ifdef ASTR_BUILD_TESTING
    if(keep_sbp63_mms_enabled) call write_rhs_validation_snapshot('sbp63_pre_source')
    call keep_sbp63_source_cpu()
#endif
    call apply_high_order_wall_rhs()
    if(present(common_source)) common_source(common_i0:im,common_j0:jm,0:km,:)= &
      common_source(common_i0:im,common_j0:jm,0:km,:)+qrhs(common_i0:im,common_j0:jm,0:km,:)
#ifdef ASTR_BUILD_TESTING
    if(low_order_incident_enabled().or.weno_grcbc_enabled()) call write_rhs_validation_snapshot('incident_pre')
#endif
    call apply_nscbc_incident_complete_rhs()
    if(.not.lcomb) call write_rhs_validation_snapshot('post_source')
    if(defer_full_snapshot) call write_rhs_validation_snapshot('full')
#ifdef ASTR_BUILD_TESTING
    if(high_order_boundary_enabled) call audit_h1_low_order_cpu()
#endif
    !
#ifdef COMB
    call srccomb(timerept=ltimrpt)
#endif
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='rhscal', &
                                              timecost=subtime, &
                                              message='RHS term')
      endif
    endif
    !
    ! call tecbin('testout/tecqrhs'//mpirankname//'.plt',            &
    !                                   x(0:im,0:jm,0,1),'x',        &
    !                                   x(0:im,0:jm,0,2),'y',        &
    !                                qrhs(0:im,0:jm,0,1),'qrhs1',    &
    !                                qrhs(0:im,0:jm,0,2),'qrhs2',    &
    !                                qrhs(0:im,0:jm,0,3),'qrhs3',    &
    !                                qrhs(0:im,0:jm,0,4),'qrhs4',    &
    !                                qrhs(0:im,0:jm,0,5),'qrhs5',    &
    !                                qrhs(0:im,0:jm,0,6),'qrhs6')
    ! call mpistop
    !
    return
    !
  end subroutine rhscal
  !+-------------------------------------------------------------------+
  !| The end of the subroutine rhscal.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine add a source term to the rsd of the equation to   |
  !| drive channel flow.                                               |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021: Created by J. Fang @ STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine src_chan
    !
    use commvar,  only : force,im,jm,km
    use commarray,only : q,qrhs,jacob
    !
    ! local data
    integer :: i,j,k
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      qrhs(i,j,k,2)=qrhs(i,j,k,2)+force(1)*jacob(i,j,k)
      qrhs(i,j,k,3)=qrhs(i,j,k,3)+force(2)*jacob(i,j,k)
      qrhs(i,j,k,4)=qrhs(i,j,k,4)+force(3)*jacob(i,j,k)
      qrhs(i,j,k,5)=qrhs(i,j,k,5)+( force(1)*(q(i,j,k,2)/q(i,j,k,1))+ &
           force(2)*(q(i,j,k,3)/q(i,j,k,1))+force(3)*(q(i,j,k,4)/q(i,j,k,1)) )*jacob(i,j,k)
    end do
    end do
    end do
    !
  end subroutine src_chan
  !+-------------------------------------------------------------------+
  !| The end of the subroutine src_chan.                               |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine add gravity effect to the Rayleigh–Taylor         |
  !| instability                                                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-05-2022: Created by J. Fang @ STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine src_rti
    !
    use commvar,  only : im,jm,km
    use commarray,only : rho,vel,qrhs,jacob
    !
    ! local data
    integer :: i,j,k
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      qrhs(i,j,k,3)=qrhs(i,j,k,3)+rho(i,j,k)*jacob(i,j,k)
      !
      qrhs(i,j,k,5)=qrhs(i,j,k,5)+rho(i,j,k)*vel(i,j,k,2)*jacob(i,j,k)
    end do
    end do
    end do
    !
  end subroutine src_rti
  !+-------------------------------------------------------------------+
  !| The end of the subroutine src_rti.                                |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine add the slow growth terms to the temporal BL flow |
  !+-------------------------------------------------------------------+
  !| ref: V. Topalian, T. A. Oliver, R. Ulerich, and R. D. Moser,      |
  !|      Temporal slow-growth formulation for direct numerical        |
  !|      simulation of compressible wall-bounded flows,               |
  !|      Physical Review Fluids 2,(2017).                             |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 22-07-2022: Created by J. Fang @ STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
  subroutine src_tbl
    !
    use commvar,  only : im,jm,km
    use commarray,only : rho,vel,qrhs,jacob,x,q
    use comsolver,only : grad,gradcal
    use ieee_arithmetic, only: ieee_is_nan
    use statistic,only : ro_xzm,u1_xzm,u2_xzm,eng_xzm,tke_xzm,ee_xzm,  &
                         nominal_thickness
    !
    ! local data
    integer :: i,j,k
    real(real_kind) :: arytmp(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:6)
    real(real_kind) :: drho(0:im,0:jm,0:km,1:3),du1(0:im,0:jm,0:km,1:3),       &
               du2(0:im,0:jm,0:km,1:3),deng(0:im,0:jm,0:km,1:3),       &
               dtke(0:im,0:jm,0:km,1:3),dee(0:im,0:jm,0:km,1:3)
    real(real_kind) :: bl_growth_rate,s_rho,s_u1,s_u2,s_u3,s_eng,uf,vf,wf,ef
    !
    bl_growth_rate=0.001e0_real_kind
    ! bl_growth_rate=0.044672d0
    !
    return
    !
    ! if(nominal_thickness<0.9d0) return
    !
    if(.not. allocated(ro_xzm)) return
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      arytmp(i,j,k,1)=ro_xzm(j)
      arytmp(i,j,k,2)=u1_xzm(j)
      arytmp(i,j,k,3)=u2_xzm(j)
      arytmp(i,j,k,4)=eng_xzm(j)
      !
      arytmp(i,j,k,5)=tke_xzm(j)
      arytmp(i,j,k,6)=ee_xzm(j)
    end do
    end do
    end do
    !
    call dataswap(arytmp,timerept=ltimrpt)
    !
    drho=grad(arytmp(:,:,:,1))
    du1 =grad(arytmp(:,:,:,2))
    du2 =grad(arytmp(:,:,:,3))
    deng=grad(arytmp(:,:,:,4))
    !
    dtke=grad(arytmp(:,:,:,5))
    dee =grad(arytmp(:,:,:,6))
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      uf=vel(i,j,k,1)-u1_xzm(j)
      vf=vel(i,j,k,2)-u2_xzm(j)
      wf=vel(i,j,k,3)
      ef=q(i,j,k,5)/rho(i,j,k)-eng_xzm(j)
      !
      s_rho= x(i,j,k,2)*bl_growth_rate*drho(i,j,k,2)/ro_xzm(j)
      s_u1 = x(i,j,k,2)*bl_growth_rate* (du1(i,j,k,2) + uf/tke_xzm(j)*dtke(i,j,k,2))
      s_u2 = x(i,j,k,2)*bl_growth_rate* (du2(i,j,k,2) + vf/tke_xzm(j)*dtke(i,j,k,2))
      s_u3 = x(i,j,k,2)*bl_growth_rate* (               wf/tke_xzm(j)*dtke(i,j,k,2))
      s_eng= x(i,j,k,2)*bl_growth_rate* (deng(i,j,k,2)+ ef/ee_xzm(j) *dee(i,j,k,2))
      !
      ! s_rho= x(i,j,k,2)*bl_growth_rate*drho(i,j,k,2)/ro_xzm(j)
      ! s_u1 = x(i,j,k,2)*bl_growth_rate* du1(i,j,k,2)
      ! s_u2 = x(i,j,k,2)*bl_growth_rate* du2(i,j,k,2)
      ! s_u3 = 0.d0
      ! s_eng= x(i,j,k,2)*bl_growth_rate* deng(i,j,k,2)
      !
      if(ieee_is_nan(s_rho)) s_rho=0.e0_real_kind
      if(ieee_is_nan(s_u1 )) s_u1 =0.e0_real_kind
      if(ieee_is_nan(s_u2 )) s_u2 =0.e0_real_kind
      if(ieee_is_nan(s_u3 )) s_u3 =0.e0_real_kind
      if(ieee_is_nan(s_eng)) s_eng=0.e0_real_kind
      !
      qrhs(i,j,k,1)=qrhs(i,j,k,1)+s_rho*jacob(i,j,k)
      qrhs(i,j,k,2)=qrhs(i,j,k,2)+rho(i,j,k)*jacob(i,j,k)*(s_u1+vel(i,j,k,1)*s_rho)
      qrhs(i,j,k,3)=qrhs(i,j,k,3)+rho(i,j,k)*jacob(i,j,k)*(s_u2+vel(i,j,k,2)*s_rho)
      qrhs(i,j,k,4)=qrhs(i,j,k,4)+rho(i,j,k)*jacob(i,j,k)*(s_u3+vel(i,j,k,3)*s_rho)
      qrhs(i,j,k,5)=qrhs(i,j,k,5)+(rho(i,j,k)*s_eng+q(i,j,k,5)*s_rho)*jacob(i,j,k)
      !
    end do
    end do
    end do
    !
  end subroutine src_tbl
  !+-------------------------------------------------------------------+
  !| The end of the subroutine src_tbl.                                |
  !+-------------------------------------------------------------------+
  !+-------------------------------------------------------------------+
  !| This subroutine add a source term to the rsd of the equation to   |
  !| drive channel flow.                                               |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-02-2021: Created by J. Fang @ STFC Daresbury Laboratory        |
  !+-------------------------------------------------------------------+
#ifdef COMB
  subroutine srccomb(timerept)
    !
    use commvar,  only : im,jm,km,numq,num_species,odetype,lcomb
    use commarray,only : qrhs,rho,tmp,spc,jacob
    use thermchem,only : chemrate,wirate
    use parallel, only : ptime 
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    if(odetype(1:2)=='rk' .and. lcomb) then
      do k=0,km
      do j=0,jm
      do i=0,im
        call chemrate(den=rho(i,j,k),tmp=tmp(i,j,k),spc=spc(i,j,k,:))
        qrhs(i,j,k,6:numq)=qrhs(i,j,k,6:numq)+wirate(:)*jacob(i,j,k)
      enddo
      enddo 
      enddo
    endif
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='srccomb', &
                                             timecost=subtime, &
                                              message='SRC term for combustion')
      endif
    endif
    !
  end subroutine srccomb
#endif 
  !+-------------------------------------------------------------------+
  !| this subroutine is to solve the convectional term with upwind     |
  !| biased schemes using Steger-Warming flux splitting scheme.        |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 22-03-2021: Created by J. Fang @ Warrington.                      |
  !| add the round scheme: by Xi Deng.                                 |
  !+-------------------------------------------------------------------+
  subroutine convrsduwd(timerept,physical_halo_rhs,metric_consistent_eps)
    use commcal, only: compact_expanded_mask_enabled
    !
    use commvar,  only: im,jm,km,hm,numq,num_species,num_modequ,       &
                        npdci_base=>npdci,npdcj_base=>npdcj,npdck_base=>npdck, &
                        is_base=>is,ie_base=>ie,js_base=>js,je_base=>je, &
                        ks_base=>ks,ke_base=>ke,gamma,                  &
                        recon_schem,lchardecomp,conschm,bfacmpld,      &
                        nondimen,lcomb
    use commarray,only: q,vel,rho,prs,tmp,spc,dxi,jacob,qrhs,lsolid,   &
                        lshock,crinod
    use flux, only: recons_exp
    use riemann,  only: flux_steger_warming
    use fludyna,  only: sos
    use validation_io, only: write_rhs_validation_snapshot
#ifdef COMB
    use thermchem,only: gammarmix
#endif
    !
    ! arguments
    logical,intent(in),optional :: timerept
    logical,intent(in),optional :: physical_halo_rhs
    logical,intent(in),optional :: metric_consistent_eps
    !
    ! local data
    integer :: i,j,k,iss,iee,jss,jee,kss,kee,nwd
    integer :: is,ie,js,je,ks,ke,npdci,npdcj,npdck
    integer :: m,n,jvar,boundary_row,boundary_side
    real(real_kind) :: eps,gm2,var1,var2,boundary_plus(0:7),boundary_minus(0:7)
    !
    real(real_kind) :: lmda(5),lmdap(5),lmdam(5),gpd(3),REV(5,5),LEV(5,5),     &
               Pmult(5,5),Flcp(1:numq,1:8),Flcm(1:numq,1:8),Fhc(numq)
    !
    real(real_kind), allocatable, dimension(:,:) :: fswp,fswm,Fh
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    logical :: lsh,lso,sson,hdiss,lvar,ldebug,expanded_mask_halo,consistent_eps,coherent_critical
    !
    consistent_eps=h1_metric_eps_candidate
    coherent_critical=numq==5.and..not.lcomb
    if(present(metric_consistent_eps)) consistent_eps=consistent_eps.or.metric_consistent_eps
    is=is_base; ie=ie_base; js=js_base; je=je_base; ks=ks_base; ke=ke_base
    npdci=npdci_base; npdcj=npdcj_base; npdck=npdck_base
    if(present(physical_halo_rhs)) then
      if(physical_halo_rhs) then
        if(.not.nondimen.or.ndims/=3.or.recon_schem/=3.or.hm<4) &
          error stop 'Full-halo boundary RHS requires 3D nondimensional MP7'
        ! Only reconstruction sees a complete stencil. Geometry/MPI ownership
        ! and the default physical closures in commvar remain unchanged.
        is=0; ie=im; js=0; je=jm; ks=0; ke=km
        npdci=3; npdcj=3; npdck=3
      endif
    endif
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    sson=allocated(lshock)
    expanded_mask_halo=compact_expanded_mask_enabled()
    !
    eps=0.04e0_real_kind
    ! gm2=0.5d0/gamma
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! calculating along i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    allocate( fswp(-hm:im+hm,1:numq),fswm(-hm:im+hm,1:numq))
    allocate( Fh(-1:im,1:numq) )
    !
    if(npdci==1) then
      iss=0
      iee=im+hm
    elseif(npdci==2) then
      iss=-hm
      iee=im
    elseif(npdci==3) then
      iss=-hm
      iee=im+hm
    elseif(npdci==4) then
      iss=0
      iee=im
    else
      stop ' !! error 1 @ subroutine convrsduwd'
    endif
    !
    do k=ks,ke
    do j=js,je
      !
      ! flux split by using Steger-Warming method
      !
      call flux_steger_warming( fplus= fswp(iss:iee,:),         &
                                fmius= fswm(iss:iee,:),         &
                                  rho=  rho(iss:iee,j,k),       &
                                  vel=  vel(iss:iee,j,k,:),     &
                                  prs=  prs(iss:iee,j,k),       &
                                  tmp=  tmp(iss:iee,j,k),       &
                                  spc=  spc(iss:iee,j,k,:),     &
                                    q=    q(iss:iee,j,k,:),     &
                                  dxi=  dxi(iss:iee,j,k,1,:),   &
                                jacob=jacob(iss:iee,j,k),metric_consistent_eps=consistent_eps)
      !
      ! End of flux split by using Steger-Warming method
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as i+1/2 construction.
      do i=is-1,ie
        !
        ! if(i==is-1) then
        !   lso=lsolid(i+1,j,k)
        ! elseif(i==ie) then
        !   lso=lsolid(i,j,k)
        ! else
        !   lso=lsolid(i,j,k) .or. lsolid(i+1,j,k)
        ! end if
        !
        ! get value of gamma of this point
        !
        lso=.false.
        !
        if(sson) then
          !
          if(expanded_mask_halo) then
            lsh=lshock(i,j,k).or.lshock(i+1,j,k)
          elseif(i<0) then
            lsh=lshock(i+1,j,k)
          elseif(i+1>im) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i+1,j,k)
          endif
          !
        else
          !
          lsh=.true.
          !
        endif
        !
        if(i<0.and.(.not.coherent_critical.or.npdci_base==1.or.npdci_base==4)) then
          hdiss=crinod(i+1,j,k)
        elseif(i+1>im.and.(.not.coherent_critical.or.npdci_base==2.or.npdci_base==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i+1,j,k)
        endif
        !
        ! hdiss=.true.
        !
        call boundary_interface_position(i,im,npdci,boundary_row,boundary_side)
#ifdef ASTR_BUILD_TESTING
        if(h1_blend_candidate) then
          Fh(i,1:5)=high_order_interface_flux_cpu([i,j,k],1)
          cycle
        endif
#endif
        if(h1_near_candidate.and.boundary_row>=0.and..not.hdiss) then
          Fh(i,1:5)=high_order_interface_flux_cpu([i,j,k],1)
          cycle
        endif
        if(h1_internal_candidate.and.boundary_row<0) lsh=.true.
        if(high_order_boundary_enabled.and.boundary_row>=0.and..not.lsh.and..not.hdiss) then
          do m=1,5
            do n=0,7
              nwd=n
              if(boundary_side==-1) nwd=im-n
              boundary_plus(n)=fswp(nwd,m)
              boundary_minus(n)=fswm(nwd,m)
            enddo
            Fh(i,m)=boundary_mp_flux6(boundary_plus,boundary_row,boundary_side==1)+ &
              boundary_mp_flux6(boundary_minus,boundary_row,boundary_side==-1)
          enddo
          cycle
        endif
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
          !
          ! if(mpirank==0 .and. i==11 .and. j==0 .and. k==0) then
          !   ldebug=.true.
          ! else
          !   ldebug=.false.
          ! endif
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k),prs(i,j,k),q(i,j,k,5),    &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,1,:),     &
                          tmp(i+1,j,k),rho(i+1,j,k), prs(i+1,j,k),q(i+1,j,k,5),  &
                          vel(i+1,j,k,:),spc(i+1,j,k,:),dxi(i+1,j,k,1,:),         &
                          REV,LEV)
          !
          ! if(mpirank==0) call check_LR55_unit(LEV,REV,i,j,k)
          ! if(irk==0) then
          !   Pmult=MatMul(LEV,REV)
          !   print*,'---------------------------------------------------------'
          !   write(*,"(5(F7.4))")Pmult(1,:)
          !   write(*,"(5(F7.4))")Pmult(2,:)
          !   write(*,"(5(F7.4))")Pmult(3,:)
          !   write(*,"(5(F7.4))")Pmult(4,:)
          !   write(*,"(5(F7.4))")Pmult(5,:)
          ! end if
          !
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,8
              !
              ! plus flux
              nwd=iwind8(i,n,iss,iee,'+')
              !
              Flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind8(i,n,iss,iee,'-')
              Flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
          end do
          !
          if(numq>5) then
            !
            do n=1,8
              !
              nwd=iwind8(i,n,iss,iee,'+')
              Flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              nwd=iwind8(i,n,iss,iee,'-')
              Flcm(6:numq,n)=Fswm(nwd,6:numq)
              !
            end do
            !
          endif
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,8
            ! plus flux
            nwd=iwind8(i,n,iss,iee,'+')
            Flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind8(i,n,iss,iee,'-')
            Flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
        endif
        !
        ! Calculating values at i+1/2 using shock-capturing scheme.
        !
        do m=1,numq
          !
          if(hdiss) then
            !
            var1=Flcp(m,4)
            var2=Flcm(m,4)
            !
          else
            !
            var1=recons_exp(   f=Flcp(m,:), inode=i,       &
                             dim=im,        ntype=npdci,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            var2=recons_exp(   f=Flcm(m,:), inode=i,       &
                             dim=im,        ntype=npdci,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
          do m=1,5
            Fh(i,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(i,6:numq)=Fhc(6:numq)
          endif
          !
        else
          Fh(i,1:numq)=Fhc(1:numq)
        endif
        !
      enddo
      
      do i=is,ie
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(i,m)-Fh(i-1,m)
        enddo
        !
      enddo
      !
    enddo
    enddo
    deallocate( Fswp,Fswm,Fh )
    call write_rhs_validation_snapshot('conv_after_x')
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! end of calculation at i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! calculating along j direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(npdcj==1) then
      jss=0
      jee=jm+hm
    elseif(npdcj==2) then
      jss=-hm
      jee=jm
    elseif(npdcj==3) then
      jss=-hm
      jee=jm+hm
    elseif(npdcj==4) then
      jss=0
      jee=jm
    else
      stop ' !! error 2 @ subroutjne convrsduwd'
    endif
    !
    allocate( fswp(-hm:jm+hm,1:numq),fswm(-hm:jm+hm,1:numq))
    allocate( Fh(-1:jm,1:numq) )
    !
    do k=ks,ke
    do i=is,ie
      !
      ! flux split by using Steger-Warming method
      call flux_steger_warming( fplus= fswp(jss:jee,:),         &
                                fmius= fswm(jss:jee,:),         &
                                  rho=  rho(i,jss:jee,k),       &
                                  vel=  vel(i,jss:jee,k,:),     &
                                  prs=  prs(i,jss:jee,k),       &
                                  tmp=  tmp(i,jss:jee,k),       &
                                  spc=  spc(i,jss:jee,k,:),     &
                                    q=    q(i,jss:jee,k,:),     &
                                  dxi=  dxi(i,jss:jee,k,2,:),   &
                                jacob=jacob(i,jss:jee,k),metric_consistent_eps=consistent_eps)
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as i+1/2 construction.
      do j=js-1,je
        !
        lso=.false.
        !
        if(sson) then
          !
          if(expanded_mask_halo) then
            lsh=lshock(i,j,k).or.lshock(i,j+1,k)
          elseif(j<0) then
            lsh=lshock(i,j+1,k)
          elseif(j+1>jm) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i,j+1,k)
          endif
          !
        else
          lsh=.true.
        endif
        !
        if(j<0.and.(.not.coherent_critical.or.npdcj_base==1.or.npdcj_base==4)) then
          hdiss=crinod(i,j+1,k)
        elseif(j+1>jm.and.(.not.coherent_critical.or.npdcj_base==2.or.npdcj_base==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i,j+1,k)
        endif
        !
        ! hdiss=.true.
        !
        ! lchardecomp=.false.
        call boundary_interface_position(j,jm,npdcj,boundary_row,boundary_side)
#ifdef ASTR_BUILD_TESTING
        if(h1_blend_candidate) then
          Fh(j,1:5)=high_order_interface_flux_cpu([i,j,k],2)
          cycle
        endif
#endif
        if(h1_near_candidate.and.boundary_row>=0.and..not.hdiss) then
          Fh(j,1:5)=high_order_interface_flux_cpu([i,j,k],2)
          cycle
        endif
        if(h1_internal_candidate.and.boundary_row<0) lsh=.true.
        if(high_order_boundary_enabled.and.boundary_row>=0.and..not.lsh.and..not.hdiss) then
          do m=1,5
            do n=0,7
              nwd=n
              if(boundary_side==-1) nwd=jm-n
              boundary_plus(n)=fswp(nwd,m)
              boundary_minus(n)=fswm(nwd,m)
            enddo
            Fh(j,m)=boundary_mp_flux6(boundary_plus,boundary_row,boundary_side==1)+ &
              boundary_mp_flux6(boundary_minus,boundary_row,boundary_side==-1)
          enddo
          cycle
        endif
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k),prs(i,j,k),q(i,j,k,5),   &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,2,:),    &
                          tmp(i,j+1,k),rho(i,j+1,k),  prs(i,j+1,k),q(i,j+1,k,5),  &
                          vel(i,j+1,k,:),spc(i,j+1,k,:),dxi(i,j+1,k,2,:),         &
                          REV,LEV)
          !
          ! Pmult=MatMul(LEV,REV)
          !
          ! call check_mat55_unit(Pmult,lvar)
          ! if(irk==0) then
          !   Pmult=MatMul(LEV,REV)
          !   print*,'---------------------------------------------------------'
          !   write(*,"(5(F7.4))")Pmult(1,:)
          !   write(*,"(5(F7.4))")Pmult(2,:)
          !   write(*,"(5(F7.4))")Pmult(3,:)
          !   write(*,"(5(F7.4))")Pmult(4,:)
          !   write(*,"(5(F7.4))")Pmult(5,:)
          ! end if
          !
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,8
              !
              ! plus flux
              nwd=iwind8(j,n,jss,jee,'+')
              Flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind8(j,n,jss,jee,'-')
              Flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
          end do
          !
          if(numq>5) then
            do n=1,8
              nwd=iwind8(j,n,jss,jee,'+')
              Flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              nwd=iwind8(j,n,jss,jee,'-')
              Flcm(6:numq,n)=Fswm(nwd,6:numq)
            end do
          endif
          !
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,8
            ! plus flux
            nwd=iwind8(j,n,jss,jee,'+')
            Flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind8(j,n,jss,jee,'-')
            Flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
        endif
        !
        ! Calculating values at i+1/2 using shock-capturing scheme.
        do m=1,numq
          !
          if(hdiss) then
            !
            var1=Flcp(m,4)
            var2=Flcm(m,4)
            !
          else
            !
            var1=recons_exp(   f=Flcp(m,:), inode=j,       &
                             dim=jm,        ntype=npdcj,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            var2=recons_exp(   f=Flcm(m,:), inode=j,       &
                             dim=jm,        ntype=npdcj,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
          do m=1,5
            Fh(j,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(j,6:numq)=Fhc(6:numq)
          endif
        else
          Fh(j,1:numq)=Fhc(1:numq)
        endif
        !
      enddo
      do j=js,je
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(j,m)-Fh(j-1,m)
        enddo
      enddo
      !
    enddo
    enddo
    deallocate( Fswp,Fswm,Fh )
    call write_rhs_validation_snapshot('conv_after_y')
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! end of calculation at j direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(ndims==3) then
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! calculating along k direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(npdck==1) then
      kss=0
      kee=km+hm
    elseif(npdck==2) then
      kss=-hm
      kee=km
    elseif(npdck==3) then
      kss=-hm
      kee=km+hm
    elseif(npdck==4) then
      kss=0
      kee=km
    else
      stop ' !! error 2 @ subroutkne convrsduwd'
    endif
    !
    allocate( fswp(-hm:km+hm,1:numq),fswm(-hm:km+hm,1:numq))
    allocate( Fh(-1:km,1:numq) )
    !
    do j=js,je
    do i=is,ie
      !
      ! flux split by using Steger-Warming method
      call flux_steger_warming( fplus= fswp(kss:kee,:),         &
                                fmius= fswm(kss:kee,:),         &
                                  rho=  rho(i,j,kss:kee),       &
                                  vel=  vel(i,j,kss:kee,:),     &
                                  prs=  prs(i,j,kss:kee),       &
                                  tmp=  tmp(i,j,kss:kee),       &
                                  spc=  spc(i,j,kss:kee,:),     &
                                    q=    q(i,j,kss:kee,:),     &
                                  dxi=  dxi(i,j,kss:kee,3,:),   &
                                jacob=jacob(i,j,kss:kee),metric_consistent_eps=consistent_eps)
      ! End of flux split by using Steger-Warming method
      !
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as i+1/2 construction.
      do k=ks-1,ke
        !
        ! if(k==ks-1) then
        !   lso=lsolid(i,j,k+1)
        ! elseif(k==ke) then
        !   lso=lsolid(i,j,k)
        ! else
        !   lso=lsolid(i,j,k) .or. lsolid(i,j,k+1)
        ! end if
        
        lso=.false.
        !
        if(sson) then
          !
          if(expanded_mask_halo) then
            lsh=lshock(i,j,k).or.lshock(i,j,k+1)
          elseif(k<0) then
            lsh=lshock(i,j,k+1)
          elseif(k+1>km) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i,j,k+1)
          endif
          !
        else
          lsh=.true.
        endif
        !
        if(k<0.and.(.not.coherent_critical.or.npdck_base==1.or.npdck_base==4)) then
          hdiss=crinod(i,j,k+1)
        elseif(k+1>km.and.(.not.coherent_critical.or.npdck_base==2.or.npdck_base==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i,j,k+1)
        endif
        !
        ! hdiss=.true.
        !
#ifdef ASTR_BUILD_TESTING
        if(h1_blend_candidate) then
          Fh(k,1:5)=high_order_interface_flux_cpu([i,j,k],3)
          cycle
        endif
#endif
        if(h1_internal_candidate) lsh=.true.
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
        ! if(.false.) then
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k), prs(i,j,k), q(i,j,k,5),      &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,3,:),         &
                          tmp(i,j,k+1),rho(i,j,k+1),  prs(i,j,k+1),q(i,j,k+1,5), &
                          vel(i,j,k+1,:),spc(i,j,k+1,:),dxi(i,j,k+1,3,:), &
                          REV,LEV)
          !
          ! if(mpirank==0) call check_LR55_unit(LEV,REV,i,j,k)
          !
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,8
              !
              ! plus flux
              nwd=iwind8(k,n,kss,kee,'+')
              Flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind8(k,n,kss,kee,'-')
              Flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
          end do
          !
          if(numq>5) then
            do n=1,8
              nwd=iwind8(k,n,kss,kee,'+')
              Flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              nwd=iwind8(k,n,kss,kee,'-')
              Flcm(6:numq,n)=Fswm(nwd,6:numq)
            end do
          endif
          !
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,8
            ! plus flux
            nwd=iwind8(k,n,kss,kee,'+')
            Flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind8(k,n,kss,kee,'-')
            Flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
        endif
        !
        ! Calculating values at i+1/2 using shock-capturing scheme.
        do m=1,numq
          !
          if(hdiss) then
            !
            var1=Flcp(m,4)
            var2=Flcm(m,4)
            !
          else
            !
            var1=recons_exp(   f=Flcp(m,:), inode=k,       &
                             dim=km,        ntype=npdck,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            var2=recons_exp(   f=Flcm(m,:), inode=k,       &
                             dim=km,        ntype=npdck,   &
                             reschem=recon_schem,shock=lsh,solid=lso)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp .and. lsh) then
        ! if(lchardecomp) then
        ! if(.false.) then
          do m=1,5
            Fh(k,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(k,6:numq)=Fhc(6:numq)
          endif
        else
          Fh(k,1:numq)=Fhc(1:numq)
        endif
        !
      enddo
      
      do k=ks,ke
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(k,m)-Fh(k-1,m)
        enddo
      enddo
      !
    enddo
    enddo
    deallocate( Fswp,Fswm,Fh )
    call write_rhs_validation_snapshot('conv_after_z')
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! end of calculation at k direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    endif
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='convrsduwd', &
                                             timecost=subtime, &
                                              message='convection term using explicit upwind scheme')
      endif
    endif
#ifdef ASTR_BUILD_TESTING
    call write_h1_inlet_flux_endpoints()
#endif
    !  
    return
    !
  end subroutine convrsduwd

#ifdef ASTR_BUILD_TESTING
  subroutine write_h1_inlet_flux_endpoints()
    use commvar, only: im,jm,km,npdci
    use boundary_high_order, only: h1_strength
    use validation_io, only: rhs_validation_requested,write_rhs_validation_snapshot
    real(real_kind),allocatable :: sample(:,:,:,:)
    real(real_kind) :: smooth_parts(5,3)
    character(16) :: value
    integer :: i,j,k,status
    if(.not.h1_blend_candidate.or..not.rhs_validation_requested()) return
    call get_environment_variable('ASTR_VALIDATION_H1_INLET_FLUX',value,status=status)
    if(status/=0.or.trim(value)/='1') return
    if(npdci/=1.and.npdci/=4) return
    allocate(sample(0:im,0:jm,0:km,26))
    sample=0.e0_real_kind
    ! Only interfaces 0..3 feed the first three inlet-adjacent physical nodes.
    do k=0,km
    do j=1,jm-1
    do i=0,3
      sample(i,j,k,1:5)=high_order_interface_flux_cpu([i,j,k],1,1,smooth_parts)
      sample(i,j,k,6:10)=high_order_interface_flux_cpu([i,j,k],1,2)
      sample(i,j,k,11)=max(h1_strength(i,j,k),h1_strength(i+1,j,k))
      sample(i,j,k,12:16)=smooth_parts(:,1)
      sample(i,j,k,17:21)=smooth_parts(:,2)
      sample(i,j,k,22:26)=smooth_parts(:,3)
    enddo
    enddo
    enddo
    call write_rhs_validation_snapshot('h1_inlet_flux_endpoints',values=sample)
  end subroutine write_h1_inlet_flux_endpoints

  recursive function high_order_interface_flux_cpu(point,axis,reconstruction_mode,smooth_parts) result(value)
#else
  function high_order_interface_flux_cpu(point,axis) result(value)
#endif
    use commvar, only: im,jm,km,npdci,npdcj,npdck,gamma,num_species
    use commarray, only: rho,vel,prs,tmp,spc,q,dxi,jacob,lshock,crinod
    use riemann, only: flux_steger_warming
    use flux, only: recons_exp
    use commcal, only: compact_expanded_mask_enabled
#ifdef ASTR_BUILD_TESTING
    use boundary_high_order, only: h1_strength,h1_inlet_limited_candidate,h1_inlet_compatible_candidate
#endif
    implicit none
    integer,intent(in) :: point(3),axis
#ifdef ASTR_BUILD_TESTING
    integer,intent(in),optional :: reconstruction_mode
    real(real_kind),intent(out),optional :: smooth_parts(5,3)
    real(real_kind) :: polynomial_flux(5)
    real(real_kind),parameter :: inlet_delta7(8)=[-1.e0_real_kind,7.e0_real_kind,-21.e0_real_kind,35.e0_real_kind, &
      -35.e0_real_kind,21.e0_real_kind,-7.e0_real_kind,1.e0_real_kind]
#endif
    real(real_kind) :: value(5),r(16),v(16,3),p(16),t(16),state(16,5),metric(16,3),jac(16), &
      species(16,num_species),plus(16,5),minus(16,5),fp(8),fm(8),char_flux(5),left(5,5),right(5,5)
    integer :: dims(3),types(3),target(3),neighbor(3),node,dim,ntype,row,side,s,wind,index,m
#ifdef ASTR_BUILD_TESTING
    integer :: mode
#else
    integer,parameter :: mode=0
#endif
    real(real_kind) :: theta,high_flux(5),low_flux(5)
    logical :: shock,critical,biased,inlet_compatible
    dims=[im,jm,km]; types=[npdci,npdcj,npdck]
    node=point(axis); dim=dims(axis); ntype=types(axis)
    neighbor=point; neighbor(axis)=neighbor(axis)+1
#ifdef ASTR_BUILD_TESTING
    mode=0
    if(present(reconstruction_mode)) mode=reconstruction_mode
    if(h1_blend_candidate.and.mode==0) then
      if(h1_inlet_limited_candidate.and.axis==1.and.(ntype==1.or.ntype==4).and.node>=0.and.node<=3) then
        value=high_order_interface_flux_cpu(point,axis,2)
        if(present(smooth_parts)) then
          smooth_parts(:,1)=value;smooth_parts(:,2:3)=0.e0_real_kind
        endif
        return
      endif
      target=point
      if(ntype==1.or.ntype==4) target(axis)=max(0,target(axis))
      if(ntype==2.or.ntype==4) neighbor(axis)=min(dim,neighbor(axis))
      theta=max(h1_strength(target(1),target(2),target(3)), &
        h1_strength(neighbor(1),neighbor(2),neighbor(3)))
      if(theta==0.e0_real_kind) then
        value=high_order_interface_flux_cpu(point,axis,1)
      elseif(theta==1.e0_real_kind) then
        value=high_order_interface_flux_cpu(point,axis,2)
      else
        high_flux=high_order_interface_flux_cpu(point,axis,1)
        low_flux=high_order_interface_flux_cpu(point,axis,2)
        value=high_flux+theta*(low_flux-high_flux)
      endif
      if(present(smooth_parts)) then
        smooth_parts(:,1)=value;smooth_parts(:,2:3)=0.e0_real_kind
      endif
      return
    endif
#endif
    if(compact_expanded_mask_enabled()) then
      shock=lshock(point(1),point(2),point(3)).or.lshock(neighbor(1),neighbor(2),neighbor(3))
    elseif(node<0) then
      shock=lshock(neighbor(1),neighbor(2),neighbor(3))
    elseif(node+1>dim) then
      shock=lshock(point(1),point(2),point(3))
    else
      shock=lshock(point(1),point(2),point(3)).or.lshock(neighbor(1),neighbor(2),neighbor(3))
    endif
    target=point
    if(ntype==1.or.ntype==4) target(axis)=max(0,node)
    critical=crinod(target(1),target(2),target(3))
    target=neighbor
    if(ntype==2.or.ntype==4) target(axis)=min(dim,node+1)
    critical=critical.or.crinod(target(1),target(2),target(3))
    call boundary_interface_position(node,dim,ntype,row,side)
    inlet_compatible=.false.
#ifdef ASTR_BUILD_TESTING
    inlet_compatible=h1_inlet_compatible_candidate.and.mode==1.and.axis==1.and. &
      (ntype==1.or.ntype==4).and.node>=0.and.node<=3
#endif
    if(h1_internal_candidate.and.row<0) shock=.true.
    if(h1_near_candidate.and.row>=0) shock=.true.
    if(mode==1) shock=.false.
    if(mode==2) shock=.true.
    biased=row>=0.and.(h1_near_candidate.or..not.shock).and..not.critical
    do wind=0,1
      do s=1,8
        index=node+s-4
        if(wind==1) index=node+5-s
        if(ntype==1.or.ntype==4) index=max(0,index)
        if(ntype==2.or.ntype==4) index=min(dim,index)
        if(biased) then
          index=s-1
          if(side==-1) index=dim-s+1
        endif
        target=point; target(axis)=index
        m=s+8*wind
        r(m)=rho(target(1),target(2),target(3))
        v(m,:)=vel(target(1),target(2),target(3),:)
        p(m)=prs(target(1),target(2),target(3))
        t(m)=tmp(target(1),target(2),target(3))
        state(m,:)=q(target(1),target(2),target(3),1:5)
        metric(m,:)=dxi(target(1),target(2),target(3),axis,:)
        jac(m)=jacob(target(1),target(2),target(3))
        species(m,:)=spc(target(1),target(2),target(3),:)
      enddo
    enddo
    call flux_steger_warming(plus,minus,r,v,p,t,species,state,metric,jac, &
      metric_consistent_eps=h1_metric_eps_candidate)
    if(shock) call chardecomp(tmp(point(1),point(2),point(3)),rho(point(1),point(2),point(3)), &
      prs(point(1),point(2),point(3)),q(point(1),point(2),point(3),5),vel(point(1),point(2),point(3),:), &
      spc(point(1),point(2),point(3),:),dxi(point(1),point(2),point(3),axis,:), &
      tmp(neighbor(1),neighbor(2),neighbor(3)),rho(neighbor(1),neighbor(2),neighbor(3)), &
      prs(neighbor(1),neighbor(2),neighbor(3)),q(neighbor(1),neighbor(2),neighbor(3),5), &
      vel(neighbor(1),neighbor(2),neighbor(3),:),spc(neighbor(1),neighbor(2),neighbor(3),:), &
      dxi(neighbor(1),neighbor(2),neighbor(3),axis,:),right,left)
    do m=1,5
      fp=plus(1:8,m); fm=minus(9:16,m)
      if(shock) then
        do s=1,8
          fp(s)=sum(left(m,:)*plus(s,:))
          fm(s)=sum(left(m,:)*minus(s+8,:))
        enddo
      endif
      if(critical) then
        char_flux(m)=fp(4)+fm(4)
      elseif(inlet_compatible) then
        char_flux(m)=boundary_inlet_flux6(fp,node)
        if(node<3) then
          char_flux(m)=char_flux(m)+boundary_mp_flux6(fm,row,.false.)
        else
          char_flux(m)=char_flux(m)+recons_exp(fm,node,dim,ntype,5,.false.,.false.)
        endif
      elseif(biased) then
        if(h1_near_candidate.and.mode==0) then
          char_flux(m)=boundary_mp_flux6_limited(fp,row,side==1)+boundary_mp_flux6_limited(fm,row,side==-1)
        else
          char_flux(m)=boundary_mp_flux6(fp,row,side==1)+boundary_mp_flux6(fm,row,side==-1)
        endif
      else
        char_flux(m)=recons_exp(fp,node,dim,ntype,5,shock,.false.)+ &
                     recons_exp(fm,node,dim,ntype,5,shock,.false.)
      endif
#ifdef ASTR_BUILD_TESTING
      if(present(smooth_parts)) then
        polynomial_flux(m)=char_flux(m)
        if(biased.and..not.critical) polynomial_flux(m)= &
          boundary_mp_flux6(fp,row,.false.)+boundary_mp_flux6(fm,row,.false.)
        smooth_parts(m,3)=0.e0_real_kind
        if(mode==1.and.axis==1.and.(ntype==1.or.ntype==4).and.node>=0.and.node<=3.and..not.critical) then
          do s=1,8
            smooth_parts(m,3)=smooth_parts(m,3)+inlet_delta7(s)*(fp(s)-fp(node+1))
          enddo
        endif
      endif
#endif
    enddo
    value=char_flux
    if(shock) value=matmul(right,char_flux)
#ifdef ASTR_BUILD_TESTING
    if(present(smooth_parts)) then
      if(shock) polynomial_flux=matmul(right,polynomial_flux)
      smooth_parts(:,1)=polynomial_flux;smooth_parts(:,2)=value-polynomial_flux
    endif
#endif
  end function high_order_interface_flux_cpu

#ifdef ASTR_BUILD_TESTING
#include "h1_stage_budget_cpu.inc"

  subroutine audit_h1_low_order_cpu()
    use commvar, only: im,jm,km,npdci,npdcj,npdck,gamma
    use validation_io, only: h1_low_order_validation_requested,write_rhs_validation_snapshot
    use bc, only: audit_h1_low_boundary_cpu
    real(real_kind),allocatable :: low(:,:,:,:)
    real(real_kind) :: fp(5),fm(5)
    integer :: i,j,k,axis,point(3),left(3),types(3)
    if(.not.h1_low_order_validation_requested()) return
    types=[npdci,npdcj,npdck]
    allocate(low(0:im,0:jm,0:km,5)); low=0.e0_real_kind
    do k=0,km
    do j=0,jm
    do i=0,im
      point=[i,j,k]
      do axis=1,3
        left=point; left(axis)=left(axis)-1
        call audit_h1_low_face_cpu(point,axis,types(axis),fp)
        call audit_h1_low_face_cpu(left,axis,types(axis),fm)
        low(i,j,k,:)=low(i,j,k,:)+fm-fp
      enddo
    enddo
    enddo
    enddo
    call write_rhs_validation_snapshot('lf_raw',values=low)
    call audit_h1_low_boundary_cpu(low)
    call write_rhs_validation_snapshot('lf_complete',values=low)
  end subroutine audit_h1_low_order_cpu

  subroutine audit_h1_low_face_cpu(point,axis,ntype,flux)
    use commvar, only: im,jm,km,gamma
    use commarray, only: q,jacob,dxi
    use boundary_high_order, only: boundary_audit_llf5
    integer,intent(in) :: point(3),axis,ntype
    real(real_kind),intent(out) :: flux(5)
    integer :: left(3),right(3),dims(3)
    real(real_kind) :: metric(3)
    dims=[im,jm,km]; left=point; right=point; right(axis)=right(axis)+1
    if(ntype==1.or.ntype==4) then
      left(axis)=max(0,left(axis)); right(axis)=max(0,right(axis))
    endif
    if(ntype==2.or.ntype==4) then
      left(axis)=min(dims(axis),left(axis)); right(axis)=min(dims(axis),right(axis))
    endif
    metric=.5e0_real_kind*(jacob(left(1),left(2),left(3))*dxi(left(1),left(2),left(3),axis,:)+ &
      jacob(right(1),right(2),right(3))*dxi(right(1),right(2),right(3),axis,:))
    call boundary_audit_llf5(q(left(1),left(2),left(3),1:5),q(right(1),right(2),right(3),1:5),metric,gamma,flux)
    if(.not.all(abs(flux)<=huge(1.e0_real_kind))) then
      print *, 'H1_LOW_FLUX_FAILURE CPU ',mpirank,point,axis,left,right
      print *, q(left(1),left(2),left(3),1:5),q(right(1),right(2),right(3),1:5)
      error stop 'H1 low reference flux is not finite'
    endif
  end subroutine audit_h1_low_face_cpu
#endif

  subroutine high_order_boundary_face_convection()
    use commvar, only: im,jm,km,npdci,npdcj
    implicit none
    integer :: i,j,k
    if(npdci==2.or.npdci==4) then
      do k=0,km
        do j=0,jm
          if((npdcj==1.or.npdcj==4).and.j==0) cycle
          call high_order_boundary_face_node([im,j,k])
        enddo
      enddo
    endif
    if(npdcj==2.or.npdcj==4) then
      do k=0,km
        do i=0,im
          if((npdci==1.or.npdci==4).and.i==0) cycle
          if((npdci==2.or.npdci==4).and.i==im) cycle
          call high_order_boundary_face_node([i,jm,k])
        enddo
      enddo
    endif
  end subroutine high_order_boundary_face_convection

  subroutine high_order_boundary_face_node(point)
    use commvar, only: im,jm,km,npdci,npdcj
    use commarray, only: qrhs
    use bc, only: high_order_normal_terms
    implicit none
    integer,intent(in) :: point(3)
    integer :: axis,target(3)
    real(real_kind) :: total(5),fp(5),fm(5),normal_derivative(5),rest(5)
    logical :: normal_face
    total=0.e0_real_kind
    do axis=1,3
      normal_face=(axis==1.and.point(1)==im.and.(npdci==2.or.npdci==4)).or. &
                  (axis==2.and.point(2)==jm.and.(npdcj==2.or.npdcj==4))
      if(normal_face) then
        call high_order_normal_terms(point,axis,normal_derivative,rest)
        total=total+normal_derivative
      else
        fp=high_order_interface_flux_cpu(point,axis)
        target=point; target(axis)=target(axis)-1
        fm=high_order_interface_flux_cpu(target,axis)
        total=total+fp-fm
      endif
    enddo
    qrhs(point(1),point(2),point(3),1:5)=total
  end subroutine high_order_boundary_face_node
  !+-------------------------------------------------------------------+
  !| The end of the subroutine convrsduwd.                             |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| this function is to retune the i in a scheme's stencile.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 25-06-2022: Finished by J. Fang @ Warrington.                     |
  !+-------------------------------------------------------------------+
  pure integer function iwind8(i,n,imin,imax,dir)
    !
    integer,intent(in) :: i,n,imin,imax
    character(len=*),intent(in) :: dir
    !
    if(dir=='+') then
      !
      iwind8=i+n-4
      !
      if(iwind8<imin) iwind8=imin
      if(iwind8>imax) iwind8=imax
      !
    elseif(dir=='-') then
      !
      iwind8=i+5-n
      !
      if(iwind8<imin) iwind8=imin
      if(iwind8>imax) iwind8=imax
      !
    endif
    !
  end function iwind8
  !
  pure integer function iwind6(i,n,imin,imax,dir)
    !
    integer,intent(in) :: i,n,imin,imax
    character(len=*),intent(in) :: dir
    !
    if(dir=='+') then
      !
      iwind6=i+n-3
      !
      if(iwind6<imin) iwind6=imin
      if(iwind6>imax) iwind6=imax
      !
    elseif(dir=='-') then
      !
      iwind6=i+4-n
      !
      if(iwind6<imin) iwind6=imin
      if(iwind6>imax) iwind6=imax
      !
    endif
    !
  end function iwind6
  !+-------------------------------------------------------------------+
  !| The end of the function iwind.                                    |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| this subroutine is to solve the convectional term with compact    |
  !| MP schemes using Steger-Warming flux splitting scheme.            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 22-03-2021: Created by J. Fang @ Warrington.                      |
  !| 15-02-2022: Finished by J. Fang @ Warrington.                     |
  !+-------------------------------------------------------------------+
  subroutine convrsdcmp(timerept)
    !
    use commvar,  only: im,jm,km,hm,numq,                              &
                        npdci,npdcj,npdck,is,ie,js,je,ks,ke,gamma,     &
                        recon_schem,lchardecomp,conschm,lcomb
    use commarray,only: q,vel,rho,prs,tmp,spc,dxi,jacob,qrhs,lshock,crinod
    use flux,     only: flux_compact,mplimiter,recons, &
                        flux_uw_i,flux_dw_i,flux_uw_j,flux_dw_j,flux_uw_k,flux_dw_k
    use comsolver,only: alfa_con,uci,ucj,uck,bci,bcj,bck
    use riemann,  only: flux_steger_warming
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k,iss,iee,jss,jee,kss,kee,nwd
    integer :: m,n,jvar
    real(real_kind) :: eps,gm2,var1,var2
    !
    real(real_kind) :: lmda(5),lmdap(5),lmdam(5),gpd(3),REV(5,5),LEV(5,5),     &
               Flcp(1:numq,1:5),Flcm(1:numq,1:5),Fhc(1:numq),          &
               fhcpc(1:numq),fhcmc(1:numq)
    !
    real(real_kind), allocatable, dimension(:,:) :: fswp,fswm,fhcp,fhcm,Fh
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    logical :: lsh,sson,hdiss,coherent_critical
    !
    coherent_critical=numq==5.and..not.lcomb
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    sson=allocated(lshock)
    !
    eps=0.04e0_real_kind
    gm2=0.5e0_real_kind/gamma
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! calculating along i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    allocate( fswp(-hm:im+hm,1:numq),fswm(-hm:im+hm,1:numq),           &
              fhcp(-1:im,1:numq),    fhcm(-1:im,1:numq) )
    allocate( Fh(-1:im,1:numq) )
    !
    if(npdci==1) then
      iss=0
      iee=im+hm
    elseif(npdci==2) then
      iss=-hm
      iee=im
    elseif(npdci==3) then
      iss=-hm
      iee=im+hm
    elseif(npdci==4) then
      iss=0
      iee=im
    else
      stop ' !! error 1 @ subroutine convrsdcmp'
    endif
    !
    do k=ks,ke
    do j=js,je
      !
      ! flux split by using Steger-Warming method
      call flux_steger_warming( fplus= fswp(iss:iee,:),         &
                                fmius= fswm(iss:iee,:),         &
                                  rho=  rho(iss:iee,j,k),       &
                                  vel=  vel(iss:iee,j,k,:),     &
                                  prs=  prs(iss:iee,j,k),       &
                                  tmp=  tmp(iss:iee,j,k),       &
                                  spc=  spc(iss:iee,j,k,:),     &
                                    q=    q(iss:iee,j,k,:),     &
                                  dxi=  dxi(iss:iee,j,k,1,:),   &
                                jacob=jacob(iss:iee,j,k))
      ! End of flux split by using Steger-Warming method
      !
      ! calculating interface flux using compact upwind scheme ay i+1/2
      do jvar=1,numq
        fhcp(:,jvar)=flux_compact(asolver=flux_uw_i,f=fswp(:,jvar),dim=im)
        fhcm(:,jvar)=flux_compact(asolver=flux_dw_i,f=fswm(:,jvar),dim=im)
        ! fhcp(:,jvar)=recons(fswp(:,jvar),conschm,npdci,im,alfa_con,uci,windir='+')
        ! fhcm(:,jvar)=recons(fswm(:,jvar),conschm,npdci,im,alfa_con,bci,windir='-')
      enddo
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as i+1/2 construction.
      do i=is-1,ie
        !
        if(lchardecomp) then
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k),prs(i,j,k),q(i,j,k,5),      &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,1,:),       &
                          tmp(i+1,j,k),rho(i+1,j,k),  prs(i+1,j,k),q(i+1,j,k,5),& 
                          vel(i+1,j,k,:),spc(i+1,j,k,:),dxi(i+1,j,k,1,:), &
                          REV,LEV)
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,5
              ! plus flux
              nwd=iwind6(i,n,iss,iee,'+')
              !
              flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind6(i,n,iss,iee,'-')
              flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
            fhcpc(m)=LEV(m,1)*fhcp(i,1)+                        &
                     LEV(m,2)*fhcp(i,2)+                        &
                     LEV(m,3)*fhcp(i,3)+                        &
                     LEV(m,4)*fhcp(i,4)+                        &
                     LEV(m,5)*fhcp(i,5)
            !
            fhcmc(m)=LEV(m,1)*fhcm(i,1)+                        &
                     LEV(m,2)*fhcm(i,2)+                        &
                     LEV(m,3)*fhcm(i,3)+                        &
                     LEV(m,4)*fhcm(i,4)+                        &
                     LEV(m,5)*fhcm(i,5)
            !
          end do
          !
          if(numq>5) then
            !
            do n=1,5
              ! plus flux
              nwd=iwind6(i,n,iss,iee,'+')
              flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              ! minus flux
              nwd=iwind6(i,n,iss,iee,'-')
              flcm(6:numq,n)=Fswm(nwd,6:numq)
            end do
            !
            fhcpc(6:numq)=fhcp(i,6:numq)
            fhcmc(6:numq)=fhcm(i,6:numq)
            !
          endif
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,5
            ! plus flux
            nwd=iwind6(i,n,iss,iee,'+')
            flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind6(i,n,iss,iee,'-')
            flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
          fhcpc(1:numq)=fhcp(i,1:numq)
          fhcmc(1:numq)=fhcm(i,1:numq)
          !
        endif
        !
        ! Calculating values at i+1/2 using shock-capturing scheme.
        !
        if(sson) then
          !
          if(i<0) then
            lsh=lshock(i+1,j,k)
          elseif(i+1>im) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i+1,j,k)
          endif
          !
        else
          !
          lsh=.true.
          !
        endif
        !
        if(i<0.and.(.not.coherent_critical.or.npdci==1.or.npdci==4)) then
          hdiss=crinod(i+1,j,k)
        elseif(i+1>im.and.(.not.coherent_critical.or.npdci==2.or.npdci==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i+1,j,k)
        endif
        !
        do m=1,numq
          !
          if(hdiss) then
            !
            var1=flcp(m,4)
            var2=flcm(m,4)
            !
          else
            !
            var1=mplimiter(flcp(m,1:5),fhcpc(m),shock=lsh,inode=i,   &
                                                   dim=im,ntype=npdci)
            var2=mplimiter(flcm(m,1:5),fhcmc(m),shock=lsh,inode=i,   &
                                                   dim=im,ntype=npdci)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp) then
          do m=1,5
            Fh(i,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(i,6:numq)=Fhc(6:numq)
          endif
          !
        else
          Fh(i,1:numq)=Fhc(1:numq)
        endif
        !
      enddo
      
      do i=is,ie
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(i,m)-Fh(i-1,m)
        enddo
      enddo
      !
    enddo
    enddo
    deallocate( fswp,fswm,fhcp,fhcm,Fh )
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! end of calculation at i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(ndims==1) return
    !
    if(npdcj==1) then
      jss=0
      jee=jm+hm
    elseif(npdcj==2) then
      jss=-hm
      jee=jm
    elseif(npdcj==3) then
      jss=-hm
      jee=jm+hm
    elseif(npdcj==4) then
      jss=0
      jee=jm
    else
      stop ' !! error 2 @ subroutjne convrsdcmp'
    endif
    !
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! ! calculating along j direction
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    allocate( fswp(-hm:jm+hm,1:numq),fswm(-hm:jm+hm,1:numq),           &
              fhcp(-1:jm,1:numq),    fhcm(-1:jm,1:numq) )
    allocate( Fh(-1:jm,1:numq) )
    !
    do k=ks,ke
    do i=is,ie
      !
      ! flux split by using Steger-Warming method
      call flux_steger_warming( fplus= fswp(jss:jee,:),         &
                                fmius= fswm(jss:jee,:),         &
                                  rho=  rho(i,jss:jee,k),       &
                                  vel=  vel(i,jss:jee,k,:),     &
                                  prs=  prs(i,jss:jee,k),       &
                                  tmp=  tmp(i,jss:jee,k),       &
                                  spc=  spc(i,jss:jee,k,:),     &
                                    q=    q(i,jss:jee,k,:),     &
                                  dxi=  dxi(i,jss:jee,k,2,:),   &
                                jacob=jacob(i,jss:jee,k))
      ! End of flux split by using Steger-Warming method
      !
      ! calculating interface flux using compact upwind scheme ay j+1/2
      do jvar=1,numq
        fhcp(:,jvar)=flux_compact(asolver=flux_uw_j,f=fswp(:,jvar),dim=jm)
        fhcm(:,jvar)=flux_compact(asolver=flux_dw_j,f=fswm(:,jvar),dim=jm)
        ! fhcp(:,jvar)=recons(fswp(:,jvar),conschm,npdcj,jm,alfa_con,ucj,windir='+')
        ! fhcm(:,jvar)=recons(fswm(:,jvar),conschm,npdcj,jm,alfa_con,bcj,windir='-')
      enddo
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as i+1/2 construction.
      do j=js-1,je
        !
        if(lchardecomp) then
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k),prs(i,j,k),q(i,j,k,5),      &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,2,:),       &
                          tmp(i,j+1,k),rho(i,j+1,k),  prs(i,j+1,k),q(i,j+1,k,5), &
                          vel(i,j+1,k,:),spc(i,j+1,k,:),dxi(i,j+1,k,2,:),        &
                          REV,LEV)
          !
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,5
              ! plus flux 
              nwd=iwind6(j,n,jss,jee,'+')
              flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind6(j,n,jss,jee,'-')
              flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
            fhcpc(m)=LEV(m,1)*fhcp(j,1)+                        &
                     LEV(m,2)*fhcp(j,2)+                        &
                     LEV(m,3)*fhcp(j,3)+                        &
                     LEV(m,4)*fhcp(j,4)+                        &
                     LEV(m,5)*fhcp(j,5)
            !
            fhcmc(m)=LEV(m,1)*fhcm(j,1)+                        &
                     LEV(m,2)*fhcm(j,2)+                        &
                     LEV(m,3)*fhcm(j,3)+                        &
                     LEV(m,4)*fhcm(j,4)+                        &
                     LEV(m,5)*fhcm(j,5)
            !
          end do
          !
          if(numq>5) then
            !
            do n=1,5
              ! plus flux 
              nwd=iwind6(j,n,jss,jee,'+')
              flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              ! minus flux
              nwd=iwind6(j,n,jss,jee,'-')
              flcm(6:numq,n)=Fswm(nwd,6:numq)
            enddo
            !
            fhcpc(6:numq)=fhcp(j,6:numq)
            fhcmc(6:numq)=fhcm(j,6:numq)
            !
          endif
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,5
            ! plus flux
            nwd=iwind6(j,n,jss,jee,'+')
            flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind6(j,n,jss,jee,'-')
            flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
          fhcpc(1:numq)=fhcp(j,1:numq)
          fhcmc(1:numq)=fhcm(j,1:numq)
          !
        endif
        !
        ! Calculating values at j+1/2 using shock-capturing scheme.
        !
        if(sson) then
          !
          if(j<0) then
            lsh=lshock(i,j+1,k)
          elseif(j+1>jm) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i,j+1,k)
          endif
          !
        else
          lsh=.true.
        endif
        !
        if(j<0.and.(.not.coherent_critical.or.npdcj==1.or.npdcj==4)) then
          hdiss=crinod(i,j+1,k)
        elseif(j+1>jm.and.(.not.coherent_critical.or.npdcj==2.or.npdcj==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i,j+1,k)
        endif
        !
        do m=1,5
          !
          if(hdiss) then
            !
            var1=flcp(m,4)
            var2=flcm(m,4)
            !
          else
            !
            var1=mplimiter(flcp(m,1:5),fhcpc(m),shock=lsh,inode=j,   &
                                                   dim=jm,ntype=npdcj)
            var2=mplimiter(flcm(m,1:5),fhcmc(m),shock=lsh,inode=j,   &
                                                   dim=jm,ntype=npdcj)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp) then
          do m=1,5
            Fh(j,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(j,6:numq)=Fhc(6:numq)
          endif
          !
        else
          Fh(j,1:numq)=Fhc(1:numq)
        endif
        !
        !
      enddo
      !
      do j=js,je
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(j,m)-Fh(j-1,m)
        enddo
      enddo
      !
    enddo
    enddo
    deallocate( fswp,fswm,fhcp,fhcm,Fh )
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! ! end of calculation at j direction
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(ndims==2) return
    !
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! ! calculating along k direction
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(npdck==1) then
      kss=0
      kee=km+hm
    elseif(npdck==2) then
      kss=-hm
      kee=km
    elseif(npdck==3) then
      kss=-hm
      kee=km+hm
    elseif(npdck==4) then
      kss=0
      kee=km
    else
      stop ' !! error 2 @ subroutine convrsdcmp'
    endif
    !
    allocate( fswp(-hm:km+hm,1:numq),fswm(-hm:km+hm,1:numq),           &
              fhcp(-1:km,1:numq),    fhcm(-1:km,1:numq) )
    allocate( Fh(-1:km,1:numq) )
    !
    do j=js,je
    do i=is,ie
      !
      ! flux split by using Steger-Warming method
      call flux_steger_warming( fplus= fswp(kss:kee,:),         &
                                fmius= fswm(kss:kee,:),         &
                                  rho=  rho(i,j,kss:kee),       &
                                  vel=  vel(i,j,kss:kee,:),     &
                                  prs=  prs(i,j,kss:kee),       &
                                  tmp=  tmp(i,j,kss:kee),       &
                                  spc=  spc(i,j,kss:kee,:),     &
                                    q=    q(i,j,kss:kee,:),     &
                                  dxi=  dxi(i,j,kss:kee,3,:),   &
                                jacob=jacob(i,j,kss:kee))
      ! End of flux split by using Steger-Warming method
      !
      ! calculating interface flux using compact upwind scheme ay k+1/2
      do jvar=1,numq
        fhcp(:,jvar)=flux_compact(asolver=flux_uw_k,f=fswp(:,jvar),dim=km)
        fhcm(:,jvar)=flux_compact(asolver=flux_dw_k,f=fswm(:,jvar),dim=km)
        ! fhcp(:,jvar)=recons(fswp(:,jvar),conschm,npdck,km,alfa_con,uck,windir='+')
        ! fhcm(:,jvar)=recons(fswm(:,jvar),conschm,npdck,km,alfa_con,bck,windir='-')
      enddo
      !
      ! Calculating Matrix of Left and Right eigenvectors using Roe 
      ! Average and flux split as well as k+1/2 construction.
      do k=ks-1,ke
        !
        if(lchardecomp) then
          !
          call chardecomp(tmp(i,j,k),rho(i,j,k),    prs(i,j,k),  q(i,j,k,5),      &
                          vel(i,j,k,:),  spc(i,j,k,:),dxi(i,j,k,3,:),             &
                          tmp(i,j,k+1),rho(i,j,k+1),  prs(i,j,k+1),q(i,j,k+1,5),  &
                          vel(i,j,k+1,:),spc(i,j,k+1,:),dxi(i,j,k+1,3,:),REV,LEV)
          !
          ! Project to characteristic space using local eigenvector
          do m=1,5
            !
            do n=1,5
              ! plus flux
              nwd=iwind6(k,n,kss,kee,'+')
              flcp(m,n)=LEV(m,1)*Fswp(nwd,1)+                        &
                        LEV(m,2)*Fswp(nwd,2)+                        &
                        LEV(m,3)*Fswp(nwd,3)+                        &
                        LEV(m,4)*Fswp(nwd,4)+                        &
                        LEV(m,5)*Fswp(nwd,5)
              !
              ! minus flux
              nwd=iwind6(k,n,kss,kee,'-')
              flcm(m,n)=LEV(m,1)*Fswm(nwd,1)+                        &
                        LEV(m,2)*Fswm(nwd,2)+                        &
                        LEV(m,3)*Fswm(nwd,3)+                        &
                        LEV(m,4)*Fswm(nwd,4)+                        &
                        LEV(m,5)*Fswm(nwd,5)
            end do
            !
            fhcpc(m)=LEV(m,1)*fhcp(k,1)+                        &
                     LEV(m,2)*fhcp(k,2)+                        &
                     LEV(m,3)*fhcp(k,3)+                        &
                     LEV(m,4)*fhcp(k,4)+                        &
                     LEV(m,5)*fhcp(k,5)
            !
            fhcmc(m)=LEV(m,1)*fhcm(k,1)+                        &
                     LEV(m,2)*fhcm(k,2)+                        &
                     LEV(m,3)*fhcm(k,3)+                        &
                     LEV(m,4)*fhcm(k,4)+                        &
                     LEV(m,5)*fhcm(k,5)
            !
          end do
          !
          if(numq>5) then
            !
            do n=1,5
              ! plus flux
              nwd=iwind6(k,n,kss,kee,'+')
              flcp(6:numq,n)=Fswp(nwd,6:numq)
              !
              ! minus flux
              nwd=iwind6(k,n,kss,kee,'-')
              flcm(6:numq,n)=Fswm(nwd,6:numq)
            enddo
            !
            fhcpc(6:numq)=fhcp(k,6:numq)
            fhcmc(6:numq)=fhcm(k,6:numq)
            !
          endif
          ! End of characteristic decomposition.
          !
        else
          ! No characteristic decomposition
          !
          do n=1,5
            ! plus flux
            nwd=iwind6(k,n,kss,kee,'+')
            flcp(1:numq,n)=Fswp(nwd,1:numq)
            !
            ! minus flux
            nwd=iwind6(k,n,kss,kee,'-')
            flcm(1:numq,n)=Fswm(nwd,1:numq)
          end do
          !
          fhcpc(1:numq)=fhcp(k,1:numq)
          fhcmc(1:numq)=fhcm(k,1:numq)
          !
        endif
        !
        ! Calculating values at k+1/2 using shock-capturing scheme.
        !
        if(sson) then
          !
          if(k<0) then
            lsh=lshock(i,j,k+1)
          elseif(k+1>km) then
            lsh=lshock(i,j,k)
          else
            lsh=lshock(i,j,k) .or. lshock(i,j,k+1)
          endif
          !
        else
          lsh=.true.
        endif
        !
        if(k<0.and.(.not.coherent_critical.or.npdck==1.or.npdck==4)) then
          hdiss=crinod(i,j,k+1)
        elseif(k+1>km.and.(.not.coherent_critical.or.npdck==2.or.npdck==4)) then
          hdiss=crinod(i,j,k)
        else
          hdiss=crinod(i,j,k) .or. crinod(i,j,k+1)
        endif
        !
        do m=1,5
          !
          if(hdiss) then
            !
            var1=flcp(m,4)
            var2=flcm(m,4)
            !
          else
            !
            var1=mplimiter(flcp(m,1:5),fhcpc(m),shock=lsh,inode=k,   &
                                                   dim=km,ntype=npdck)
            var2=mplimiter(flcm(m,1:5),fhcmc(m),shock=lsh,inode=k,   &
                                                   dim=km,ntype=npdck)
            !
          endif
          !
          Fhc(m)=var1+var2
          !
        enddo
        !
        if(lchardecomp) then
          !
          do m=1,5
            Fh(k,m)=REV(m,1)*Fhc(1)+REV(m,2)*Fhc(2)+REV(m,3)*Fhc(3)+   &
                    REV(m,4)*Fhc(4)+REV(m,5)*Fhc(5) 
          end do
          !
          if(numq>5) then
            Fh(k,6:numq)=Fhc(6:numq)
          endif
          !
        else
          Fh(k,1:numq)=Fhc(1:numq)
        endif
        !
      enddo
      !
      do k=ks,ke
        do m=1,numq
          qrhs(i,j,k,m)=qrhs(i,j,k,m)+Fh(k,m)-Fh(k-1,m)
        enddo
      enddo
      !
    enddo
    enddo
    !
    deallocate( fswp,fswm,fhcp,fhcm,Fh )
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! ! end of calculation at k direction
    ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='convrsdcmp', &
                                             timecost=subtime, &
                                              message='convection term using compact upwind scheme')
      endif
    endif
    !
    return
    !
  end subroutine convrsdcmp
  !+-------------------------------------------------------------------+
  !| The end of the subroutine convrsdcmp.                             |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| this subroutine is to return left or right matrix of              |
  !| characteristc vectpr                                              |
  !+-------------------------------------------------------------------+
  !| ref1: J. Wang, S. Pan, X. Y. Hu, and N. A. Adams, Partial         |
  !| characteristic decomposition for multi-species Euler equations,   |
  !| Comput. Fluids 181, 364, (2019).                                  |
  !| ref2: R. P. Fedkiw, B. Merriman, and S. Osher, High accuracy      |
  !| numerical methods for thermally perfect gas flows with chemistry, |
  !| Journal of Computational Physics 132, 175-190, (1997).            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 22-03-2021: Created by J. Fang @ Warrington.                      |
  !| 28-02-2023: Modified to adapt multi-species equations.            |
  !+-------------------------------------------------------------------+
  subroutine chardecomp(tmp_l,ro_l,p_l,E_l,vel_l,spc_l,ddi_l,             &
                        tmp_r,ro_r,p_r,E_r,vel_r,spc_r,ddi_r,REV,LEV,debug)
    !
    use commvar, only: gamma,num_species
#ifdef COMB
    use thermchem,only:aceval,temperature_calc,gammarmix
#endif
    !
    real(real_kind),intent(in) :: tmp_l,ro_l,p_l,E_l,vel_l(3),ddi_l(3),       &
                          tmp_r,ro_r,p_r,E_r,vel_r(3),ddi_r(3)
    real(real_kind),intent(in) :: spc_l(:),spc_r(:)
    real(real_kind),intent(out) :: REV(5,5),LEV(5,5)
    !
    logical,optional,intent(in) :: debug
    !
    ! local data
    real(real_kind),parameter :: rero=1.e-12_real_kind
    real(real_kind) :: WRoe,WRoe1,u1Roe,u2Roe,u3Roe,HL,HR,HRoe,CssRoe,        &
               KRoe,ugp,rcs,var1,var2,var3,var4,rgp,gpd(3),           &
               ee_L,ee_R,eeRoe,tmpRoe,roRoe,b1,b2
    real(real_kind) :: spcRoe(num_species),gamavg,gamL,gamR,CssL,CssR,KL,KR
    logical :: ldebug
    !
    if(present(debug)) then
      ldebug=debug
    else
      ldebug=.false.
    endif
    !
    roRoe=sqrt(ro_l*ro_R)
    !
    WRoe=sqrt(ro_l)/(sqrt(ro_l)+sqrt(ro_r))
    WRoe1=1.e0_real_kind-WRoe
    u1Roe=WRoe*vel_l(1)+WRoe1*vel_r(1)
    u2Roe=WRoe*vel_l(2)+WRoe1*vel_r(2)
    u3Roe=WRoe*vel_l(3)+WRoe1*vel_r(3)
    !
    KRoe=0.5e0_real_kind*(u1Roe*u1Roe+u2Roe*u2Roe+u3Roe*u3Roe)
    KL=0.5e0_real_kind*(vel_l(1)*vel_l(1)+vel_l(2)*vel_l(2)+vel_l(3)*vel_l(3))
    KR=0.5e0_real_kind*(vel_r(1)*vel_r(1)+vel_r(2)*vel_r(2)+vel_r(3)*vel_r(3))
    !
#ifdef COMB
    gamL = gammarmix(tmp_l,spc_l(:))
    gamR = gammarmix(tmp_r,spc_r(:))
    gamavg=0.5e0_real_kind*(gamL+gamR)
    !
    call aceval(tmp_l,spc_l(:),CssL)
    call aceval(tmp_R,spc_R(:),CssR)

    HL=CssL*CssL/(gamL-1.e0_real_kind)+KL
    HR=CssR*CssR/(gamR-1.e0_real_kind)+KR
    HRoe=WRoe*HL+WRoe1*HR

    CssRoe=sqrt((gamavg-1.e0_real_kind)*(HRoe-KRoe))
#else
    HL=(E_l+p_l)/ro_l
    HR=(E_r+p_r)/ro_r
    HRoe=WRoe*HL+WRoe1*HR
    CssRoe=sqrt((gamma-1.e0_real_kind)*(HRoe-KRoe))
#endif
    !
    rcs=1.e0_real_kind/CssRoe
    !
    ! print*,' ** CssRoe:',CssRoe
    !
    var1=0.5e0_real_kind*(ddi_l(1)+ddi_r(1))
    var2=0.5e0_real_kind*(ddi_l(2)+ddi_r(2))
    var3=0.5e0_real_kind*(ddi_l(3)+ddi_r(3))
    var4=1.e0_real_kind/sqrt(var1*var1+var2*var2+var3*var3)
    !
    gpd(1)=var1*var4
    gpd(2)=var2*var4
    gpd(3)=var3*var4
    !
    ugp=u1Roe*gpd(1)+u2Roe*gpd(2)+u3Roe*gpd(3)
    !
    ! Calculating Left and Right eigenvectors
    b1=(gamma-1.e0_real_kind)/(CssRoe*CssRoe)
    ! b2=b1*KRoe
    b2=1.e0_real_kind+2.e0_real_kind*b1*KRoe-b1*HRoe
    !
    LEV(1,1)= 0.5e0_real_kind*(b2+ugp*rcs)
    LEV(1,2)=-0.5e0_real_kind*(b1*u1Roe+gpd(1)*rcs)
    LEV(1,3)=-0.5e0_real_kind*(b1*u2Roe+gpd(2)*rcs)
    LEV(1,4)=-0.5e0_real_kind*(b1*u3Roe+gpd(3)*rcs)
    LEV(1,5)= 0.5e0_real_kind*b1
    !
    REV(1,1)=1.e0_real_kind
    REV(2,1)=u1Roe-CssRoe*gpd(1)
    REV(3,1)=u2Roe-CssRoe*gpd(2)
    REV(4,1)=u3Roe-CssRoe*gpd(3)
    REV(5,1)=HRoe-ugp*CssRoe
    !
    LEV(2,1)=1.e0_real_kind-b2
    LEV(2,2)=b1*u1Roe
    LEV(2,3)=b1*u2Roe
    LEV(2,4)=b1*u3Roe
    LEV(2,5)=-b1
    !
    REV(1,2)=1.e0_real_kind
    REV(2,2)=u1Roe
    REV(3,2)=u2Roe
    REV(4,2)=u3Roe
    REV(5,2)=HRoe-1.e0_real_kind/b1
    !
    if(abs(var1)>rero) then
      rgp=1.e0_real_kind/gpd(1)
      !
      LEV(3,1)=(ugp*gpd(2)-u2Roe)*rgp
      LEV(3,2)=-gpd(2)
      LEV(3,3)=(1.e0_real_kind-gpd(2)*gpd(2))*rgp
      LEV(3,4)=-gpd(2)*gpd(3)*rgp
      LEV(3,5)=0.e0_real_kind
      !
      LEV(4,1)=(ugp*gpd(3)-u3Roe)*rgp
      LEV(4,2)=-gpd(3)
      LEV(4,3)=-gpd(2)*gpd(3)*rgp
      LEV(4,4)=(1.e0_real_kind-gpd(3)*gpd(3))*rgp
      LEV(4,5)=0.e0_real_kind
      !
      REV(1,3)=0.e0_real_kind
      REV(2,3)=-gpd(2)
      REV(3,3)= gpd(1)
      REV(4,3)=0.e0_real_kind
      REV(5,3)=u2Roe*gpd(1)-u1Roe*gpd(2)
      !
      REV(1,4)=0.e0_real_kind
      REV(2,4)=-gpd(3)
      REV(3,4)= 0.e0_real_kind
      REV(4,4)= gpd(1)
      REV(5,4)=u3Roe*gpd(1)-u1Roe*gpd(3)
      !
    elseif(abs(var2)>rero) then
      rgp=1.e0_real_kind/gpd(2)
      !
      LEV(3,1)=(ugp*gpd(1)-u1Roe)*rgp
      LEV(3,2)=(1.e0_real_kind-gpd(1)*gpd(1))*rgp
      LEV(3,3)=-gpd(1)
      LEV(3,4)=-gpd(1)*gpd(3)*rgp
      LEV(3,5)=0.e0_real_kind
      !
      LEV(4,1)=(ugp*gpd(3)-u3Roe)*rgp
      LEV(4,2)=-gpd(1)*gpd(3)*rgp
      LEV(4,3)=-gpd(3)
      LEV(4,4)=(1.e0_real_kind-gpd(3)*gpd(3))*rgp
      LEV(4,5)=0.e0_real_kind
      !
      REV(1,3)=0.e0_real_kind
      REV(2,3)= gpd(2)
      REV(3,3)=-gpd(1)
      REV(4,3)=0.e0_real_kind
      REV(5,3)=u1Roe*gpd(2)-u2Roe*gpd(1)
      !
      REV(1,4)=0.e0_real_kind
      REV(2,4)=0.e0_real_kind
      REV(3,4)=-gpd(3)
      REV(4,4)= gpd(2)
      REV(5,4)=u3Roe*gpd(2)-u2Roe*gpd(3)
      !
    elseif(abs(var3)>rero) then
      rgp=1.e0_real_kind/gpd(3)
      !
      LEV(3,1)=(ugp*gpd(1)-u1Roe)*rgp
      LEV(3,2)=(1.e0_real_kind-gpd(1)*gpd(1))*rgp
      LEV(3,3)=-gpd(1)*gpd(2)*rgp
      LEV(3,4)=-gpd(1)
      LEV(3,5)=0.e0_real_kind
      !
      LEV(4,1)=(ugp*gpd(2)-u2Roe)*rgp
      LEV(4,2)=-gpd(1)*gpd(2)*rgp
      LEV(4,3)=(1.e0_real_kind-gpd(2)*gpd(2))*rgp
      LEV(4,4)=-gpd(2)
      LEV(4,5)=0.e0_real_kind
      !
      REV(1,3)=0.e0_real_kind
      REV(2,3)= gpd(3)
      REV(3,3)=0.e0_real_kind
      REV(4,3)=-gpd(1)
      REV(5,3)=u1Roe*gpd(3)-u3Roe*gpd(1)
      !
      REV(1,4)=0.e0_real_kind
      REV(2,4)=0.e0_real_kind
      REV(3,4)= gpd(3)
      REV(4,4)=-gpd(2)
      REV(5,4)=u2Roe*gpd(3)-u3Roe*gpd(2)
      !
    else
      stop ' !! ERROR 1 @ chardecomp'
    endif
    !
    LEV(5,1)= 0.5e0_real_kind*(b2-ugp*rcs)           
    LEV(5,2)=-0.5e0_real_kind*(b1*u1Roe-gpd(1)*rcs)  
    LEV(5,3)=-0.5e0_real_kind*(b1*u2Roe-gpd(2)*rcs)  
    LEV(5,4)=-0.5e0_real_kind*(b1*u3Roe-gpd(3)*rcs)  
    LEV(5,5)= 0.5e0_real_kind*b1 
    !
    REV(1,5)= 1.e0_real_kind
    REV(2,5)=u1Roe+CssRoe*gpd(1)
    REV(3,5)=u2Roe+CssRoe*gpd(2)
    REV(4,5)=u3Roe+CssRoe*gpd(3)
    REV(5,5)=HRoe+ugp*CssRoe
    !
    return
    !
  end subroutine chardecomp
  !+-------------------------------------------------------------------+
  !| The end of the subroutine chardecomp.                             |
  !+-------------------------------------------------------------------+
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This subroutine is used to calculate the convectional residual
  ! terms with compact six-order central scheme.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Writen by Fang Jian, 2009-06-03.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  function central_convection_derivative(asolver,f,dim) result(df)
    use commvar, only: hm,conschm,difschm
    use commtype, only: compact_scheme
    use derivative, only: fds,diff6ec
    use numerical_forms, only: viscous_form
    use compact_runtime, only: global_compact_periodic_derivative_cpu
    type(compact_scheme),intent(in) :: asolver
    integer,intent(in) :: dim
    real(real_kind),intent(in) :: f(-hm:dim+hm)
    real(real_kind) :: df(0:dim)
    if(conschm=='643c'.and.(difschm=='643e'.or.viscous_form=='me6_opti')) then
      ! The global line partition, including physical endpoints, owns the coupling.
      df=global_compact_periodic_derivative_cpu(asolver,f,dim)
    elseif(viscous_form=='me6_opti'.and.conschm=='643e') then
      df=diff6ec(f,dim,asolver%nbctype)
    else
      df=fds%central(asolver,f,dim)
    endif
  end function

  subroutine convrsdcal6(timerept)
    !
    use commvar,  only: im,jm,km,hm,numq,num_species,num_modequ,       &
                        conschm,npdci,npdcj,npdck,is,ie,js,je,ks,ke
    use commarray,only: q,vel,rho,prs,tmp,spc,dxi,jacob,qrhs
    use derivative,only : fds,fds_compact_i,fds_compact_j,fds_compact_k
    use comsolver, only : alfa_con,cci,ccj,cck
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k,jspc,jmod,n
    integer :: side,row,s,target
    real(real_kind) :: pressure_line(0:7),orientation,pressure_gradient
    real(real_kind),allocatable :: fcs(:,:),dfcs(:,:),uu(:)
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! calculating along i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    allocate(fcs(-hm:im+hm,1:numq),dfcs(0:im,1:numq),uu(-hm:im+hm))
    do k=ks,ke
    do j=js,je
      !
      uu(:)=dxi(:,j,k,1,1)*vel(:,j,k,1)+dxi(:,j,k,1,2)*vel(:,j,k,2) +  &
            dxi(:,j,k,1,3)*vel(:,j,k,3)
      fcs(:,1)=jacob(:,j,k)*  q(:,j,k,1)*uu
      fcs(:,2)=jacob(:,j,k)*( q(:,j,k,2)*uu+dxi(:,j,k,1,1)*prs(:,j,k) )
      fcs(:,3)=jacob(:,j,k)*( q(:,j,k,3)*uu+dxi(:,j,k,1,2)*prs(:,j,k) )
      fcs(:,4)=jacob(:,j,k)*( q(:,j,k,4)*uu+dxi(:,j,k,1,3)*prs(:,j,k) )
      fcs(:,5)=jacob(:,j,k)*( q(:,j,k,5)+prs(:,j,k) )*uu
      !
      ! do i=0,im
      !   print*,prs(i,j,k)
      ! enddo
      !
      if(num_species>0) then
        n=5
        do jspc=1,num_species
          fcs(:,n+jspc)=jacob(:,j,k)*q(:,j,k,n+jspc)*uu
        enddo
      endif
      !
      if(num_modequ>0) then
        n=5+num_species
        do jmod=1,num_modequ
          fcs(:,n+jmod)=jacob(:,j,k)*q(:,j,k,n+jmod)*uu
        enddo
      endif
      !
      do n=1,numq
        dfcs(:,n)=central_convection_derivative(fds_compact_i,fcs(:,n),dim=im)
      enddo
      if(high_order_wall_enabled.and.high_order_wall_axis==1) then
        do side=1,2
          if(side==1.and..not.(npdci==1.or.npdci==4)) cycle
          if(side==2.and..not.(npdci==2.or.npdci==4)) cycle
          orientation=1.e0_real_kind
          if(side==2) orientation=-1.e0_real_kind
          do s=0,7
            target=s
            if(side==2) target=im-s
            pressure_line(s)=jacob(target,j,k)*(dxi(target,j,k,1,1)*prs(target,j,k))
          enddo
          do row=1,2
            target=row
            if(side==2) target=im-row
            if(high_order_adiabatic_wall_enabled) then
              pressure_gradient=boundary_pressure_neumann6(pressure_line(0:5),row,0.e0_real_kind)
            else
              pressure_gradient=boundary_pressure_gradient7(pressure_line(0:6),row,0.e0_real_kind)
            endif
            dfcs(target,2)=dfcs(target,2)+orientation*(pressure_gradient-boundary_derivative6(pressure_line,row))
          enddo
        enddo
      endif
      !
      qrhs(is:ie,j,k,:)=qrhs(is:ie,j,k,:)+dfcs(is:ie,:) 
      !
    enddo
    enddo
    deallocate(fcs,dfcs,uu)
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! end calculating along i direction
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(ndims>=2) then
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! calculating along j direction
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      allocate(fcs(-hm:jm+hm,1:numq),dfcs(0:jm,1:numq),uu(-hm:jm+hm))
      do k=ks,ke
      do i=is,ie
        !
        uu(:)=dxi(i,:,k,2,1)*vel(i,:,k,1)+dxi(i,:,k,2,2)*vel(i,:,k,2) +  &
              dxi(i,:,k,2,3)*vel(i,:,k,3)
        fcs(:,1)=jacob(i,:,k)*  q(i,:,k,1)*uu
        fcs(:,2)=jacob(i,:,k)*( q(i,:,k,2)*uu+dxi(i,:,k,2,1)*prs(i,:,k) )
        fcs(:,3)=jacob(i,:,k)*( q(i,:,k,3)*uu+dxi(i,:,k,2,2)*prs(i,:,k) )
        fcs(:,4)=jacob(i,:,k)*( q(i,:,k,4)*uu+dxi(i,:,k,2,3)*prs(i,:,k) )
        fcs(:,5)=jacob(i,:,k)*( q(i,:,k,5)+prs(i,:,k) )*uu
        !
        if(num_species>0) then
          n=5
          do jspc=1,num_species
            fcs(:,n+jspc)=jacob(i,:,k)*q(i,:,k,n+jspc)*uu
          enddo
        endif
        !
        if(num_modequ>0) then
          n=5+num_species
          do jmod=1,num_modequ
            fcs(:,n+jmod)=jacob(i,:,k)*q(i,:,k,n+jmod)*uu
          enddo
        endif
        !
        do n=1,numq
          dfcs(:,n)=central_convection_derivative(fds_compact_j,fcs(:,n),dim=jm)
        enddo
        if(high_order_wall_enabled.and.high_order_wall_axis==2) then
          do side=1,2
            if(side==1.and..not.(npdcj==1.or.npdcj==4)) cycle
            if(side==2.and..not.(npdcj==2.or.npdcj==4)) cycle
            orientation=1.e0_real_kind
            if(side==2) orientation=-1.e0_real_kind
            do s=0,7
              target=s
              if(side==2) target=jm-s
              pressure_line(s)=jacob(i,target,k)*(dxi(i,target,k,2,2)*prs(i,target,k))
            enddo
            do row=1,2
              target=row
              if(side==2) target=jm-row
              if(high_order_adiabatic_wall_enabled) then
                pressure_gradient=boundary_pressure_neumann6(pressure_line(0:5),row,0.e0_real_kind)
              else
                pressure_gradient=boundary_pressure_gradient7(pressure_line(0:6),row,0.e0_real_kind)
              endif
              dfcs(target,3)=dfcs(target,3)+orientation*(pressure_gradient-boundary_derivative6(pressure_line,row))
            enddo
          enddo
        endif
        !
        qrhs(i,js:je,k,:)=qrhs(i,js:je,k,:)+dfcs(js:je,:)
        !
        !
      enddo
      enddo
      deallocate(fcs,dfcs,uu)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! end calculating along j direction
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    endif
    !
    if(ndims==3) then
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! calculating along j direction
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      allocate(fcs(-hm:km+hm,1:numq),dfcs(0:km,1:numq),uu(-hm:km+hm))
      do j=js,je
      do i=is,ie
        !
        uu(:)=dxi(i,j,:,3,1)*vel(i,j,:,1)+dxi(i,j,:,3,2)*vel(i,j,:,2) +  &
              dxi(i,j,:,3,3)*vel(i,j,:,3)
        fcs(:,1)=jacob(i,j,:)*  q(i,j,:,1)*uu
        fcs(:,2)=jacob(i,j,:)*( q(i,j,:,2)*uu+dxi(i,j,:,3,1)*prs(i,j,:) )
        fcs(:,3)=jacob(i,j,:)*( q(i,j,:,3)*uu+dxi(i,j,:,3,2)*prs(i,j,:) )
        fcs(:,4)=jacob(i,j,:)*( q(i,j,:,4)*uu+dxi(i,j,:,3,3)*prs(i,j,:) )
        fcs(:,5)=jacob(i,j,:)*( q(i,j,:,5)+prs(i,j,:) )*uu
        !
        if(num_species>0) then
          n=5
          do jspc=1,num_species
            fcs(:,n+jspc)=jacob(i,j,:)*q(i,j,:,n+jspc)*uu
          enddo
        endif
        !
        if(num_modequ>0) then
          n=5+num_species
          do jmod=1,num_modequ
            fcs(:,n+jmod)=jacob(i,j,:)*q(i,j,:,n+jmod)*uu
          enddo
        endif
        !
        do n=1,numq
          dfcs(:,n)=central_convection_derivative(fds_compact_k,fcs(:,n),dim=km)
        enddo
        if(high_order_wall_enabled.and.high_order_wall_axis==3) then
          do side=1,2
            if(side==1.and..not.(npdck==1.or.npdck==4)) cycle
            if(side==2.and..not.(npdck==2.or.npdck==4)) cycle
            orientation=1.e0_real_kind
            if(side==2) orientation=-1.e0_real_kind
            do s=0,7
              target=s
              if(side==2) target=km-s
              pressure_line(s)=jacob(i,j,target)*(dxi(i,j,target,3,3)*prs(i,j,target))
            enddo
            do row=1,2
              target=row
              if(side==2) target=km-row
              if(high_order_adiabatic_wall_enabled) then
                pressure_gradient=boundary_pressure_neumann6(pressure_line(0:5),row,0.e0_real_kind)
              else
                pressure_gradient=boundary_pressure_gradient7(pressure_line(0:6),row,0.e0_real_kind)
              endif
              dfcs(target,4)=dfcs(target,4)+orientation*(pressure_gradient-boundary_derivative6(pressure_line,row))
            enddo
          enddo
        endif
        !
        qrhs(i,j,ks:ke,:)=qrhs(i,j,ks:ke,:)+dfcs(ks:ke,:)
        !
      enddo
      enddo
      deallocate(fcs,dfcs,uu)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! end calculating along j direction
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !
    endif
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='convrsdcal6', &
                                             timecost=subtime, &
                                              message='diffusion term with central scheme')
      endif
    endif
    !
    return
    !
  end subroutine convrsdcal6
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! End of the subroutine ConvRsdCal6.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This subroutine is used to calculate the diffusion term with 6-order
  ! Compact Central scheme.
  !   sixth-order Compact Central scheme.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Writen by Fang Jian, 2009-06-09.
  ! Add scalar transport equation by Fang Jian, 2022-01-12.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine diffrsdcal6(timerept,physical_boundary_rhs,wall_band_only)
    use keep_sbp63_runtime, only: keep_sbp63_enabled,keep_sbp63_diffusion_cpu,keep_w1_enabled,keep_w1_diffusion_cpu
    !
    use commvar,   only : im,jm,km,numq,npdci,npdcj,npdck,difschm,     &
                          conschm,ndims,num_species,num_modequ,        &
                          reynolds,prandtl,const5,                    &
                          is_base=>is,ie_base=>ie,js_base=>js,je_base=>je, &
                          ks_base=>ks,ke_base=>ke,                    &
                          turbmode,nondimen,schmidt,nstep,deltat,      &
                          cp,flowtype
    use commarray, only : vel,tmp,spc,dvel,dtmp,dspc,dxi,x,jacob,qrhs, &
                          rho,vor,omg,tke,miut,dtke,domg,res12
    use derivative, only : fds,fds_compact_i,fds_compact_j,fds_compact_k
    use comsolver, only : alfa_dif,dci,dcj,dck
    use fludyna,   only : miucal
    use models,    only : komega,src_komega,baldwin_lomax_line
    use tecio
    use parallel,  only : yflux_sendrecv
    use me6opti_runtime, only: me6_nodal_boundary_point
#ifdef COMB
    use thermchem, only : tranmod,tranco,enthpy,convertxiyi,wmolar
#endif
    !
    ! arguments
    logical,intent(in),optional :: timerept
    logical,intent(in),optional :: physical_boundary_rhs
    logical,intent(in),optional :: wall_band_only
    !
    ! local data
    integer :: i,j,k,n,ncolm,jspc,idir
    integer :: is,ie,js,je,ks,ke
    real(real_kind),allocatable :: df(:,:),ff(:,:)
    real(real_kind),allocatable,dimension(:,:,:,:),  save :: sigma,qflux,dkflux,doflux
    real(real_kind),allocatable,dimension(:,:,:,:,:),save :: yflux
    real(real_kind) :: miu,miu2,miu3,miu4,hcc,s11,s12,s13,s22,s23,s33,skk
    real(real_kind) :: d11,d12,d13,d21,d22,d23,d31,d32,d33,miueddy,var1,var2
    real(real_kind) :: tau11,tau12,tau13,tau22,tau23,tau33
    real(real_kind) :: detk
    real(real_kind),allocatable :: dispec(:,:)
    real(real_kind) :: corrdiff,hispec(num_species),xi(num_species),cpe,kama, &
               gradyi(num_species),sum1,sum2,mw
    real(real_kind),allocatable :: dfu(:)
    logical,save :: firstcall=.true.
    logical :: restrict_wall_band
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    if(keep_w1_enabled) then
      call keep_w1_diffusion_cpu()
      return
    endif
    is=is_base; ie=ie_base; js=js_base; je=je_base; ks=ks_base; ke=ke_base
    restrict_wall_band=.false.
    if(present(wall_band_only)) restrict_wall_band=wall_band_only
    if(present(physical_boundary_rhs)) then
      if(physical_boundary_rhs) then
        if(.not.nondimen.or.ndims/=3.or.difschm/='643e'.or. &
           num_species/=0.or.num_modequ/=0.or.trim(turbmode)/='none') &
          error stop 'Full-face diffusion RHS requires 3D perfect-gas explicit 643e'
        ! Extend accumulation only; retain the physical derivative closures.
        is=0; ie=im; js=0; je=jm; ks=0; ke=km
      endif
    endif
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif 
    !
    if(firstcall) then
      allocate( sigma(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:6),                &
                qflux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:3) )
    endif
    !
    sigma =0.e0_real_kind
    qflux =0.e0_real_kind
    !
    if(num_species>0) then
      !
      if(firstcall) then
        allocate( yflux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:num_species,1:3) )
      endif
      !
#ifndef  COMB
      allocate(dfu(1:num_species))
#endif
      yflux=0.e0_real_kind
      !
    endif
    !
    if(trim(turbmode)=='k-omega') then
      !
      if(firstcall) then
        allocate( dkflux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:3),             &
                  doflux(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:3) )
      endif
      !
      dkflux=0.e0_real_kind
      doflux=0.e0_real_kind
      !
    endif
    !
    if(firstcall) firstcall=.false.
    !
    if(trim(turbmode)=='k-omega') call src_komega
    if(trim(turbmode)=='B-L') call baldwin_lomax_line
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
#ifdef COMB

     call enthpy(tmp(i,j,k),hispec(:))
     call convertxiyi(spc(i,j,k,:),xi(:),'Y2X')
     mw=sum(wmolar(:)*xi(:))
     !
     select case(tranmod)
       case('multi')
         if(.not.allocated(dispec))allocate(dispec(num_species,num_species))
         call tranco(den=rho(i,j,k),tmp=tmp(i,j,k),cp=cpe,mu=miu,lam=kama, &
                     spc=spc(i,j,k,:),rhodij=dispec(:,:))
     case default
       if(.not.allocated(dispec)) allocate(dispec(num_species,1))
       call tranco(den=rho(i,j,k),tmp=tmp(i,j,k),cp=cpe,mu=miu,lam=kama, &
                   spc=spc(i,j,k,:),rhodi=dispec(:,1))
       ! print*,' ** miu=',miu,'cp=',cpe,'kamma=',kama,'rhodi=',dispec(:,1)
     end select

#else
      if(nondimen) then 
        miu=miucal(tmp(i,j,k))/reynolds
      else
        miu=miucal(tmp(i,j,k))
      endif 
#endif
      !
      s11=dvel(i,j,k,1,1)
      s12=0.5e0_real_kind*(dvel(i,j,k,1,2)+dvel(i,j,k,2,1))
      s13=0.5e0_real_kind*(dvel(i,j,k,1,3)+dvel(i,j,k,3,1))
      s22=dvel(i,j,k,2,2)
      s23=0.5e0_real_kind*(dvel(i,j,k,2,3)+dvel(i,j,k,3,2))
      s33=dvel(i,j,k,3,3)
      !
      skk=num1d3*(s11+s22+s33)
      !
      vor(i,j,k,1)=dvel(i,j,k,3,2)-dvel(i,j,k,2,3)
      vor(i,j,k,2)=dvel(i,j,k,1,3)-dvel(i,j,k,3,1)
      vor(i,j,k,3)=dvel(i,j,k,2,1)-dvel(i,j,k,1,2)
      !
      tau11=0.e0_real_kind
      tau12=0.e0_real_kind
      tau13=0.e0_real_kind
      tau22=0.e0_real_kind
      tau23=0.e0_real_kind
      tau33=0.e0_real_kind
      !
      if(trim(turbmode)=='k-omega') then
        !
        miu2=2.e0_real_kind*(miu+miut(i,j,k))
        !
        hcc=(miu/prandtl+miut(i,j,k)/komega%prt)/const5
        !
        detk=num2d3*rho(i,j,k)*tke(i,j,k)
        !
        miu3=miu+komega%sigma_k(i,j,k)    *miut(i,j,k)
        miu4=miu+komega%sigma_omega(i,j,k)*miut(i,j,k)
        !
        dkflux(i,j,k,:)=miu3*dtke(i,j,k,:)
        doflux(i,j,k,:)=miu4*domg(i,j,k,:)
      elseif(trim(turbmode)=='B-L') then

        miu2=2.e0_real_kind*(miu+miut(i,j,k))
        !
        hcc=(miu/prandtl+miut(i,j,k)/0.9e0_real_kind)/const5

      elseif(trim(turbmode)=='udf1') then
        !
        ! miu2=2.d0*(miu+miut(i,j,k))
        ! hcc=(miu/prandtl+miut(i,j,k)/0.9d0)/const5
        !
        miu2=2.e0_real_kind*miu
        hcc=(miu/prandtl)/const5
        !
        tau11=0.e0_real_kind
        tau12=-res12(i,j,k)*rho(i,j,k)
        tau13=0.e0_real_kind
        tau22=0.e0_real_kind
        tau23=0.e0_real_kind
        tau33=0.e0_real_kind
        !
        detk=0.e0_real_kind
        !
      elseif(trim(turbmode)=='none') then
        miu2=2.e0_real_kind*miu
        !
#ifdef COMB
        hcc=kama
#else
        if(nondimen) then 
          hcc=(miu/prandtl)/const5
        else
          hcc=cp*miu/prandtl
        endif 
#endif
        !
        detk=0.e0_real_kind
        !
      endif
      !
      sigma(i,j,k,1)=miu2*(s11-skk)-detk + tau11 !s11   
      sigma(i,j,k,2)=miu2* s12           + tau12 !s12  
      sigma(i,j,k,3)=miu2* s13           + tau13 !s13   
      sigma(i,j,k,4)=miu2*(s22-skk)-detk + tau22 !s22   
      sigma(i,j,k,5)=miu2* s23           + tau23 !s23  
      sigma(i,j,k,6)=miu2*(s33-skk)-detk + tau33 !s33  
      !
      qflux(i,j,k,1)=hcc*dtmp(i,j,k,1)+sigma(i,j,k,1)*vel(i,j,k,1) +   &
                                       sigma(i,j,k,2)*vel(i,j,k,2) +   &
                                       sigma(i,j,k,3)*vel(i,j,k,3)
      qflux(i,j,k,2)=hcc*dtmp(i,j,k,2)+sigma(i,j,k,2)*vel(i,j,k,1) +   &
                                       sigma(i,j,k,4)*vel(i,j,k,2) +   &
                                       sigma(i,j,k,5)*vel(i,j,k,3)
      qflux(i,j,k,3)=hcc*dtmp(i,j,k,3)+sigma(i,j,k,3)*vel(i,j,k,1) +   &
                                       sigma(i,j,k,5)*vel(i,j,k,2) +   &
                                       sigma(i,j,k,6)*vel(i,j,k,3)
      !                                      
      if(num_species>0) then
        !
#ifdef COMB
        !
        do idir=1,3
          !
          gradyi(:)=dspc(i,j,k,:,idir)
          !
          sum1=mw*sum(gradyi(:)/wmolar(:))
          !
          select case(tranmod)
            !
            case('multi')
              !
              do jspc=1,num_species
                sum2=sum(dispec(jspc,:)*(gradyi(:)-spc(i,j,k,:)*sum1))
                !species diffusive flux
                yflux(i,j,k,jspc,idir)=-1.e0_real_kind*wmolar(jspc)/mw*sum2
                !energy flux due to species diffusion
                qflux(i,j,k,idir)=qflux(i,j,k,idir)-yflux(i,j,k,jspc,idir)*hispec(jspc)
              enddo
              !
            case default
              !
              sum2=sum(dispec(:,1)*(gradyi(:)-spc(i,j,k,:)*sum1))
              !
              do jspc=1,num_species
                !Corretion diffusion velocity for continuity
                corrdiff=sum2*spc(i,j,k,jspc)
                !species diffusive flux
                yflux(i,j,k,jspc,idir)=dispec(jspc,1)*(gradyi(jspc)-(spc(i,j,k,jspc)*sum1)) &
                                        -corrdiff
                !energy flux due to species diffusion
                qflux(i,j,k,idir)=qflux(i,j,k,idir)+yflux(i,j,k,jspc,idir)*hispec(jspc)
              enddo
              !
          end select
          !
        enddo 
#else
        if(nondimen) then 
          dfu(1:num_species)=miu/schmidt(1:num_species)
        else
          dfu(1:num_species)=schmidt(1:num_species)
        endif
        !
        do idir=1,3
          yflux(i,j,k,:,idir)=dfu(:)*dspc(i,j,k,:,idir)
        enddo
#endif
        !
      endif !num_species>0 
      !
    enddo !k
    enddo !j
    enddo !i
    !
    call dataswap(sigma,timerept=ltimrpt)
    !
    call dataswap(qflux,timerept=ltimrpt)
    if(keep_sbp63_enabled) then
      call keep_sbp63_diffusion_cpu(sigma,qflux)
      return
    endif
    !
    if(num_species>0) then
      call dataswap(yflux,timerept=ltimrpt)
      ! call yflux_sendrecv(yflux,timerept=ltimrpt)
    endif
    !
    if(trim(turbmode)=='k-omega') then
      call dataswap(dkflux,timerept=ltimrpt)
      !
      call dataswap(doflux,timerept=ltimrpt)
    endif
    !
    ! Calculating along i direction.
    !
    ncolm=5+num_species+num_modequ
    !
    allocate(ff(-hm:im+hm,2:ncolm),df(0:im,2:ncolm))
    do k=0,km
    do j=0,jm
      !
      ff(:,2)=( sigma(:,j,k,1)*dxi(:,j,k,1,1) +                        &
                sigma(:,j,k,2)*dxi(:,j,k,1,2) +                        &
                sigma(:,j,k,3)*dxi(:,j,k,1,3) )*jacob(:,j,k)
      ff(:,3)=( sigma(:,j,k,2)*dxi(:,j,k,1,1) +                        &
                sigma(:,j,k,4)*dxi(:,j,k,1,2) +                        &
                sigma(:,j,k,5)*dxi(:,j,k,1,3) )*jacob(:,j,k)
      ff(:,4)=( sigma(:,j,k,3)*dxi(:,j,k,1,1) +                        &
                sigma(:,j,k,5)*dxi(:,j,k,1,2) +                        &
                sigma(:,j,k,6)*dxi(:,j,k,1,3) )*jacob(:,j,k)
      ff(:,5)=( qflux(:,j,k,1)*dxi(:,j,k,1,1) +                        &
                qflux(:,j,k,2)*dxi(:,j,k,1,2) +                        &
                qflux(:,j,k,3)*dxi(:,j,k,1,3) )*jacob(:,j,k)
      !
      if(num_species>0) then
        do jspc=1,num_species
          ff(:,5+jspc)=( yflux(:,j,k,jspc,1)*dxi(:,j,k,1,1) +               &
                         yflux(:,j,k,jspc,2)*dxi(:,j,k,1,2) +               &
                         yflux(:,j,k,jspc,3)*dxi(:,j,k,1,3) )*jacob(:,j,k)
        enddo
      endif
      !
      if(trim(turbmode)=='k-omega') then
        n=5+num_species
        !
        ff(:,1+n)=( dkflux(:,j,k,1)*dxi(:,j,k,1,1) +                   &
                    dkflux(:,j,k,2)*dxi(:,j,k,1,2) +                   &
                    dkflux(:,j,k,3)*dxi(:,j,k,1,3) )*jacob(:,j,k)
        ff(:,2+n)=( doflux(:,j,k,1)*dxi(:,j,k,1,1) +                   &
                    doflux(:,j,k,2)*dxi(:,j,k,1,2) +                   &
                    doflux(:,j,k,3)*dxi(:,j,k,1,3) )*jacob(:,j,k)
      endif
      !
      !+------------------------------+
      !|    calculate derivative      |
      !+------------------------------+
      do n=2,ncolm
        df(:,n)=fds%central(fds_compact_i,f=ff(:,n),dim=im)
      enddo
      !
      !+------------------------------+
      !| end of calculate derivative  |
      !+------------------------------+
      !
      do i=is,ie
        if(restrict_wall_band.and..not.me6_nodal_boundary_point(i,j,k)) cycle
        qrhs(i,j,k,2:5)=qrhs(i,j,k,2:5)+df(i,2:5)
      enddo
      ! freeze energy flux for startup
      ! if(flowtype=='tgvflame'.and.nstep*deltat<5.d-5)qrhs(is:ie,j,k,5)=0.d0
      
      if(num_species>0) then
        do jspc=6,5+num_species
          qrhs(is:ie,j,k,jspc)=qrhs(is:ie,j,k,jspc)+df(is:ie,jspc)
        enddo
      endif
      !
      if(trim(turbmode)=='k-omega') then
        n=5+num_species
        !
        qrhs(is:ie,j,k,1+n)=qrhs(is:ie,j,k,1+n)+df(is:ie,1+n)
        qrhs(is:ie,j,k,2+n)=qrhs(is:ie,j,k,2+n)+df(is:ie,2+n)
      endif
      !
    enddo
    enddo
    !
    deallocate(ff,df)
    !!!!!!!!!!!!!!!!!!!!!!!!!!
    ! End calculating along i
    !!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    if(ndims>=2) then
      ! Calculating along j direction.
      !
      allocate(ff(-hm:jm+hm,2:ncolm),df(0:jm,2:ncolm))
      do k=0,km
      do i=0,im
        !
        ff(:,2)=( sigma(i,:,k,1)*dxi(i,:,k,2,1) +                        &
                  sigma(i,:,k,2)*dxi(i,:,k,2,2) +                        &
                  sigma(i,:,k,3)*dxi(i,:,k,2,3) )*jacob(i,:,k)
        ff(:,3)=( sigma(i,:,k,2)*dxi(i,:,k,2,1) +                        &
                  sigma(i,:,k,4)*dxi(i,:,k,2,2) +                        &
                  sigma(i,:,k,5)*dxi(i,:,k,2,3) )*jacob(i,:,k)
        ff(:,4)=( sigma(i,:,k,3)*dxi(i,:,k,2,1) +                        &
                  sigma(i,:,k,5)*dxi(i,:,k,2,2) +                        &
                  sigma(i,:,k,6)*dxi(i,:,k,2,3) )*jacob(i,:,k)
        ff(:,5)=( qflux(i,:,k,1)*dxi(i,:,k,2,1) +                        &
                  qflux(i,:,k,2)*dxi(i,:,k,2,2) +                        &
                  qflux(i,:,k,3)*dxi(i,:,k,2,3) )*jacob(i,:,k)
        !
        if(num_species>0) then
          do jspc=1,num_species
            ff(:,5+jspc)=( yflux(i,:,k,jspc,1)*dxi(i,:,k,2,1) +          &
                           yflux(i,:,k,jspc,2)*dxi(i,:,k,2,2) +          &
                           yflux(i,:,k,jspc,3)*dxi(i,:,k,2,3) )*jacob(i,:,k)
          enddo
        endif
        !
        if(trim(turbmode)=='k-omega') then
          n=5+num_species
          ff(:,1+n)=( dkflux(i,:,k,1)*dxi(i,:,k,2,1) +                   &
                      dkflux(i,:,k,2)*dxi(i,:,k,2,2) +                   &
                      dkflux(i,:,k,3)*dxi(i,:,k,2,3) )*jacob(i,:,k)
          ff(:,2+n)=( doflux(i,:,k,1)*dxi(i,:,k,2,1) +                   &
                      doflux(i,:,k,2)*dxi(i,:,k,2,2) +                   &
                      doflux(i,:,k,3)*dxi(i,:,k,2,3) )*jacob(i,:,k)
        endif
        !
        !+------------------------------+
        !|    calculate derivative      |
        !+------------------------------+
        do n=2,ncolm
          df(:,n)=fds%central(fds_compact_j,f=ff(:,n),dim=jm)
        enddo
        !+------------------------------+
        !| end of calculate derivative  |
        !+------------------------------+
        !
        do j=js,je
          if(restrict_wall_band.and..not.me6_nodal_boundary_point(i,j,k)) cycle
          qrhs(i,j,k,2:5)=qrhs(i,j,k,2:5)+df(j,2:5)
        enddo
        ! freeze energy flux for startup
        ! if(flowtype=='tgvflame'.and.nstep*deltat<5.d-5)qrhs(i,js:je,k,5)=0.d0
        
        if(num_species>0) then
          do jspc=6,5+num_species
            qrhs(i,js:je,k,jspc)=qrhs(i,js:je,k,jspc)+df(js:je,jspc)
          enddo
        endif
        !
        if(trim(turbmode)=='k-omega') then
          n=5+num_species
          !
          qrhs(i,js:je,k,1+n)=qrhs(i,js:je,k,1+n)+df(js:je,1+n)
          qrhs(i,js:je,k,2+n)=qrhs(i,js:je,k,2+n)+df(js:je,2+n)
        endif
        !
      enddo
      enddo
      !
      deallocate(ff,df)
      !!!!!!!!!!!!!!!!!!!!!!!!!!
      ! End calculating along j
      !!!!!!!!!!!!!!!!!!!!!!!!!!
      !
    endif
    !
    if(ndims==3) then
      ! Calculating along k direction.
      !
      allocate(ff(-hm:km+hm,2:ncolm),df(0:km,2:ncolm))
      do j=0,jm
      do i=0,im
        !
        ff(:,2)=( sigma(i,j,:,1)*dxi(i,j,:,3,1) +                      &
                  sigma(i,j,:,2)*dxi(i,j,:,3,2) +                      &
                  sigma(i,j,:,3)*dxi(i,j,:,3,3) )*jacob(i,j,:)
        ff(:,3)=( sigma(i,j,:,2)*dxi(i,j,:,3,1) +                      &
                  sigma(i,j,:,4)*dxi(i,j,:,3,2) +                      &
                  sigma(i,j,:,5)*dxi(i,j,:,3,3) )*jacob(i,j,:)
        ff(:,4)=( sigma(i,j,:,3)*dxi(i,j,:,3,1) +                      &
                  sigma(i,j,:,5)*dxi(i,j,:,3,2) +                      &
                  sigma(i,j,:,6)*dxi(i,j,:,3,3) )*jacob(i,j,:)
        ff(:,5)=( qflux(i,j,:,1)*dxi(i,j,:,3,1) +                      &
                  qflux(i,j,:,2)*dxi(i,j,:,3,2) +                      &
                  qflux(i,j,:,3)*dxi(i,j,:,3,3) )*jacob(i,j,:)
        !
        if(num_species>0) then
          do jspc=1,num_species
            ff(:,5+jspc)=( yflux(i,j,:,jspc,1)*dxi(i,j,:,3,1) +        &
                           yflux(i,j,:,jspc,2)*dxi(i,j,:,3,2) +        &
                           yflux(i,j,:,jspc,3)*dxi(i,j,:,3,3) )*jacob(i,j,:)
          enddo
        endif
        !
        if(trim(turbmode)=='k-omega') then
          n=5+num_species
          !
          ff(:,1+n)=( dkflux(i,j,:,1)*dxi(i,j,:,3,1) +                 &
                      dkflux(i,j,:,2)*dxi(i,j,:,3,2) +                 &
                      dkflux(i,j,:,3)*dxi(i,j,:,3,3) )*jacob(i,j,:)
          ff(:,2+n)=( doflux(i,j,:,1)*dxi(i,j,:,3,1) +                 &
                      doflux(i,j,:,2)*dxi(i,j,:,3,2) +                 &
                      doflux(i,j,:,3)*dxi(i,j,:,3,3) )*jacob(i,j,:)
        endif
        !
        !+------------------------------+
        !|    calculate derivative      |
        !+------------------------------+
        do n=2,ncolm
          df(:,n)=fds%central(fds_compact_k,f=ff(:,n),dim=km)
        enddo
        !+------------------------------+
        !| end of calculate derivative  |
        !+------------------------------+
        !
        do k=ks,ke
          if(restrict_wall_band.and..not.me6_nodal_boundary_point(i,j,k)) cycle
          qrhs(i,j,k,2:5)=qrhs(i,j,k,2:5)+df(k,2:5)
        enddo
        ! freeze energy flux for startup
        ! if(flowtype=='tgvflame'.and.nstep*deltat<5.d-5)qrhs(i,j,ks:ke,5)=0.d0
        !
        if(num_species>0) then
          do jspc=6,5+num_species
            qrhs(i,j,ks:ke,jspc)=qrhs(i,j,ks:ke,jspc)+df(ks:ke,jspc)
          enddo
        endif
        !
        if(trim(turbmode)=='k-omega') then
          n=5+num_species
          !
          qrhs(i,j,ks:ke,1+n)=qrhs(i,j,ks:ke,1+n)+df(ks:ke,1+n)
          qrhs(i,j,ks:ke,2+n)=qrhs(i,j,ks:ke,2+n)+df(ks:ke,2+n)
        endif
        !
      enddo
      enddo
      !
      deallocate(ff,df)
      !!!!!!!!!!!!!!!!!!!!!!!!!!
      ! End calculating along j
      !!!!!!!!!!!!!!!!!!!!!!!!!!
    endif
    !
    ! if(allocated(sigma))  deallocate(sigma)
    ! if(allocated(qflux))  deallocate(qflux)
    ! if(allocated(dkflux)) deallocate(dkflux)
    ! if(allocated(doflux)) deallocate(doflux)
    ! if(allocated(yflux))  deallocate(yflux)
    if(allocated(dispec)) deallocate(dispec)
    if(allocated(dfu))    deallocate(dfu)
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='diffrsdcal6', &
                                             timecost=subtime,      &
                                              message='diffusion term')
      endif
    endif
    !
    return
    !
  end subroutine diffrsdcal6
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! End of the subroutine diffrsdcal6.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  subroutine check_LR55_unit(Lvec,Rvec,ii,jj,kk)
    !
    real(real_kind),intent(in) :: Lvec(5,5),Rvec(5,5)
    integer,intent(in) :: ii,jj,kk
    !
    real(real_kind) :: matrix(5,5)
    real(real_kind) :: epslion
    integer :: i,j
    logical :: normal
    !
    epslion=1.e-8_real_kind
    !
    normal=.true.
    !
    matrix=MatMul(Lvec,Rvec)
    !
    do j=1,5
    do i=1,5
     if( i==j ) then
       if(abs(matrix(i,j)-1.e0_real_kind)<epslion) then
        continue
       else
         ! print*,' !! WARNING of UNIT MARTIX'
         ! print*, ii,jj,kk,matrix(i,j),Lvec(i,j),Rvec(i,j)
         normal=.false.
       endif
     else
       if(abs(matrix(i,j))<epslion) then
        continue
       else
         ! print*,' !! WARNING of UNIT MARTIX'
         ! print*, ii,jj,kk,matrix(i,j),Lvec(i,j),Rvec(i,j)
         normal=.false.
       endif
     endif
    enddo
    enddo
    !
    if(.not. normal) then
      print*,' local characteristic decomposition error at',ii,jj,kk
      print*,' Left vector'
      print*,'---------------------------------------------------------'
      write(*,"(5(F7.4))")Lvec(1,:)
      write(*,"(5(F7.4))")Lvec(2,:)
      write(*,"(5(F7.4))")Lvec(3,:)
      write(*,"(5(F7.4))")Lvec(4,:)
      write(*,"(5(F7.4))")Lvec(5,:)
      print*,' righ vector'
      print*,'---------------------------------------------------------'
      write(*,"(5(F7.4))")Rvec(1,:)
      write(*,"(5(F7.4))")Rvec(2,:)
      write(*,"(5(F7.4))")Rvec(3,:)
      write(*,"(5(F7.4))")Rvec(4,:)
      write(*,"(5(F7.4))")Rvec(5,:)
      !
      stop
    endif
    ! if(normal) then
    !   print*,'---------------------------------------------------------'
    !   write(*,"(5(F7.4))")matrix(1,:)
    !   write(*,"(5(F7.4))")matrix(2,:)
    !   write(*,"(5(F7.4))")matrix(3,:)
    !   write(*,"(5(F7.4))")matrix(4,:)
    !   write(*,"(5(F7.4))")matrix(5,:)
    ! endif
    !
  end subroutine check_LR55_unit
  !!
end module solver
!+---------------------------------------------------------------------+
!| The end of the module solver.                                       |
!+---------------------------------------------------------------------+
