!+---------------------------------------------------------------------+
!| This module contains subroutines of reading and writing files.      |
!| ==============                                                      |
!| CHANGE RECORD                                                       |
!| -------------                                                       |
!| 06-Oct-2018  | Created by J. Fang @ Warrington                      |
!+---------------------------------------------------------------------+
module readwrite
  use case_model_options, only: get_case_option
  use iso_fortran_env, only: int64
  use astr_precision, only: real_kind,clock_kind,real_bytes
  ! This marker is optional in legacy auxiliary files.
  !
  use constdef
  use parallel,only : mpirank,mpirankname,mpistop,lio,irk,jrkm,jrk,    &
                      ptime,bcast,mpirankmax,ig0,jg0,kg0
  use commvar, only : ndims,im,jm,km,iomode,lreport,ltimrpt
  use tecio
  use stlaio,  only: get_unit
  use utility, only: timereporter
  !
  implicit none
  private :: real_kind,clock_kind,real_bytes
  !
  integer(int64) :: nxtchkpt,nxtwsequ
  integer :: exact_gpu_restart_version=0
  integer(int64) :: exact_gpu_restart_generation=0_int64
  character(1024) :: run_control_path='datin/input.run'
  !+---------------------+---------------------------------------------+
  !|            nxtchkpt | the next nstep to checkpoint.               |
  !|            nxtwsequ | the next nstep to write flow field.         |
  !+---------------------+---------f------------------------------------+
  !
  contains
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to print welcome infomation.              |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 08-Oct-2018  | Created by J. Fang @ Warrington                    |
  !+-------------------------------------------------------------------+
  subroutine statement
    !
    if(mpirank==0) then
      !
      write(*,*)
      write(*,*)
      print*,' +------------------------ Statement -------------------------+'
      print*,' |                                                            |'
      print*,' |              Developed by Jian Fang since 2008             |'
      print*,' |                   Re-mastered at 02-2021                   |'
      print*,' |               <ASTR> Copyright Resvered <2008>             |'
      print*,' |         Advanced Simulatior for Turbulence Research        |'
      print*,' |                                                            |'
      print*,' +------------------------------------------------------------+'
      print*,' |                                                            |'
      print*,' | Copyright 2008 Jian Fang                                   |'
      print*,' |                                                            |'
      print*,' | Licensed under the Apache License, Version 2.0             |'
      print*,' | you may not use this file except in compliance with the    |'
      print*,' | license. You may obtain a copy of the License at           |'
      print*,' |                                                            |'
      print*,' |        http://www.apache.org/licenses/LICENSE-2.0          |'
      print*,' |                                                            |'
      print*,' | Unless required by applicable law or agreed to in writing, |'
      print*,' | software distributed under the License is distributed on an|'
      print*,' | "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY     |'
      print*,' | KIND, either express or implied. See the License for the   |'
      print*,' | specific language governing permissions and limitations    |'
      print*,' | under the License.                                         |'
      print*,' |                                                            |'
      print*,' +--------------------- End of Statement ---------------------+'
      write(*,*)
      !
      write(*,*)'                        ___   _____________  '
      write(*,*)'                       / _ | / __/_  __/ _ \ '
      write(*,*)'                      / __ |_\ \  / / / , _/ '
      write(*,*)'                     /_/ |_/___/ /_/ /_/|_|  '
      write(*,*)
      write(*,*)
      !
      print*,' ** computation start ... '
      write(*,*)
      write(*,*)
    endif
    !
    return
    !
  end subroutine statement
  !+-------------------------------------------------------------------+
  !| The end of the subroutine statement.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to initialise files and folders.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine fileini
    !
    if(lio) then
      !
      call system('mkdir testout/')
      call system('mkdir outdat/')
      call system('mkdir bakup/')
      !
      call system('mkdir monitor/')
      !
      call system('mkdir islice/')
      call system('mkdir jslice/')
      call system('mkdir kslice/')
    endif
    !
  end subroutine fileini
  !+-------------------------------------------------------------------+
  !| The end of the subroutine fileini.                                |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to print the state of computation         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 07-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine infodisp
    !
    use parallel,only : mpirank,isize,jsize,ksize,mpistop
    use commvar, only : ia,ja,ka,hm,numq,conschm,difschm,nondimen,     &
                        diffterm,ref_tem,ref_vel,ref_len,ref_den,      &
                        reynolds,mach,num_species,                     &
                        flowtype,ndims,lfilter,alfa_filter,            &
                        lfftk,kcutoff,ninit,rkscheme,                  &
                        spg_def,lchardecomp,recon_schem,               &
                        lrestart,limmbou,solidfile,bfacmpld,           &
                        turbmode,schmidt,ibmode,gridfile,testmode
    use bc,      only : bctype,twall,xslip,turbinf,xrhjump,angshk,pout
    use sponge_layer, only : spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km
#ifdef COMB
    use commvar, only : odetype,lcomb
#elif defined(ASTR_FIXED_SINGLE_TEMPERATURE)
    use commvar, only : lcomb
    use single_temperature_runtime, only: premixed_boundary_enabled,inlet_temperature,inlet_mass_flux,outlet_pressure
#endif
    !
    ! local data
    character(len=42) :: typedefine
    integer :: n,i
    character(len=4) :: bcdir(1:6)
    !
    bcdir(1)='imin'; bcdir(2)='imax'
    bcdir(3)='jmin'; bcdir(4)='jmax'
    bcdir(5)='kmin'; bcdir(6)='kmax'
    typedefine=' '
    !
    if(mpirank==mpirankmax) then
      
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                   *** computation Setup ***'
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                     ***    flow type   ***'
      write(*,'(2X,A59,I3)')' dimension: ',ndims
      write(*,'(2X,A18,A2,A42)')trim(flowtype),': ',typedefine
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                     ***    MPI size    ***'
      write(*,"(4(1x,A15))")'isize','jsize','ksize','size'
      write(*,"(4(1x,I15))")isize,jsize,ksize,isize*jsize*ksize
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                        *** Grid Size ***'
      write(*,"(4(1x,A15))")'im','jm','km','halo'
      write(*,"(4(1x,I15))")ia,ja,ka,hm
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                         *** Equations ***'
      !
      if(nondimen) then
        write(*,'(2X,A62)')' non-dimensional'
      else
        write(*,'(2X,A62)')' metric equations'
      endif
      !
      if(diffterm) then
        write(*,'(2X,A62)')' N-S equations are solved'
      else
        write(*,'(2X,A62)')' Euler equations are solved'
      endif
      !
      write(*,'(2X,A59,I3)')' number of independent variables: ',numq
      write(*,'(2X,A59,I3)')' number of species: ',num_species
      !
      if(num_species>0 .and. nondimen) then
        write(*,'(1X,A,12(1X,F8.6))')' schmidt number: ',(schmidt(i),i=1,num_species)
      endif
      !
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                      *** Flow Parameters ***'
      if(nondimen) then
        write(*,'(4X,3(A20))')'ref_tem','Reynolds','Mach'
        write(*,"(4X,3(F20.6))")ref_tem,reynolds,mach
      else
        write(*,'(35X,A)')' everything is under SI units'
        write(*,'(4(A16))')'ref_tem','ref_vel','ref_len','ref_den'
        write(*,"(F14.6,A,E11.6E1,A,E13.6E1,A,E9.4E1,A)")ref_tem,' K ',ref_vel,' m/s ', &
                                                     ref_len,' m ',ref_den,' kg/m^3'
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
        if(lcomb) then
          write(*,'(2X,A)') ' Fixed-mechanism thermodynamics use local temperature and composition.'
        else
#endif
        write(*,'(24X,2(A20))')'Reynolds','Mach'
        write(*,"(24X,2(F20.6))")reynolds,mach
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
        endif
#endif
      endif
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                          *** sceheme ***'
      write(*,'(11X,A)',advance='no')'  convection terms: '
      if(conschm(4:4)=='c') then
        write(*,'(A)',advance='no')' compact '
      elseif(conschm(4:4)=='e') then
        write(*,'(A)',advance='no')'explicit '
      else
        stop ' !! error: conschm not defined, only c & e allowed !!'
      endif
      !
      read(conschm(1:1),*) n
      !
      if(mod(n,2)==0) then
        write(*,'(A)',advance='no')'central '
      else
        write(*,'(A)',advance='no')' upwind '
      endif

      !
      write(*,'(11A)')conschm(3:3),'-',conschm(2:2),'-',               &
                      conschm(1:1),'......',conschm(1:1),'-',          &
                      conschm(2:2),'-',conschm(3:3)
      if(mod(n,2).ne.0) then
        if(lchardecomp) then
          write(*,'(25X,39A)')'local characteristic decomposition used'
        else
          write(*,'(28X,39A)')'    reconstruction in physical space'
        endif
        !
        write(*,'(15X,A)',advance='no')' reconstruction method : '
        !
        if(conschm(4:4)=='e') then
          select case(recon_schem)
          case(-1)
            write(*,'(24A)')'  1st-order construction'
          case(0)
            write(*,'(24A)')'     linear construction'
          case(1)
            write(*,'(24A)')'       WENO construction'
          case(2)
            write(*,'(24A)')'     WENO-Z construction'
          case(3)
            write(*,'(24A)')'         MP construction'
          case(4)
            write(*,'(24A)')'   WENO-SYM construction'
          case(5)
            write(*,'(24A)')'      MP-LD construction'
            write(*,'(A56,F8.3)')'            b factor = ',bfacmpld
          case(6)
            write(*,'(24A)')'      round construction'
          case default
            stop ' !! reconstruction scheme not defined !!' 
          end select
        elseif(conschm(4:4)=='c') then
            write(*,'(24A)')'      MP-LD construction'
            write(*,'(A56,F8.3)')'            b factor = ',bfacmpld
        endif
        !
      endif
      !
      write(*,'(11X,A)',advance='no')'   diffusion terms: '
      if(difschm(4:4)=='c') then
        write(*,'(A)',advance='no')' compact central '
      elseif(difschm(4:4)=='e') then
        write(*,'(A)',advance='no')'explicit central '
      else
        stop ' !! error: difschm not defined !!'
      endif
      write(*,'(11A)')difschm(3:3),'-',difschm(2:2),'-',               &
                      difschm(1:1),'......',difschm(1:1),'-',          &
                      difschm(2:2),'-',difschm(3:3)
      if(lfilter) then
        write(*,'(2X,A43)',advance='no')' low-pass filter is used, '
        write(*,'(A12,F7.3)')' coefficient:',alfa_filter
      endif
      if(lfftk) then
        write(*,'(2X,A41)',advance='no')' FFT used at the k direction,'
        write(*,'(A,I4,A,I4)')'  cutoff k:',kcutoff,' /',ka/2
        !
        if(kcutoff>=ka/2) then
          write(*,'(2X,A62)')'   !! Warning  cutoff wavenumber too big !!'
        endif
        !
      endif
      !
      write(*,'(14X,A)',advance='no')'  temporal scheme: '
      if(rkscheme=='rk3') then
        write(*,'(A)')'  3-stage 3rd-order Runge–Kutta'
      elseif(rkscheme=='rk4') then
        write(*,'(A)')'  4-stage 4th-order Runge–Kutta'
      else
        stop ' !! error: rk scheme not defined !!'
      endif
      !
#ifdef COMB
      if(lcomb) then
        write(*,'(9X,A)',advance='no')'  chemistry ODE solver: '
        if(odetype=='rk3') then
          write(*,'(A)')'  3rd-order explicit Runge–Kutta'
        elseif(odetype=='ime') then
          write(*,'(A)')'  1st-order implicit Euler'
        elseif(odetype=='dnn') then
          write(*,'(A)')'  deep neural network model'
        else
          stop ' !! error: chemistry ODE solver defined !!'
        endif
      endif 
#endif
      !
      write(*,'(2X,62A)')('-',i=1,62)
      write(*,'(2X,A)')'                    *** Boundary Conditions ***'
      do n=1,6
        !
        if(bctype(n)==0) then
          write(*,'(45X,I0,2(A))')bctype(n),' user defined b.c. at: ',bcdir(n)
        elseif(bctype(n)==1) then
          write(*,'(45X,I0,2(A))')bctype(n),' periodic at: ',bcdir(n)
        elseif(bctype(n)==41) then
          write(*,'(37X,I0,2(A))')bctype(n),' isothermal wall at: ',bcdir(n)
          write(*,'(33X,A,F12.6)')' wall temperature: ',twall(n)
        elseif(bctype(n)==42) then
          write(*,'(37X,I0,2(A))')bctype(n),'  adiabatic wall at: ',bcdir(n)
        elseif(bctype(n)==411) then
          write(*,'(23X,I0,2(A))')bctype(n),' slip-nonslip isothermal wall at: ',bcdir(n)
          write(*,'(31X,A,F12.6)')' slip-nonslip point: ',xslip
          write(*,'(33X,A,F12.6)')' wall temperature: ',twall(n)
        elseif(bctype(n)==421) then
          write(*,'(23X,I0,2(A))')bctype(n),'  slip-nonslip adiabatic wall at: ',bcdir(n)
          write(*,'(31X,A,F12.6)')' slip-nonslip point: ',xslip
        elseif(bctype(n)==51) then
          write(*,'(44X,I0,2(A))')bctype(n),' farfield at: ',bcdir(n)
          !
          if(trim(flowtype)=='swbli') then
            write(*,'(30X,A,F12.6)')'      angle of shock: ',angshk
            write(*,'(30X,A,F12.6)')' R-H jump point at x: ',xrhjump
          endif
          !
        elseif(bctype(n)==50) then
          write(*,'(38X,I0,2(A))')bctype(n),'  extrapolation at: ',bcdir(n)
        elseif(bctype(n)==52) then
          write(*,'(38X,I0,2(A))')bctype(n),' nscbc farfield at: ',bcdir(n)
        elseif(bctype(n)==60) then
          write(*,'(38X,I0,2(A))')bctype(n),'    symmetrical at: ',bcdir(n)
        elseif(bctype(n)==11) then
          write(*,'(45X,I0,2(A))')bctype(n),' inflow  at: ',bcdir(n)
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
          if(premixed_boundary_enabled) then
            write(*,'(a,es16.8,a,es16.8,a)') ' premixed inlet: T=',inlet_temperature, &
              ' K, mass flux=',inlet_mass_flux,' kg/(m^2 s)'
            cycle
          endif
#endif
          write(*,'(18X,(A))',advance='no')'inflow turbulence : '
          !
          if(turbinf=='prof') then
            write(*,'(A)')'            read a profile'
          elseif(turbinf=='intp') then
            write(*,'(A)')' interpolation of database in time'
          elseif(turbinf=='intx') then
            write(*,'(A)')' interpolation of database in x space'
          elseif(turbinf=='free') then
            write(*,'(A)')' free stream incoming flow'
          elseif(turbinf=='udef') then
            write(*,'(A)')' user-defined incoming flow'
          else
            print*,' !! turbinf: ',turbinf
            stop ' !! ERROR in defining turbinf @ bc 11 !!'
          endif
          !
        elseif(bctype(n)==12) then
          write(*,'(38X,I0,2(A))')bctype(n),' nscbc inflow  at: ',bcdir(n)
        elseif(bctype(n)==13) then
          write(*,'(44X,I0,2(A))')bctype(n),' fixed bc at: ',bcdir(n)
        elseif(bctype(n)==21) then
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
          if(premixed_boundary_enabled) then
            write(*,'(a,es16.8,a)') ' premixed pressure outlet: p=',outlet_pressure,' Pa'
            cycle
          endif
#endif
          write(*,'(15X,I0,3(A),F6.2)')bctype(n),' outflow at: ',bcdir(n), &
                                       '. pressure ratio, pout= ',pout
        elseif(bctype(n)==22) then
          write(*,'(9X,I0,3(A),F6.2)')bctype(n),' nscbc outflow at: ',bcdir(n), &
                                  '. pressure ratio, pout= ',pout
        elseif(bctype(n)==23) then
          write(*,'(36X,I0,2(A))')bctype(n),' gc-nscbc outflow at: ',bcdir(n)
        elseif(bctype(n)==31) then
          write(*,'(36X,I0,2(A))')bctype(n),'       fixed b.c. at: ',bcdir(n)
        else
          print*,n,bctype(n)
          stop ' !! BC not defined !!'
        endif
        !
      enddo
      write(*,'(2X,62A)')('-',i=1,62)
      !
      if(limmbou) then
        write(*,'(2X,A)')'                   *** Immersed Boundary ON ***'
        if(trim(ibmode)=='stl') then
          write(*,'(2X,A,A)')'solid body file: ',trim(solidfile)
          write(*,'(2X,62A)')('-',i=1,62)
        elseif(trim(ibmode)=='grid') then
          write(*,'(2X,A,A)')' solid nodes are defined in grid: ',trim(gridfile)
          write(*,'(2X,62A)')('-',i=1,62)
          stop ' !! NOT READY YET !!'  
        elseif(trim(ibmode)=='udf') then
          write(*,'(2X,A,A)')' solid nodes are user defined'
          write(*,'(2X,A,A)')' solid geom: ',trim(solidfile)
          write(*,'(2X,62A)')('-',i=1,62)
        else
          print*,ibmode
          stop ' !! ibmode not defined !!'
        endif
      endif
      !

      write(*,'(2X,A)')'                      *** Turbulence model ***'
      !
      if(trim(turbmode)=='none') then
        write(*,'(35X,A)')'          no turbulence model'
      elseif(trim(turbmode)=='k-omega') then
        write(*,'(35X,A)')' the Menter SST k-omega model'
      elseif(trim(turbmode)=='B-L') then
        write(*,'(35X,A)')' the Baldwin-Lomax model'
      elseif(trim(turbmode)=='udf1') then
        write(*,'(35X,A)')'         user defined model 1'
      else
        print*,' !! ERROR in defining turbulence model: ',turbmode
        stop
      endif
      !
      write(*,'(2X,62A)')('-',i=1,62)
      !
      write(*,'(2X,A)')'                          *** i/o mode ***'
      if(iomode=='s') then
        write(*,'(35X,A)')'                stream output'
      elseif(iomode=='h') then
        write(*,'(35X,A)')'            structured output'
      elseif(iomode=='n') then
        write(*,'(35X,A)')'                    no output'
      else
        print*,' !! ERROR in defining iomode: ',iomode
        stop
      endif
      !
      write(*,'(2X,62A)')('-',i=1,62)
      !
      write(*,'(2X,A)')'                 *** Initialising method model ***'
      if(lrestart) then
        write(*,'(2X,A62)')' restart a previous computation'
      else
        if(ninit==1) then
          write(*,'(2X,A62)')'          initialise by using a profile'
        elseif(ninit==2) then
          write(*,'(2X,A62)')' initialise by reading a flowini2d file'
        elseif(ninit==3) then
          write(*,'(2X,A62)')' initialise by reading a flowini3d file'
        else
          write(*,'(2X,A62)')' initialise by a user defined way'
        endif
      endif
      write(*,'(2X,62A)')('-',i=1,62)
      !
      if(testmode=='test') then
        write(*,'(2X,A)')'                          !!! TEST Mode !!!'
        write(*,'(2X,62A)')('-',i=1,62)
      endif
      !
    endif
    !
  end subroutine infodisp
  !+-------------------------------------------------------------------+
  !| The end of the subroutine infodisp.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read input file of defining and        |
  !|  controlling a simulation                                         |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 06-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readinput(inspect)
    !
    use commvar
    use parallel,only : bcast,mpibar
    use sponge_layer, only : spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km
    use parallel,only : bcast
    use cmdefne, only : readkeyboad,case_input_path
    use bc,      only : bctype,twall,xslip,turbinf,xrhjump,angshk,pout
    use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use case_model_options, only: reset_model_options,read_model_group,publish_model_options,write_model_option_receipt
    use numerical_forms, only: convection_form,keep_configuration_error,filter_scheme,filter_scope, &
      compact_filter_selected,viscous_form, &
      me6_configuration_error,profile_nscbc_boundary_layout,ldc_boundary_layout,profile_state_boundary_layout
    use mpi, only: MPI_COMM_WORLD
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    use single_temperature_mechanism_data, only: mechanism_species=>num_species
    use single_temperature_runtime, only: premixed_boundary_enabled,inlet_temperature,inlet_mass_flux, &
      inlet_mass_fractions,outlet_pressure
#endif
    !
#ifdef COMB
    use thermchem,only: chemrep,chemread,thermdyn
#endif
    !
    ! local data
    logical,optional,intent(in) :: inspect
    logical :: lfex
    character(len=1024) :: inputfile
    character(len=4096) :: lineread
    character(len=512) :: detail
    character(len=20) :: group
    character(len=20),parameter :: groups(*)=[character(len=20) :: &
      'case_options','mesh','physics','numerics','boundary','initialization','sponge','species_transport', &
      'boundary_options','transport_options','initial_conditions','precision_options','chemistry' &
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      ,'premixed_boundary' &
#endif
      ]
    logical :: seen(size(groups))
    integer :: n,fh,i,ios,group_index
    real(real_kind) :: missing
    namelist /case_options/ flowtype,use_gpu,ltimrpt,iomode
    namelist /mesh/ ia,ja,ka,lihomo,ljhomo,lkhomo,lreadgrid,lfftk,gridfile,benchmark_tgv_tiles
#ifdef COMB
    namelist /physics/ nondimen,diffterm,lcomb,num_species,turbmode,ref_tem,ref_vel,ref_len,ref_den, &
      reynolds,mach,odetype,chemfile
#else
    namelist /physics/ nondimen,diffterm,lcomb,num_species,turbmode,ref_tem,ref_vel,ref_len,ref_den,reynolds,mach
#endif
    namelist /numerics/ conschm,difschm,rkscheme,recon_schem,lchardecomp,bfacmpld,shkcrt,lfilter,alfa_filter,kcutoff, &
      convection_form,filter_scheme,filter_scope,viscous_form
    namelist /boundary/ bctype,twall,xslip,turbinf,pout,xrhjump,angshk
    namelist /initialization/ lrestart,ninit,limmbou,ibmode,solidfile
    namelist /sponge/ spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km,spg_def
    namelist /species_transport/ schmidt
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    namelist /premixed_boundary/ inlet_temperature,inlet_mass_flux,inlet_mass_fractions,outlet_pressure
#endif
    !
    if(mpirank==0) then
      !
      testmode='....'
      inputfile='datin/input.case'
      !
      call readkeyboad(inputfile)
      if(len_trim(inputfile)==0) inputfile='datin/input.case'
      case_input_path=inputfile
      run_control_path=inputfile(:scan(trim(inputfile),'/',back=.true.))//'input.run'
      !
      call readkeyboad(testmode)
      if(len_trim(testmode)==0) testmode='....'
      !
      fh=get_unit()
      !
      open(fh,file=trim(inputfile),status='old',action='read',iostat=ios,iomsg=detail)
      if(ios/=0) call reject_case_input(inputfile,detail)
      call reset_model_options()
      ! Inventory groups once; native namelist reads below do all value parsing.
      seen=.false.
      do
        read(fh,'(A)',iostat=ios,iomsg=detail) lineread
        if(is_iostat_end(ios)) exit
        if(ios/=0) call reject_case_input(inputfile,detail)
        lineread=adjustl(lineread)
        if(lineread(1:1)/='&') cycle
        n=scan(lineread(2:),' ,'//achar(9)//achar(13)//'/!')
        if(n==0) n=len_trim(lineread)
        group=lineread(2:n)
        do i=1,len_trim(group)
          if(group(i:i)>='A'.and.group(i:i)<='Z') group(i:i)=achar(iachar(group(i:i))+32)
        enddo
        if(group=='end') cycle
        group_index=0
        do i=1,size(groups)
          if(group==groups(i)) group_index=i
        enddo
        if(group_index==0) call reject_case_input(inputfile,'unknown group: '//trim(group))
        if(seen(group_index)) call reject_case_input(inputfile,'duplicate group: '//trim(group))
        seen(group_index)=.true.
      enddo
      if(.not.all(seen(1:5))) call reject_case_input(inputfile, &
        'required groups: case_options, mesh, physics, numerics, boundary')
      missing=ieee_value(0.e0_real_kind,ieee_quiet_nan)
      flowtype='';use_gpu=.false.;ltimrpt=.false.;iomode='h'
      ia=-1;ja=-1;ka=-1
      benchmark_tgv_tiles=1
      lihomo=.false.;ljhomo=.false.;lkhomo=.false.;lreadgrid=.false.;lfftk=.false.
      gridfile='datin/grid.h5'
      nondimen=.true.;diffterm=.true.;lcomb=.false.;num_species=0;turbmode='none'
      ref_tem=missing;reynolds=missing;mach=missing
      ref_vel=0.e0_real_kind;ref_len=0.e0_real_kind;ref_den=0.e0_real_kind
      conschm='';difschm='';rkscheme='';recon_schem=3;lchardecomp=.false.
      convection_form='standard'
      viscous_form='standard'
      filter_scheme=''
      filter_scope='xyz'
      bfacmpld=0.3e0_real_kind;shkcrt=0.05e0_real_kind;lfilter=.false.;alfa_filter=missing;kcutoff=-1
      bctype=-huge(0);twall=0.e0_real_kind;xslip=missing;turbinf='';pout=1.e0_real_kind
      xrhjump=missing;angshk=missing
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      premixed_boundary_enabled=seen(14)
      inlet_temperature=0._real_kind;inlet_mass_flux=0._real_kind;outlet_pressure=0._real_kind
      inlet_mass_fractions=0._real_kind
      if(premixed_boundary_enabled) inlet_mass_fractions=missing
#endif
      lrestart=.false.;ninit=0;limmbou=.false.;ibmode='';solidfile=''
      spg_i0=0;spg_im=0;spg_j0=0;spg_jm=0;spg_k0=0;spg_km=0;spg_def='layer'
#ifdef COMB
      odetype='';chemfile=''
#endif
      if(allocated(schmidt)) deallocate(schmidt)
      do group_index=1,size(groups)
        if(.not.seen(group_index)) cycle
        rewind(fh)
        select case(group_index)
        case(1);read(fh,nml=case_options,iostat=ios,iomsg=detail)
        case(2);read(fh,nml=mesh,iostat=ios,iomsg=detail)
        case(3)
          read(fh,nml=physics,iostat=ios,iomsg=detail)
          if(ios==0) then
            if(num_species<0) call reject_case_input(inputfile,'num_species must be nonnegative')
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
            if(lcomb) then
              if(num_species/=0.and.num_species/=mechanism_species) &
                call reject_case_input(inputfile,'num_species must match the compiled single-temperature mechanism')
              num_species=mechanism_species
            endif
#endif
            allocate(schmidt(num_species))
            schmidt=missing
          endif
        case(4);read(fh,nml=numerics,iostat=ios,iomsg=detail)
        case(5);read(fh,nml=boundary,iostat=ios,iomsg=detail)
        case(6);read(fh,nml=initialization,iostat=ios,iomsg=detail)
        case(7);read(fh,nml=sponge,iostat=ios,iomsg=detail)
        case(8);read(fh,nml=species_transport,iostat=ios,iomsg=detail)
        case(9:13);call read_model_group(fh,trim(groups(group_index)),ios,detail)
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
        case(14);read(fh,nml=premixed_boundary,iostat=ios,iomsg=detail)
#endif
        end select
        if(ios/=0) call reject_case_input(inputfile,trim(groups(group_index))//': '//trim(detail))
      enddo
      if(len_trim(flowtype)==0) call reject_case_input(inputfile,'flowtype is required')
      if(min(ia,ja,ka)<0.or.max(ia,ja,ka)==0) call reject_case_input(inputfile,'ia/ja/ka must define the grid')
      if(any(benchmark_tgv_tiles<1)) call reject_case_input(inputfile,'benchmark_tgv_tiles must be positive')
      if(any(mod([ia,ja,ka],benchmark_tgv_tiles)/=0)) &
        call reject_case_input(inputfile,'benchmark_tgv_tiles must divide the global intervals')
      if(.not.ieee_is_finite(ref_tem).or.ref_tem<=0.e0_real_kind) &
        call reject_case_input(inputfile,'positive finite ref_tem is required')
      if(nondimen) then
        if(.not.all(ieee_is_finite([reynolds,mach])).or.min(reynolds,mach)<=0.e0_real_kind) &
          call reject_case_input(inputfile,'positive finite reynolds and mach are required for nondimen=t')
      else
        if(.not.all(ieee_is_finite([ref_vel,ref_len,ref_den])).or.min(ref_vel,ref_len,ref_den)<=0.e0_real_kind) &
          call reject_case_input(inputfile,'positive finite ref_vel/ref_len/ref_den are required for nondimen=f')
      endif
      if(len_trim(conschm)==0.or.len_trim(difschm)==0.or.len_trim(rkscheme)==0) &
        call reject_case_input(inputfile,'conschm, difschm and rkscheme are required')
      if(any(bctype==-huge(0))) call reject_case_input(inputfile,'all six bctype values are required')
      if(lfilter.and..not.ieee_is_finite(alfa_filter)) call reject_case_input(inputfile,'alfa_filter is required')
      if(lfftk.and.kcutoff<0) call reject_case_input(inputfile,'nonnegative kcutoff is required for lfftk=t')
      if(any((bctype==41.or.bctype==411).and.(.not.ieee_is_finite(twall).or.twall<=0.e0_real_kind))) &
        call reject_case_input(inputfile,'bctype=41/411 requires positive finite twall on each selected face')
      if(any(bctype==411.or.bctype==421).and..not.ieee_is_finite(xslip)) &
        call reject_case_input(inputfile,'bctype=411/421 requires the shared xslip')
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(.not.premixed_boundary_enabled) then
#endif
      if(any(bctype==11).and.len_trim(turbinf)==0) &
        call reject_case_input(inputfile,'bctype=11 requires the shared turbinf')
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      endif
#endif
      if((trim(flowtype)=='swbli'.or.trim(flowtype)=='swbli_prescribed').and.any(bctype==51)) then
        if(.not.all(ieee_is_finite([xrhjump,angshk]))) &
          call reject_case_input(inputfile,'swbli bctype=51 requires xrhjump and angshk')
      endif
      if(.not.ieee_is_finite(pout)) call reject_case_input(inputfile,'pout must be finite')
      if(lreadgrid.and.len_trim(gridfile)==0) call reject_case_input(inputfile,'gridfile is required')
      if(limmbou.and.(len_trim(ibmode)==0.or.len_trim(solidfile)==0)) &
        call reject_case_input(inputfile,'ibmode and solidfile are required for limmbou=t')
      if(num_species>0.and..not.lcomb) then
        if(.not.all(ieee_is_finite(schmidt)).or.any(schmidt<=0.e0_real_kind)) &
          call reject_case_input(inputfile,'species_transport requires positive finite Schmidt numbers')
      endif
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
      if(premixed_boundary_enabled.and..not.lcomb) &
        call reject_case_input(inputfile,'premixed_boundary requires fixed single-temperature chemistry')
      if(lcomb) then
        if(.not.use_gpu.or.nondimen.or..not.diffterm.or.lfilter.or.lfftk.or.lchardecomp.or.limmbou.or. &
           trim(turbmode)/='none'.or.conschm/='643e'.or.difschm/='643e'.or.rkscheme/='rk3'.or. &
           convection_form/='standard'.or.viscous_form/='standard') &
          call reject_case_input(inputfile,'fixed single temperature requires GPU, SI, standard 643e/643e RK3 without filtering')
        if(min(ia,ja,ka)<hm.or. &
           any([spg_i0,spg_im,spg_j0,spg_jm,spg_k0,spg_km]/=0)) &
          call reject_case_input(inputfile,'fixed single-temperature transport requires a 3D mesh without a sponge')
        if(trim(flowtype)=='singleswbli') then
          if(premixed_boundary_enabled.or.lihomo.or.ljhomo.or..not.lkhomo.or..not.lreadgrid.or. &
            any(bctype/=[11,50,41,51,1,1]).or.recon_schem/=3.or. &
            .not.ieee_is_finite(twall(3)).or.twall(3)<=0._real_kind) &
            call reject_case_input(inputfile,'single-temperature SWBLI requires 11/50/41/51, periodic z, wall T and MP7')
        else if(premixed_boundary_enabled) then
          if(lihomo.or..not.(ljhomo.and.lkhomo).or.any(bctype/=[11,21,1,1,1,1]).or..not.lreadgrid) &
            call reject_case_input(inputfile,'premixed_boundary requires a read grid with open x and periodic y/z')
          if(.not.all(ieee_is_finite([inlet_temperature,inlet_mass_flux,outlet_pressure,inlet_mass_fractions])).or. &
             min(inlet_temperature,inlet_mass_flux,outlet_pressure)<=0._real_kind.or. &
             any(inlet_mass_fractions<0._real_kind).or. &
             abs(sum(inlet_mass_fractions)-1._real_kind)>128._real_kind*epsilon(1._real_kind)) &
            call reject_case_input(inputfile,'premixed_boundary requires finite positive SI targets and closed mass fractions')
        else if(.not.(lihomo.and.ljhomo.and.lkhomo).or.any(bctype/=1)) then
          call reject_case_input(inputfile,'fixed single temperature requires periodic faces or premixed_boundary')
        endif
        if(ninit/=3.or.lrestart) call reject_case_input(inputfile,'fixed single temperature requires ninit=3 and lrestart=f')
      endif
#elif !defined(COMB) && !defined(ASTR_AIR5_CHEMISTRY)
      if(lcomb) call reject_case_input(inputfile,'lcomb=t requires a chemistry-capable build')
#endif
#ifdef COMB
      if(lcomb) then
        if(len_trim(odetype)==0.or.len_trim(chemfile)==0) &
          call reject_case_input(inputfile,'COMB requires odetype and chemfile')
        inquire(file=trim(chemfile),exist=lfex)
        if(.not.lfex) call reject_case_input(inputfile,'chemfile not found: '//trim(chemfile))
      endif
#endif
      detail=keep_configuration_error(conschm,difschm,num_species,lcomb,bctype,turbmode)
      if(len_trim(detail)>0) call reject_case_input(inputfile,trim(detail))
      if((convection_form=='keep'.or.viscous_form=='me6_opti').and.ldc_boundary_layout(bctype)) then
        if(flowtype/='ldcavity'.or.lihomo.or.ljhomo.or..not.lkhomo) &
          call reject_case_input(inputfile,'LDC boundary layout requires ldcavity, physical x/y and periodic z')
      endif
      if((convection_form=='keep'.or.viscous_form=='me6_opti').and.profile_state_boundary_layout(bctype)) then
        if(lihomo.or.ljhomo.or..not.lkhomo.or.flowtype/='bl'.or.(turbinf/='prof'.and.turbinf/='intp')) &
          call reject_case_input(inputfile,'State-profile boundaries require prof/intp inlet, physical x/y and periodic z')
      endif
      if((convection_form=='keep'.or.viscous_form=='me6_opti').and.any(bctype/=1)) then
        if(profile_nscbc_boundary_layout(bctype)) then
          if(lihomo.or.ljhomo.or..not.lkhomo.or.flowtype/='bl'.or.(turbinf/='prof'.and.turbinf/='intp')) &
            call reject_case_input(inputfile,'Low-order profile NSCBC requires prof/intp inflow, physical x/y and periodic z')
        else
          if(any([lihomo,ljhomo,lkhomo].neqv. &
            [all(bctype(1:2)==1),all(bctype(3:4)==1),all(bctype(5:6)==1)])) &
            call reject_case_input(inputfile,'KEEP periodic flags must agree with its physical boundary axes')
        endif
      endif
      detail=me6_configuration_error(num_species,lcomb,bctype,turbmode,diffterm,difschm)
      if(len_trim(detail)>0) call reject_case_input(inputfile,trim(detail))
      if(viscous_form=='me6_opti'.and.real_bytes/=8) call reject_case_input(inputfile,'ME6 is currently FP64 only')
      if(len_trim(filter_scheme)>0.and.filter_scheme/='explicit10'.and.filter_scheme/='compact10') &
        call reject_case_input(inputfile,'filter_scheme must be explicit10 or compact10')
      if(filter_scope/='xyz'.and.filter_scope/='y'.and.filter_scope/='y-wall5') &
        call reject_case_input(inputfile,'filter_scope must be xyz, y or y-wall5')
      if(lfilter.and.filter_scope/='xyz') then
        if(.not.compact_filter_selected(conschm,difschm).or.lcomb.or.num_species/=0) &
          call reject_case_input(inputfile,'Directional filter_scope requires a nonreacting compact filter')
#ifdef _CUDA
        if(use_gpu) call reject_case_input(inputfile,'Directional filter_scope uses the CPU or C++ GPU compact filter')
#endif
        if(filter_scope=='y-wall5') then
          if(flowtype/='channel'.or.any(bctype/=[1,1,41,41,1,1]).or.ja<11) &
            call reject_case_input(inputfile,'filter_scope=y-wall5 needs two bc41 channel walls and at least 11 y intervals')
        endif
      endif
      if(.not.ieee_is_finite(alfa_filter)) alfa_filter=0.e0_real_kind
      if(.not.ieee_is_finite(xslip)) xslip=0.e0_real_kind
      if(.not.ieee_is_finite(xrhjump)) xrhjump=0.e0_real_kind
      if(.not.ieee_is_finite(angshk)) angshk=0.e0_real_kind
      if(.not.ieee_is_finite(reynolds)) reynolds=0.e0_real_kind
      if(.not.ieee_is_finite(mach)) mach=0.e0_real_kind
      close(fh)
      print*,' >> ',trim(inputfile),' ... done'
      !
    endif !mpirank==0
    call publish_model_options(MPI_COMM_WORLD)
    call bcast(run_control_path)
    call bcast(case_input_path)
    !
    call bcast(ia)
    call bcast(ja)
    call bcast(ka)
    call bcast(benchmark_tgv_tiles)
    !
    call bcast(lihomo)
    call bcast(ljhomo)
    call bcast(lkhomo)
#ifdef ASTR_FIXED_SINGLE_TEMPERATURE
    call bcast(premixed_boundary_enabled)
    call bcast(inlet_temperature)
    call bcast(inlet_mass_flux)
    call bcast(outlet_pressure)
    call bcast(inlet_mass_fractions)
#endif
    call bcast(lreadgrid)
    call bcast(lfftk)
    call bcast(limmbou)
    call bcast(lchardecomp)
    call bcast(ltimrpt)
    call bcast(use_gpu)
    !
    call bcast(lrestart)
    !
    call bcast(flowtype)
    do i=1,len(flowtype)
      if(flowtype(i:i)==char(0) .or. flowtype(i:i)==char(13)) flowtype(i:i)=' '
    enddo
    call bcast(turbmode)
    call bcast(iomode)
    call bcast(ibmode)
    !
    call bcast(conschm)
    call bcast(convection_form)
    call bcast(viscous_form)
    if(mpirank==0.and.viscous_form=='me6_opti') write(*,'(A)') &
      'ASTR_VISCOUS_FORM=me6_opti; private sixth-order half gradients; difschm does not replace this viscous operator'
    call bcast(filter_scheme)
    call bcast(filter_scope)
    if(mpirank==0.and.convection_form=='keep') write(*,'(A)') &
      'CONVECTION FORM: original arithmetic-average KEEP'
    call bcast(difschm)
    call bcast(gridfile)
    call bcast(solidfile)
    !
    call bcast(nondimen)
    call bcast(diffterm)
    call bcast(rkscheme)
    call bcast(lfilter)
    !
    call bcast(alfa_filter)
    call bcast(bfacmpld)
    call bcast(shkcrt)
    call bcast(kcutoff)
    !
    call bcast(ref_tem)
    call bcast(ref_vel)
    call bcast(ref_len)
    call bcast(ref_den)
    !
    call bcast(reynolds)
    call bcast(mach)
    !
    call bcast(recon_schem)
    call bcast(num_species)
    call bcast(schmidt,num_species)
    !
    call bcast(bctype)
    call bcast(twall)
    call bcast(xslip)
    call bcast(ninit)
    call bcast(pout)
    !
    call bcast(spg_i0)
    call bcast(spg_im)
    call bcast(spg_j0)
    call bcast(spg_jm)
    call bcast(spg_k0)
    call bcast(spg_km)
    call bcast(spg_def)
    !
    call bcast(turbinf)
    call bcast(xrhjump)
    call bcast(angshk)
    call bcast(testmode)
    call bcast(lcomb)
#ifdef COMB
    call bcast(odetype)
    call bcast(chemfile)
#endif
    if(present(inspect)) then
      if(inspect) then
        write(inputfile,'(A,I6.6,A)') 'case_input.rank',mpirank,'.nml'
        open(newunit=fh,file=trim(inputfile),status='replace',action='write',delim='quote')
        write(fh,nml=case_options)
        write(fh,nml=mesh)
        write(fh,nml=physics)
        write(fh,nml=numerics)
        write(fh,nml=boundary)
        write(fh,nml=initialization)
        write(fh,nml=sponge)
        if(num_species>0) write(fh,nml=species_transport)
        call write_model_option_receipt(fh)
        close(fh)
        return
      endif
    endif
    !
    call readslic
    !
#ifdef COMB
    call mpibar
    !
    ! every mpirank must read chem.dat
    if(.not.(nondimen)) then
      !
      call chemread(trim(chemfile))
      !
      call thermdyn
      !
      if(mpirank==0) call chemrep('./chemrep.dat')
      if(mpirank==0) print*,' >> ',trim(chemfile),' ... done.'
      !
    endif
    !
#endif
  !
  end subroutine readinput
  subroutine reject_case_input(path,message)
    use mpi, only: MPI_Abort,MPI_COMM_WORLD
    character(*),intent(in) :: path,message
    integer :: abort_status
    write(*,'(4A)') 'ASTR_CASE rejected ',trim(path),': ',trim(message)
    call MPI_Abort(MPI_COMM_WORLD,90,abort_status)
  end subroutine reject_case_input
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readinput.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read a file that is sued to control    |
  !| computation.                                                      |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 09-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine read_run_input()
    use mpi, only: MPI_COMM_WORLD,MPI_Abort
    use commvar, only: deltat
    use run_control_runtime, only: initialize_run_control,active_run
    use timestep_control, only: timestep_fixed
    logical :: ok
    integer :: abort_status
    character(512) :: message
    call initialize_run_control(trim(run_control_path),MPI_COMM_WORLD,ok,message)
    if(.not.ok) then
      if(mpirank==0) write(*,'(2A)') 'ASTR_RUN startup rejected: ',trim(message)
      call MPI_Abort(MPI_COMM_WORLD,90,abort_status)
    endif
    call apply_run_input()
    if(mpirank==0) write(*,'(A,I0,A,ES24.16E3,A,I0)') &
      'ASTR_RUN startup max_steps=',active_run%max_steps,' stop_time=',active_run%stop_time,' list_steps=',active_run%list_steps
    ! Automatic startup obtains its real first dt only after the flow is ready.
    deltat=0.e0_real_kind
    if(active_run%timestep%mode==timestep_fixed) deltat=active_run%timestep%fixed_dt
  end subroutine read_run_input

  subroutine apply_run_input()
    use commvar, only: lwsequ,lwslic,lavg,maxstep,feqchkpt,feqwsequ,feqslice,feqlist,feqavg,lcracon
    use run_control_runtime, only: active_run
    lwsequ=.false.;lwslic=.false.
    lavg=active_run%statistics%enabled
    lcracon=active_run%crashfix
    maxstep=huge(maxstep)-1
    if(active_run%max_steps>=0) maxstep=active_run%max_steps
    feqlist=active_run%list_steps
    ! Legacy diagnostic cadence only; file output has its own input.output schedule.
    feqchkpt=max(1_int64,feqlist)
    feqwsequ=1;feqslice=1
    feqavg=active_run%statistics%sample_steps
  end subroutine apply_run_input
  !+-------------------------------------------------------------------+
  !| End of named runtime input setup.                                |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read a file that defines monitors.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 13-07-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readslic
    !
    use commvar, only : islice,jslice,kslice,ia,ja,ka
    use parallel,only : bcast
    !
    ! local data
    character(len=64) :: inputfile
    logical :: lexist
    integer :: fh
    !
    if(mpirank==0) then
      !
      inputfile='datin/slice.dat'
      inquire(file=trim(inputfile), exist=lexist)
      if(lexist) then
        !
        fh=get_unit()
        open(fh,file=trim(inputfile),action='read')
        read(fh,*)
        read(fh,*)islice,jslice,kslice
        close(fh)
        print*,' >> ',trim(inputfile),' ... done'
        !
      else
        islice=-1
        jslice=-1
        kslice=-1
      endif
      !
      if(islice>=0 .and. islice<=ia) then
        write(*,'(A,I0,A)')'  ** silce cut at i: ',islice,' is to save'
      endif
      if(jslice>=0 .and. jslice<=ja) then
        write(*,'(A,I0,A)')'  ** silce cut at j: ',jslice,' is to save'
      endif
      if(kslice>=0 .and. kslice<=ka) then
        write(*,'(A,I0,A)')'  ** silce cut at k: ',kslice,' is to save'
      endif
      !
    endif
    !
    call bcast(islice)
    call bcast(jslice)
    call bcast(kslice)
    !
  end subroutine readslic
  !
  subroutine readmonc
    !
    use commvar, only : nmonitor,imon,islice,jslice,kslice,ia,ja,ka
    use parallel,only : bcast
    use commcal, only : monitorsearch
    use utility, only : isnum
    !
    ! local data
    character(len=64) :: inputfile
    character(len=32) :: c1,c2,c3
    logical :: lexist
    integer :: ios,bignum,ncou,i,n,fh
    integer,allocatable :: ijk(:,:)
    real(real_kind),allocatable :: xyz(:,:)
    !
    bignum=1024
    allocate(ijk(1:bignum,4),xyz(1:bignum,4))
    !
    ijk=-1
    !
    !
    if(mpirank==0) then
      !
      inputfile='datin/monitor.dat'
      inquire(file=trim(inputfile), exist=lexist)
      !
      ncou=0
      !
      if(lexist) then
        !
        fh=get_unit()
        !
        open(fh,file=trim(inputfile),action='read')
        read(fh,*,iostat=ios)
        if(ios.ne.0) then
          nmonitor=0
        endif
        write(*,'(2X,62A)')('-',i=1,62)
        write(*,'(2X,A)')'                     *** monitor points ***'
        do while(ios==0)
          !
          read(fh,*,iostat=ios)c1,c2,c3
          if(ios==0) then
            !
            ncou=ncou+1
            !
            if(isnum(c1)==1) then
              !
              read(c1,*)ijk(ncou,1)
              read(c2,*)ijk(ncou,2)
              read(c3,*)ijk(ncou,3)
              ijk(ncou,4)=ncou
              !
              write(*,'(24X,I3,A,3(I12))')ijk(ncou,4),':',ijk(ncou,1:3)
              !
            elseif(isnum(c1)==2 .or. isnum(c1)==3 .or. isnum(c1)==4) then
              !
              read(c1,*)xyz(ncou,1)
              read(c2,*)xyz(ncou,2)
              read(c3,*)xyz(ncou,3)
              xyz(ncou,4)=real(ncou,real_kind)
              !
              write(*,'(24X,I3,A,3(F12.6))')ncou,':',xyz(ncou,:)
            else
              print*,'ncou=',ncou
              stop ' !! ERROR 1 @ readmon'
            endif
            !
          else
            exit
          endif
          !
        enddo
        write(*,'(2X,62A)')('-',i=1,62)
        close(fh)
        print*,' >> ',trim(inputfile),' ... done'
        !
      endif
      !
      inputfile='datin/slice.dat'
      inquire(file=trim(inputfile), exist=lexist)
      if(lexist) then
        !
        fh=get_unit()
        open(fh,file=trim(inputfile),action='read')
        read(fh,*)
        read(fh,*)islice,jslice,kslice
        close(fh)
        print*,' >> ',trim(inputfile),' ... done'
        !
      else
        islice=-1
        jslice=-1
        kslice=-1
      endif
      !
      if(islice>=0 .and. islice<=ia) then
        write(*,'(A,I0,A)')'  ** silce cut at i: ',islice,' is to save'
      endif
      if(jslice>=0 .and. jslice<=ja) then
        write(*,'(A,I0,A)')'  ** silce cut at j: ',jslice,' is to save'
      endif
      if(kslice>=0 .and. kslice<=ka) then
        write(*,'(A,I0,A)')'  ** silce cut at k: ',kslice,' is to save'
      endif
      !
    endif
    !
    call bcast(ncou)
    call bcast(islice)
    call bcast(jslice)
    call bcast(kslice)
    !
    if(ncou>0) then
      !
      call bcast(ijk(1:ncou,:))
      call bcast(xyz(1:ncou,:))
      !
      call monitorsearch(ijk(1:ncou,:),xyz(1:ncou,:),imon,nmonitor)
      !
      ! if(nmonitor>0) then
      !   do n=1,nmonitor
      !     print*,mpirank,'|',n,':',imon(n,:)
      !   enddo
      ! endif
      !
    else
      nmonitor=0
    endif
    !
    ! call mpistop
    !
  end subroutine readmonc
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readmonc.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to output monitor files.                  |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 07-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writemon(completed_time)
    !
    use commvar, only: nmonitor,imon,nstep,time,pinf,deltat,flowtype
    use commarray, only : x,rho,vel,prs,tmp,dvel,dtmp
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_monitor, only: write_air5_flow_monitor
#ifdef ASTR_GPU_CPP
    use fluid_runtime, only: cpp_device_context
#endif
#endif
    real(real_kind),intent(in),optional :: completed_time
    !
    ! local data
    integer :: n,i,j,k,ios,ns
    integer,allocatable,save :: fh(:),record(:)
    logical,save :: firstcall = .true.
    logical :: lexist
    character(len=4) :: moname
    character(len=64) :: filename
    character(len=32) :: c1
    real(real_kind) :: rtime
    !
#ifdef ASTR_AIR5_CHEMISTRY
    if(trim(flowtype)=='air5hbl'.or.trim(flowtype)=='air5sbli') then
      ! AIR5 probes use the completed coupled state on both backends.
      if(present(completed_time))then
#ifdef ASTR_GPU_CPP
        call write_air5_flow_monitor(completed_time,cpp_device_context())
#else
        call write_air5_flow_monitor(completed_time)
#endif
      endif
      return
    endif
#endif
    if(present(completed_time)) return
    if(nmonitor>0) then
      !
      if(firstcall) then
        !
        allocate(fh(nmonitor),record(1:nmonitor))
        !
        record=0
        !
        do n=1,nmonitor
          !
          i=imon(n,1)
          j=imon(n,2)
          k=imon(n,3)
          !
          write(moname,'(i4.4)')imon(n,4)
          filename='monitor/monitor'//moname//'.dat'
          !
          fh(n)=get_unit()
          !
          inquire(file=trim(filename), exist=lexist)
          open(fh(n),file=trim(filename),access='direct',recl=8*11)
          !
          if(nstep==0 .or. (.not.lexist)) then
            ! create new monitor files
            ! write(fh(n),'(A,3(1X,I0))')'#',imon(n,1)+ig0,              &
            !                                imon(n,2)+jg0,imon(n,3)+kg0
            ! write(fh(n),'(A,3(1X,E15.7E3))')'#',x(i,j,k,1:3)
            ! write(fh(n),"(A7,1X,A13,15(1X,A20))")'nstep','time',        &
            !             'u','v','w','ro','p','t','dudx','dudy','dudz',  &
            !                 'dvdx','dvdy','dvdz','dwdx','dwdy','dwdz'
            ! write(*,'(3(A),I0)')'   ** create monitor file ',          &
            !                       trim(filename),' using handle: ',fh(n)
          else
            !
            ! ios=0
            ! do while(ios==0)
            !   read(fh(n),*,iostat=ios)c1
            !   !
            !   if(IsNum(c1)==1) then
            !     read(c1,*)ns
            !     !
            !     if(ns==nstep) exit
            !     !
            !   endif
            !   !
            ! enddo
            ! if(ios<0) backspace(fh(n))
            !
            ns=0
            do while(ns<nstep-1)
              record(n)=record(n)+1
              !
              read(fh(n),rec=record(n))ns,rtime
              ! if(n==3) print*,mpirank,'|',record(n),ns,rtime
            enddo
            !
            write(*,*)'   ** resume monitor file ',          &
                            trim(filename),' at nstep: ',ns, &
                                         'record:',record(n)
            !
          endif
          !
        enddo
        !
        firstcall=.false.
        !
      endif
      !
      do n=1,nmonitor
        i=imon(n,1)
        j=imon(n,2)
        k=imon(n,3)
        ! write(fh(n),"(I7,1X,E13.6E2,15(1X,E20.13E2))")nstep,time,     &
        !     vel(i,j,k,1:3),rho(i,j,k),prs(i,j,k)/pinf,tmp(i,j,k),     &
        !     dvel(i,j,k,1,:),dvel(i,j,k,2,:),dvel(i,j,k,3,:)
        record(n)=record(n)+1
        ! write(fh(n),rec=record(n))nstep,time,prs(i,j,k),dvel(i,j,k,1,2)
        write(fh(n),rec=record(n))nstep,time,vel(i,j,k,1:3),tmp(i,j,k),prs(i,j,k), &
                                  dvel(i,j,k,1,2),dvel(i,j,k,2,1),dtmp(i,j,k,1:2)
        ! write(*,*)nstep,time,vel(i,j,k,:),rho(i,j,k),prs(i,j,k), &
        !                        tmp(i,j,k),dvel(i,j,k,:,:)
      enddo
      !
    else
      return
    endif
    !
    return
    !
  end subroutine writemon
  !+-------------------------------------------------------------------+
  !| The end of the subroutine writemon.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read grid file.                        |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 07-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readgrid(gridh5file)
    !
    use commvar,   only : im,jm,km,limmbou,ibmode,nondimen
    use commarray, only : x,nodestat
    use hdf5io
    !
    character(len=*),intent(in) :: gridh5file
    character(len=16) :: grid_read
    integer :: env_status
    logical :: independent
    !
    independent=.false.
    if(mpirank==0) then
      call get_environment_variable('ASTR_GRID_HDF5_READ',grid_read,status=env_status)
      if(env_status/=1) then
        if(env_status/=0.or.grid_read/='independent') error stop 'ASTR_GRID_HDF5_READ must be independent or unset'
        if(iomode/='h') error stop 'independent HDF5 grid read requires structured input (iomode=h)'
        independent=.true.
        print*, ' ** HDF5 grid read: independent rank-local hyperslabs'
      endif
    endif
    call bcast(independent)
    call h5io_init(filename=gridh5file,mode='read',independent_read=independent)
    call h5read(varname='x',var=x(0:im,0:jm,0:km,1),mode=iomode)
    call h5read(varname='y',var=x(0:im,0:jm,0:km,2),mode=iomode)
    call h5read(varname='z',var=x(0:im,0:jm,0:km,3),mode=iomode)
    !
    !if(.not.nondimen) x(:,:,:,:)=x(:,:,:,:)*1.d-3 
    ! rescale the grid.h5 instead of doing it here
    !
    if(limmbou .and. trim(ibmode)=='grid') then
      call h5read(varname='nodestat',var=nodestat(0:im,0:jm,0:km))
    endif
    !
    call h5io_end
    !
    return
    !
  end subroutine readgrid
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readinput.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read STL file that defines a solid body!
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 01-07-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readsolid(inputfile)
    !
    use commtype,  only : solid,triangle
    use commvar,   only : immbody,nsolid
    use stlaio
    !
    ! arguments
    character(len=*),intent(in) :: inputfile
    !
    ! local data
    logical :: lstl
    integer :: solid_num,node_num,face_num,text_num,jso
    !
    print*,' >> solid body: '
    !
    nsolid=num_solid(trim(inputfile))
    !
    allocate(immbody(1:nsolid))
    !
    write(*,'(A,I0)')'    ** number of solids : ',nsolid
    !
    do jso=1,nsolid
      immbody(jso)%num_face=num_face_in_solid(trim(inputfile),jso)
      call immbody(jso)%alloface()
      write(*,'(2(A,I0))')'    ** number of faces for solid ',jso, &
                                        ' : ',immbody(jso)%num_face
    enddo
    !
    call stla_read(trim(inputfile),immbody)
    !
    ! print*,' face num for solde 1: ',num_face_in_solid(trim(solidfile),1)
    ! print*,' face num for solde 2: ',num_face_in_solid(trim(solidfile),2)
    ! call stla_size(trim(solidfile),nsolid,node_num,face_num,text_num)
    ! call stla_size_print(trim(solidfile),nsolid,node_num,face_num,text_num)
    ! print*,'      file: ',trim(solidfile)
    ! print*,' solid num: ',solid_num
    ! print*,'  node num: ',node_num
    ! print*,'  face num: ',face_num
    ! print*,'  text num: ',text_num
    !
    return
    !
  end subroutine readsolid
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readinput.                              |
  !+-------------------------------------------------------------------+
  !!
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This subroutine is used to read a initial flow filed.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine readflowini3d
    !
    use commvar,   only : im,jm,km,num_species,time,roinf,tinf,pinf
    use commarray, only : rho,vel,prs,tmp,spc
    use hdf5io
    use output_input_resources, only: initial_source_path
    use fludyna,   only : thermal
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    ! local data
    !
    integer :: i,j,k,jsp
    character(len=3) :: spname
    ! real(8) :: time_initial
    !can be used to start premixed case, but not ready yet
    !
    call h5io_init(filename=trim(initial_source_path(3)),mode='read')
    ! 
    ! call h5read(varname='time',var=time_initial)
    call h5read(varname='ro',var=rho(0:im,0:jm,0:km)   ,mode='h')
    call h5read(varname='u1', var=vel(0:im,0:jm,0:km,1),mode='h')
    call h5read(varname='u2', var=vel(0:im,0:jm,0:km,2),mode='h')
    call h5read(varname='u3', var=vel(0:im,0:jm,0:km,3),mode='h')
    !call h5read(varname='p', var=prs(0:im,0:jm,0:km)   ,mode='h')
    call h5read(varname='t', var=tmp(0:im,0:jm,0:km)   ,mode='h')
    !
    ! rho=1.d0
    ! ! vel(:,:,:,1)=1.d0
    ! vel(:,:,:,2)=0.d0
    ! vel(:,:,:,3)=0.d0
    ! ! prs=pinf
    ! ! tmp=tinf
    ! do jsp=1,num_species
    !   write(spname,'(i3.3)')jsp
    !   call h5read(varname='sp'//spname,var=spc(0:im,0:jm,0:km,jsp),mode='h')
    ! enddo
    !
    call h5io_end
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      prs(i,j,k) =thermal(density=rho(i,j,k),temperature=tmp(i,j,k), &
                          species=spc(i,j,k,:)) 

    enddo
    enddo
    enddo
    !
    ! initialize species
! #ifdef COMB
    ! phi = 0.4 
    ! spc(0:im,0:jm,0:km,:)=0.d0
    ! spc(0:im,0:jm,0:km,spcindex('O2'))=0.2302d0
    ! spc(0:im,0:jm,0:km,spcindex('H2'))=0.0116d0
    ! spc(0:im,0:jm,0:km,spcindex('N2'))=0.7582d0
! #endif
    !
  end subroutine readflowini3d
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! End of subroutine readflowini3d.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! This subroutine is used to read a initial flow filed.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine readflowini2d
    !
    use commvar,   only : im,jm,km,num_species,nondimen,spcinf,ref_den, &
                          ref_vel,ref_tem
    use commarray, only : rho,vel,prs,tmp,spc
    use fludyna,   only : thermal
    use hdf5io
    use output_input_resources, only: initial_source_path
    use parallel,  only : ia,ja,ig0,jg0,bcast
    use mpiio
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    ! local data
    !
    integer :: jsp,i,j,k
    real(real_kind) :: time_ini,nstep_ini
    real(real_kind),allocatable :: temp(:,:)
    character(len=3) :: spname
    
    allocate(temp(0:ia,0:ja))
    if(mpirank==0) then
      call h5sread(temp,'ro',ia,ja,trim(initial_source_path(2)))
    endif
    call bcast(temp)
    rho(0:im,0:jm,0)=temp(ig0:ig0+im,jg0:jg0+jm)
    if(mpirank==0) then
      call h5sread(temp,'u1',ia,ja,trim(initial_source_path(2)))
    endif
    call bcast(temp)
    vel(0:im,0:jm,0,1)=temp(ig0:ig0+im,jg0:jg0+jm)
    if(mpirank==0) then
      call h5sread(temp,'u2',ia,ja,trim(initial_source_path(2)))
    endif
    call bcast(temp)
    vel(0:im,0:jm,0,2)=temp(ig0:ig0+im,jg0:jg0+jm)
    if(mpirank==0) then
      call h5sread(temp,'t',ia,ja,trim(initial_source_path(2)))
    endif
    call bcast(temp)
    tmp(0:im,0:jm,0)=temp(ig0:ig0+im,jg0:jg0+jm)

    deallocate(temp)
    
    ! call h5io_init(filename='datin/flowini2d.h5',mode='read')
    ! !
    ! call h5read(varname='ro', var=rho(0:im,0:jm,0),  dir='k')
    ! call h5read(varname='u1', var=vel(0:im,0:jm,0,1),dir='k')
    ! call h5read(varname='u2', var=vel(0:im,0:jm,0,2),dir='k')
    ! call h5read(varname='t',  var=tmp(0:im,0:jm,0),  dir='k')
    ! !
    ! call h5io_end
    
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      rho(i,j,k)  =rho(i,j,0)
      vel(i,j,k,1)=vel(i,j,0,1)
      vel(i,j,k,2)=vel(i,j,0,2)
      vel(i,j,k,3)=0.e0_real_kind
      tmp(i,j,k)  =tmp(i,j,0)
      !
      if(nondimen) then
        prs(i,j,k)  =thermal(temperature=tmp(i,j,k),density=rho(i,j,k)) 
        !
        do jsp=1,num_species
          spc(i,j,k,jsp)=0.e0_real_kind !spc(i,j,0,jsp)
        enddo
        !
      else
#ifdef COMB
        spc(i,j,k,:)=spcinf

        ! phi = 0.4 
        ! spc(i,j,k,:)=0.d0
        ! spc(i,j,k,spcindex('O2'))=0.2302d0
        ! spc(i,j,k,spcindex('H2'))=0.0116d0
        ! spc(i,j,k,spcindex('N2'))=1.d0-sum(spc(i,j,k,:))
#endif
        ! non-reacting
        ! spc(i,j,k,:)=spc(i,j,0,:)
        ! spc(i,j,k,:)=spcinf
        prs(i,j,k) =thermal(density=rho(i,j,k),temperature=tmp(i,j,k), &
                            species=spc(i,j,k,:)) 
      endif
    enddo
    enddo
    enddo
    !
  end subroutine readflowini2d
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! End of subroutine readflowini2d.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine reads a 1-D profile to initialize flow filed.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 9-Aug-2023  | Created by J. Fang @ Daresbury                      |
  !+-------------------------------------------------------------------+
  subroutine readflowini1d
    !
    use commvar,   only : im,jm,km,num_species,nondimen,spcinf
    use commarray, only : rho,vel,prs,tmp,spc
    use fludyna,   only : thermal
    use hdf5io
    use output_input_resources, only: initial_source_path
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    ! local data
    !
    integer :: jsp,i,j,k
    real(real_kind) :: time_ini,nstep_ini
    character(len=3) :: spname
    !
    call h5io_init(filename=trim(initial_source_path(1)),mode='read')
    !
    call h5read(varname='ro', var=rho(0:im,0,0),  dir='i')
    call h5read(varname='u1', var=vel(0:im,0,0,1),dir='i')
    ! call h5read(varname='u2', var=vel(0:im,0,0,2),dir='i')
    call h5read(varname='t',  var=tmp(0:im,0,0),  dir='i')
    !
    do jsp=1,num_species
      write(spname,'(i3.3)')jsp
      call h5read(varname='sp'//spname,var=spc(0:im,0,0,jsp),dir='i')
    enddo
    !
    call h5io_end
    !
    do k=0,km
    do j=0,jm
    do i=0,im
      !
      rho(i,j,k)  =rho(i,0,0)
      vel(i,j,k,1)=vel(i,0,0,1)
      vel(i,j,k,2)=0.e0_real_kind
      vel(i,j,k,3)=0.e0_real_kind
      tmp(i,j,k)  =tmp(i,0,0)
      !
      do jsp=1,num_species
        spc(i,j,k,jsp)=spc(i,0,0,jsp)
      enddo
      !
      prs(i,j,k) =thermal(density=rho(i,j,k),temperature=tmp(i,j,k), &
                          species=spc(i,j,k,:)) 

    enddo
    enddo
    enddo
    !
  end subroutine readflowini1d
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! End of subroutine readflowini1d.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read a checkpoint file for restarting. |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 24-06-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readcheckpoint(folder,mode)
    !
    use commvar, only: nstep,filenumb,fnumslic,time,flowtype,           &
                       num_species,im,jm,km,force,numq,turbmode,lwsequ, &
                       nondimen,lcomb,use_gpu
    use commarray, only : rho,vel,prs,tmp,spc,q,tke,omg,miut,tve
    use statistic, only : massflux,massflux_target,nsamples
    use hdf5io
    use bc,        only : ninflowslice
#ifdef COMB
    use thermchem, only: spcindex
#endif
    !
    ! arguments
    character(len=*),intent(in) :: folder
    character(len=1),intent(in),optional :: mode
    !
    ! local data
    integer(int64) :: nstep_h5,nstep_aux
    integer :: jsp
    character(len=1) :: modeio
    character(len=2) :: qname
    character(len=3) :: spname
    character(len=128) :: infilename
    character(len=4) :: stepname
    logical :: lexist

    NAMELIST /restart/ nstep, filenumb,fnumslic,ninflowslice,nsamples, &
      exact_gpu_restart_version,exact_gpu_restart_generation

    if(present(mode)) then
      modeio=mode
    else
      modeio=iomode
    endif
    !
    ! call h5io_init(filename=folder//'/auxiliary.h5',mode='read')
    ! call h5read(varname='nstep',var=nstep)
    ! call h5read(varname='filenumb',var=filenumb)
    ! call h5read(varname='fnumslic',var=fnumslic)
    ! call h5read(varname='ninflowslice',var=ninflowslice)
    ! if(flowtype=='channel') then
    !   call h5read(varname='massflux',var=massflux)
    !   call h5read(varname='massflux_target',var=massflux_target)
    !   call h5read(varname='force',var=force,dim=3)
    ! endif
    ! call h5read(varname='nsamples',var=nsamples)
    ! call h5io_end

    exact_gpu_restart_version=0
    exact_gpu_restart_generation=0_int64
    open(16, file=folder//'/auxiliary.txt')
    read(16, nml=restart)
    close(16)
    if(exact_gpu_restart_version/=0 .and. .not.use_gpu) &
      error stop 'Exact GPU checkpoint requires GPU restart with the original topology'
    nstep_aux=nstep
    if(lio) print*, ' >> '//folder//'/auxiliary.txt'

    write(stepname,'(i4.4)')filenumb
    infilename=trim(folder)//'/flowfield'//stepname//'.'//modeio//'5'
    !
    ! if the file is not found, just go to the default flow field file
    inquire(file=infilename, exist=lexist)
    if(.not. lexist) then
      infilename=folder//'/flowfield.'//modeio//'5'
    endif
    !
    call h5io_init(filename=trim(infilename),mode='read')
    call h5read(varname='nstep',var=nstep_h5)
    if(nstep_h5==nstep_aux) then
      nstep=nstep_h5
      call h5read(varname='time',var=time)
      !
      call h5read(varname='ro',  var=rho(0:im,0:jm,0:km)  ,mode=modeio)
      call h5read(varname='u1',  var=vel(0:im,0:jm,0:km,1),mode=modeio)
      call h5read(varname='u2',  var=vel(0:im,0:jm,0:km,2),mode=modeio)
      call h5read(varname='u3',  var=vel(0:im,0:jm,0:km,3),mode=modeio)
      call h5read(varname='p',   var=prs(0:im,0:jm,0:km)  ,mode=modeio)
      call h5read(varname='t',   var=tmp(0:im,0:jm,0:km)  ,mode=modeio)
      if(lcomb) then
        if(.not.allocated(tve)) error stop 'fixed air5 restart requires Tv storage'
        call h5read(varname='tv',var=tve(0:im,0:jm,0:km),mode=modeio)
      endif
      do jsp=1,num_species
         write(spname,'(i3.3)')jsp
        call h5read(varname='sp'//spname,var=spc(0:im,0:jm,0:km,jsp),mode=modeio)
      enddo
      !
      if(trim(turbmode)=='k-omega') then
        call h5read(varname='k',     var=tke(0:im,0:jm,0:km),mode=modeio)
        call h5read(varname='omega', var=omg(0:im,0:jm,0:km),mode=modeio)
        call h5read(varname='miut',  var=miut(0:im,0:jm,0:km),mode=modeio)
      elseif(trim(turbmode)=='udf1') then
        call h5read(varname='miut',  var=miut(0:im,0:jm,0:km),mode=modeio)
      endif
      !
      ! call h5io_init('checkpoint/qdata.'//modeio//'5',mode='read')
      ! do jsp=1,numq
      !   write(qname,'(i2.2)')jsp
      !   call h5read(varname='q'//qname,var=q(0:im,0:jm,0:km,jsp))
      ! enddo
      !
      call h5io_end
      !
    else
      call h5io_end
      if(lio) print*,' nstep =',nstep_aux,' in auxiliary.txt'
      if(lio) print*,' nstep =',nstep_h5,' in flowfield.'//modeio//'5'
      error stop 'Checkpoint step mismatch between auxiliary and flowfield'
    endif
    !
    ! infilename='checkpoint/flowfield'//mpirankname
    ! open(16,file=trim(infilename),form='unformatted')
    ! read(16)nstep,time
    ! read(16)rho,vel,prs,tmp
    ! read(16)spc
    ! close(16)
    ! if(lio) print*,' >> ',trim(infilename)
    ! !
    ! infilename='checkpoint/qdata'//mpirankname
    ! open(16,file=trim(infilename),form='unformatted')
    ! read(16)nstep
    ! read(16)q
    ! close(16)
    ! if(lio) print*,' >> ',trim(infilename)
    ! !
    ! infilename='checkpoint/auxiliary'//mpirankname
    ! open(16,file=trim(infilename),form='unformatted')
    ! read(16)nstep,filenumb
    ! read(16)massflux,massflux_target
    ! read(16)force
    ! close(16)
    ! if(lio) print*,' >> ',trim(infilename)
    !
    ! use for the initialization for the reacting supersonic backstep case
!     if(.not.nondimen) then
#ifdef COMB
!     ! phi = 0.4 
!     spc(0:im,0:jm,0:km,:)=0.d0
!     spc(0:im,0:jm,0:km,spcindex('O2'))=0.2302d0
!     spc(0:im,0:jm,0:km,spcindex('H2'))=0.0116d0
!     spc(0:im,0:jm,0:km,spcindex('N2'))=0.7582d0
!     print*,' ** phi=0.4 '
      ! phi=0.2
      ! spc(0:im,0:jm,0:km,:)=0.d0
      ! spc(0:im,0:jm,0:km,spcindex('O2'))=0.23154d0
      ! spc(0:im,0:jm,0:km,spcindex('H2'))=0.00583d0
      ! spc(0:im,0:jm,0:km,spcindex('N2'))=0.76263d0
      ! if(lio) print*,' ** phi=0.2 '
      ! phi=0.3
      ! spc(0:im,0:jm,0:km,:)=0.d0
      ! spc(0:im,0:jm,0:km,spcindex('O2'))=0.23087d0
      ! spc(0:im,0:jm,0:km,spcindex('H2'))=0.00873d0
      ! spc(0:im,0:jm,0:km,spcindex('N2'))=0.76040d0
      ! if(lio) print*,' ** phi=0.3 '
#endif
!     endif
    !
    if(lio)  print*,' ** checkpoint file read. '
    !
  end subroutine readcheckpoint
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readcheckpoint.                         |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to read mean flow statistics.             |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 30-06-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine readmeanflow(mode)
    !
    use commvar, only: nstep,im,jm,km
    use statistic,only : nsamples,liosta,nstep_sbeg,time_sbeg,mean_time_weight, &
                         rom,u1m,u2m,u3m,pm,tm,                        &
                         u11,u22,u33,u12,u13,u23,pp,tt,tu1,tu2,tu3,    &
                         u111,u222,u333,u112,u113,                     &
                         u122,u133,u223,u233,u123,                     &
                         u1rem,u2rem,u3rem,pu1,pu2,pu3,                &
                         sgmam11,sgmam22,sgmam33,                      &
                         sgmam12,sgmam13,sgmam23,                      &
                         disspa,predil,visdif1,visdif2,visdif3,        &
                         allomeanflow,lmeanallocated
    use hdf5io
    !
    ! arguments
    character(len=1),intent(in),optional :: mode
    !
    ! local data
    integer(int64) :: nstep_1,nsamples_1
    character(len=1) :: modeio
    !
    if(present(mode)) then
      modeio=mode
    else
      modeio=iomode
    endif
    !
    !
    call allomeanflow
    lmeanallocated=.true.
    !
    call h5io_init('outdat/meanflow.'//modeio//'5',mode='read')
    call h5read(varname='nstep',     var=nstep_1)
    if(nstep_1 .ne. nstep) then
      print*,' !! meanflow.'//modeio//'5 is NOT consistent with flowfield.'//modeio//'5'
      print*,' !! nstep:',nstep,'nstep_1:',nstep_1
      stop 
    endif
    call h5read(varname='nsamples',  var=nsamples_1)
    if(nsamples_1 .ne. nsamples) then
      print*,' !! meanflow.'//modeio//'5 is NOT consistent with auxiliary.'//modeio//'5'
      print*,' !! nsamples:',nsamples,'nsamples_1:',nsamples_1
      stop 
    endif
    call h5read(varname='nstep_sbeg',var=nstep_sbeg)
    call h5read(varname='time_sbeg', var=time_sbeg)
    call h5read(varname='mean_time_weight',var=mean_time_weight)
    call h5read(varname='rom',var=rom(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u1m',var=u1m(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u2m',var=u2m(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u3m',var=u3m(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='pm ',var=pm (0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='tm ',var=tm (0:im,0:jm,0:km),mode=modeio)
    call h5io_end
    !
    call h5io_init('outdat/2ndsta.'//modeio//'5',mode='read')
    call h5read(varname='nstep',var=nstep_1)
    if(nstep_1 .ne. nstep) then
      print*,' !! 2ndsta.'//modeio//'5 is NOT consistent with flowfield.'//modeio//'5'
      stop 
    endif
    call h5read(varname='u11',var=u11(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u22',var=u22(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u33',var=u33(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u12',var=u12(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u13',var=u13(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u23',var=u23(0:im,0:jm,0:km),mode=modeio)
    !
    call h5read(varname='pp', var=pp(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='tt', var=tt(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='tu1',var=tu1(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='tu2',var=tu2(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='tu3',var=tu3(0:im,0:jm,0:km),mode=modeio)
    call h5io_end
    !
    call h5io_init('outdat/3rdsta.'//modeio//'5',mode='read')
    call h5read(varname='nstep',     var=nstep_1)
    if(nstep_1 .ne. nstep) then
      print*,' !! 3rdsta.'//modeio//'5 is NOT consistent with flowfield.'//modeio//'5'
      stop 
    endif
    call h5read(varname='u111',var=u111(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u222',var=u222(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u333',var=u333(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u112',var=u112(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u113',var=u113(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u122',var=u122(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u133',var=u133(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u223',var=u223(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u233',var=u233(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u123',var=u123(0:im,0:jm,0:km),mode=modeio)
    call h5io_end
    !
    call h5io_init('outdat/budget.'//modeio//'5',mode='read')
    call h5read(varname='nstep',   var=nstep_1)
    if(nstep_1 .ne. nstep) then
      print*,' !! budget.'//modeio//'5 is NOT consistent with flowfield.'//modeio//'5'
      stop 
    endif
    call h5read(varname='disspa', var=disspa(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='predil', var=predil(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='pu1',    var=pu1(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='pu2',    var=pu2(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='pu3',    var=pu3(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u1rem',  var=u1rem(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u2rem',  var=u2rem(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='u3rem',  var=u3rem(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='visdif1',var=visdif1(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='visdif2',var=visdif2(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='visdif3',var=visdif3(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam11',var=sgmam11(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam22',var=sgmam22(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam33',var=sgmam33(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam12',var=sgmam12(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam13',var=sgmam13(0:im,0:jm,0:km),mode=modeio)
    call h5read(varname='sgmam23',var=sgmam23(0:im,0:jm,0:km),mode=modeio)
    call h5io_end
    !
  end subroutine readmeanflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readmeanflow.                           |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write a grid file for postprocess.     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 07-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writegrid(gridh5file)
    !
    use commvar,   only : im,jm,km,ia,ja,ka
    use commarray, only : x
    use parallel,  only : ig0,jg0,kg0
    use hdf5io
    !
    character(len=*),intent(in) :: gridh5file
    integer :: ix,jy,kz
    !
    ! Let the next rank write the shared face, but retain the global end plane.
    ix=im-merge(1,0,ig0+im<ia)
    jy=jm-merge(1,0,jg0+jm<ja)
    kz=km-merge(1,0,kg0+km<ka)
    call h5io_init(gridh5file,mode='write')
    call h5write(varname='x',var=x(0:ix,0:jy,0:kz,1),mode='h5')
    call h5write(varname='y',var=x(0:ix,0:jy,0:kz,2),mode='h5')
    call h5write(varname='z',var=x(0:ix,0:jy,0:kz,3),mode='h5')
    call h5io_end
    !
  end subroutine writegrid
  !+-------------------------------------------------------------------+
  !| The end of the subroutine readinput.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to bakup files.                           |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 29-09-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine bakupfile(file)
    !
    ! arguments
    character(len=*),intent(in),optional :: file
    !
    ! local data
    logical :: lexist
    !
    inquire(file=file, exist=lexist)
    !
    if(lexist) call system('mv -v '//file//' bakup/')
    !
  end subroutine bakupfile
  !+-------------------------------------------------------------------+
  !| The end of the subroutine bakupfile.                              |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write sequence of flow field.          |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 28-12-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writeflfed(timerept)
    !
    use commvar, only: time,nstep,filenumb,fnumslic,num_species,im,jm, &
                       km,lwsequ,turbmode,feqwsequ,force,ymin,ymax,flowtype
    use commarray,only : x,rho,vel,prs,tmp,spc,q,ssf,lshock,crinod
    use models,   only : tke,omg,miut
    use statistic,only : nsamples,liosta,massflux,massflux_target
    use bc,       only : ninflowslice
    use hdf5io
#ifdef _CUDA
    use checkpoint_gpu, only: exact_checkpoint_version_gpu,exact_checkpoint_generation_gpu
#endif
#ifdef COMB
    use thermchem,only : heatrate
#endif
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k,jsp
    character(len=4) :: stepname
    character(len=64) :: outfilename,outauxiname
    character(len=64),save :: savfilenmae='first'
    character(len=3) :: spname
    real(real_kind),allocatable :: rshock(:,:,:),rcrinod(:,:,:),hrr(:)
    !
    real(real_kind) :: ypos
    logical :: lwprofile
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    NAMELIST /restart/ nstep, filenumb,fnumslic,ninflowslice,nsamples, &
      exact_gpu_restart_version,exact_gpu_restart_generation
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif
    !
    if(lwsequ) then
      if(lio) print*,' ** filenumb=',filenumb
      if(nstep/=0) filenumb=filenumb+1
      !
      write(stepname,'(i4.4)')filenumb
      
      outfilename='outdat/flowfield'//stepname//'.'//iomode//'5'
      outauxiname='outdat/auxiliary'//stepname//'.txt'
      
    else
      stepname=''
      outfilename='outdat/flowfield.'//iomode//'5'
      outauxiname='outdat/auxiliary.txt'
    endif
    !
    if(lio) then
      call bakupfile(trim(outfilename))
      call bakupfile(trim(outauxiname))
    endif

    if(lio) print*,' ** filenumb=',filenumb,outfilename

    call write_io_tree(trim(outfilename))

    ! outfilename='outdat/flowfield.h5'
    ! call h5io_init(trim(outfilename),mode='write')
    ! !
    ! call h5write(varname='ro',var=rho(0:im,0:jm,0:km),  mode=iomode)
    ! !
    ! call h5write(varname='u1',var=vel(0:im,0:jm,0:km,1),mode=iomode)
    ! call h5write(varname='u2',var=vel(0:im,0:jm,0:km,2),mode=iomode)
    ! call h5write(varname='u3',var=vel(0:im,0:jm,0:km,3),mode=iomode)
    ! call h5write(varname='p', var=prs(0:im,0:jm,0:km),  mode=iomode)
    ! call h5write(varname='t', var=tmp(0:im,0:jm,0:km),  mode=iomode)
    ! if(num_species>0) then
    !   do jsp=1,num_species
    !      write(spname,'(i3.3)')jsp
    !     call h5write(varname='sp'//spname,var=spc(0:im,0:jm,0:km,jsp),mode=iomode)
    !   enddo
    ! endif
    ! !
    ! if(allocated(ssf)) then
    !   call h5write(varname='ssf', var=ssf(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! if(allocated(lshock)) then
    !   allocate(rshock(0:im,0:jm,0:km))
    !   allocate(rcrinod(0:im,0:jm,0:km))
    !   do k=0,km
    !   do j=0,jm
    !   do i=0,im
    !     !
    !     if(lshock(i,j,k)) then
    !       rshock(i,j,k)=1.d0
    !     else
    !       rshock(i,j,k)=0.d0
    !     endif
    !     !
    !     if(crinod(i,j,k)) then
    !       rcrinod(i,j,k)=1.d0
    !     else
    !       rcrinod(i,j,k)=0.d0
    !     endif
    !     !
    !   enddo
    !   enddo
    !   enddo
    !   !
    !   ! call h5write(varname='lshk', var=rshock(0:im,0:jm,0:km),mode=iomode)
    !   ! call h5write(varname='crit', var=rcrinod(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! !
    ! if(trim(turbmode)=='k-omega') then
    !   call h5write(varname='k',     var=tke(0:im,0:jm,0:km),mode=iomode)
    !   call h5write(varname='omega', var=omg(0:im,0:jm,0:km),mode=iomode)
    !   call h5write(varname='miut',  var=miut(0:im,0:jm,0:km),mode=iomode)
    ! elseif(trim(turbmode)=='udf1') then
    !   call h5write(varname='miut',  var=miut(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! !
    ! call h5io_end
    !
    if(lio) then
      call h5srite(varname='nstep',var=nstep,filename=trim(outfilename))
      call h5srite(varname='time',var=time,filename=trim(outfilename))
      
      open(12,file=trim(outauxiname))
      write(12,'(A)')'!========================='
      write(12,'(A)')'&restart'
      write(12,'(A)')'!========================='
      write(12,'(A,I11)')'nstep=        ',nstep
      write(12,'(A,I11)')'filenumb=     ',filenumb
      write(12,'(A,I11)')'fnumslic=     ',fnumslic
      write(12,'(A,I11)')'ninflowslice= ',ninflowslice
      write(12,'(A,I11)')'nsamples=     ',nsamples
      exact_gpu_restart_version=0
#ifdef _CUDA
      exact_gpu_restart_version=exact_checkpoint_version_gpu()
#endif
      if(exact_gpu_restart_version/=0) then
        write(12,'(A,I11)')'exact_gpu_restart_version= ',exact_gpu_restart_version
#ifdef _CUDA
        exact_gpu_restart_generation=exact_checkpoint_generation_gpu()
#endif
        write(12,'(A,I24)')'exact_gpu_restart_generation= ',exact_gpu_restart_generation
      endif
      write(12,'(A)')'/End'
      write(12,'(A,I11)')'!========================='

      if(flowtype=='channel') then
        write(12,'(A)')'&chanell'
        write(12,'(A)')'!========================='
        write(12,'(A,E20.13E2)')'massflux=        ',massflux
        write(12,'(A,E20.13E2)')'massflux_target= ',massflux_target
        write(12,'(A,3(E20.13E2,1X))')'force=           ',force(:)
        write(12,'(A)')'/End'
      endif

      close(12)
      print*,' << ',trim(outauxiname)
      ! call h5srite(varname='nstep',var=nstep,                          &
      !                     filename=trim(outauxiname),newfile=.true.)
      ! call h5srite(varname='filenumb',var=filenumb,                    &
      !                 filename=trim(outauxiname))
      ! call h5srite(varname='fnumslic',var=fnumslic,                    &
      !                                    filename=trim(outauxiname))
      ! call h5srite(varname='ninflowslice',var=ninflowslice,            &
      !                                    filename=trim(outauxiname))
      ! call h5srite(varname='massflux',var=massflux,                    &
      !                                    filename=trim(outauxiname))
      ! call h5srite(varname='massflux_target',var=massflux_target,      &
      !                                    filename=trim(outauxiname))
      ! call h5srite(varname='force',var=force,                          &
      !                                    filename=trim(outauxiname))
      ! call h5srite(varname='nsamples',var=nsamples,                    &
      !                                    filename=trim(outauxiname))
    endif
    !
    ! if(trim(savfilenmae)=='first' .or. savfilenmae==outfilename) then
    !   call xdmfwriter(flowh5file=trim(outfilename),dataname='ro',timesec=time,mode='newvisu')
    ! else
    !   call xdmfwriter(flowh5file=trim(outfilename),dataname='ro',timesec=time,mode='animati')
    ! endif
    ! !
    ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u1',mode='data')
    ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u2',mode='data')
    ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u3',mode='data')
    ! call xdmfwriter(flowh5file=trim(outfilename),dataname='p',mode='data')
    ! call xdmfwriter(flowh5file=trim(outfilename),dataname='t',mode='data')
    !
    if(ndims==1) then
      !
      ! open(18,file='outdat/profile'//trim(stepname)//mpirankname//'.dat')
      ! write(18,"(5(1X,A15))")'x','ro','u','p','t'
      ! write(18,"(5(1X,E15.7E3))")(x(i,0,0,1),rho(i,0,0),vel(i,0,0,1),  &
      !                             prs(i,0,0),tmp(i,0,0),i=0,im)
      ! close(18)
      ! print*,' << outdat/profile',trim(stepname),mpirankname,'.dat'
      !
    elseif(ndims==2) then
      !
      ! call tecbin('testout/tecfield'//mpirankname//'.plt',           &
      !                                   x(0:im,0:jm,0,1),'x',        &
      !                                   x(0:im,0:jm,0,2),'y',        &
      !                                   rho(0:im,0:jm,0),'ro',       &
      !                                 vel(0:im,0:jm,0,1),'u',        &
      !                                 vel(0:im,0:jm,0,2),'v',        &
      !                                   tmp(0:im,0:jm,0),'T',        &
      !                                   prs(0:im,0:jm,0),'p',        &
      !                               rcrinod(0:im,0:jm,0),'c' )
      !
    endif
    !
    !
    savfilenmae=outfilename
    !
    nxtwsequ=nstep+feqwsequ
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=ptime()-time_beg
      !
      if(lio) print*,' ** i/o cost:',subtime
      ! call timereporter(routine='writeflfed', &
      !                                         timecost=subtime, &
      !                                         message='write flow data')
      !
      endif
    endif
    !
  end subroutine writeflfed
  
  subroutine write_io_tree(file2write)
#ifdef ASTR_AIR5_CHEMISTRY
    use chemistry_compensation, only: air5_compensated,air5_carry
    use chemistry_hbl_boundary, only: write_air5_top_checkpoint
#endif

    use commvar,  only : im,jm,km,lwsequ,turbmode,feqwsequ,force,ymin,ymax,ka, &
                         num_species,lcomb
    use commarray,only : rho,vel,prs,tmp,spc,q,ssf,lshock,crinod,tve
    use models,   only : tke,omg,miut
    use hdf5io
    use parallel, only : pgather_across_k,mpi_kgroup,mpi_k0group,krk

    character(len=*),intent(in) :: file2write
    
    ! local data
    type :: dacoll
      real(real_kind),allocatable,dimension(:,:,:) :: data
    end type dacoll

    integer :: numvar,basevar
    character(len=5) :: compensation_name
    
    type(dacoll),allocatable :: data_gather(:)
    real(real_kind),allocatable,dimension(:,:,:) :: data2write
    integer(8) :: offset(3)
    integer :: jsp
    character(len=3) :: spname

    numvar=6+num_species
    if(lcomb) then
      if(.not.allocated(tve)) error stop 'fixed air5 checkpoint requires Tv storage'
      numvar=numvar+1
    endif

    basevar=numvar
#ifdef ASTR_AIR5_CHEMISTRY
    if(air5_compensated) numvar=numvar+22
#endif
    allocate(data_gather(numvar))

    call pgather_across_k(array=rho(0:im,0:jm,1:km),  data=data_gather(1)%data,communicator=mpi_kgroup)
    call pgather_across_k(array=vel(0:im,0:jm,1:km,1),data=data_gather(2)%data,communicator=mpi_kgroup)
    call pgather_across_k(array=vel(0:im,0:jm,1:km,2),data=data_gather(3)%data,communicator=mpi_kgroup)
    call pgather_across_k(array=vel(0:im,0:jm,1:km,3),data=data_gather(4)%data,communicator=mpi_kgroup)
    call pgather_across_k(array=prs(0:im,0:jm,1:km),  data=data_gather(5)%data,communicator=mpi_kgroup)
    call pgather_across_k(array=tmp(0:im,0:jm,1:km),  data=data_gather(6)%data,communicator=mpi_kgroup)
    do jsp=1,num_species
      call pgather_across_k(array=spc(0:im,0:jm,1:km,jsp),  data=data_gather(6+jsp)%data,communicator=mpi_kgroup)
    enddo
    if(lcomb) call pgather_across_k(array=tve(0:im,0:jm,1:km), &
      data=data_gather(7+num_species)%data,communicator=mpi_kgroup)
#ifdef ASTR_AIR5_CHEMISTRY
    if(air5_compensated) then
      do jsp=1,11
        call pgather_across_k(array=q(0:im,0:jm,1:km,jsp), &
          data=data_gather(basevar+jsp)%data,communicator=mpi_kgroup)
        call pgather_across_k(array=air5_carry(0:im,0:jm,1:km,jsp), &
          data=data_gather(basevar+11+jsp)%data,communicator=mpi_kgroup)
      enddo
    endif
#endif

    if(krk==0) then
      offset=(/ig0,jg0,0/)

      allocate(data2write(0:im,0:jm,0:ka))

      call h5io_init(file2write,mode='write',comm=mpi_k0group)

      data2write=add_kface(rho(0:im,0:jm,0),  data_gather(1)%data)
      call h5wa3d_r8_struct(varname='ro',var=data2write,offset=offset)
      data2write=add_kface(vel(0:im,0:jm,0,1),data_gather(2)%data)
      call h5wa3d_r8_struct(varname='u1',var=data2write,offset=offset)
      data2write=add_kface(vel(0:im,0:jm,0,2),data_gather(3)%data)
      call h5wa3d_r8_struct(varname='u2',var=data2write,offset=offset)
      data2write=add_kface(vel(0:im,0:jm,0,3),data_gather(4)%data)
      call h5wa3d_r8_struct(varname='u3',var=data2write,offset=offset)
      data2write=add_kface(prs(0:im,0:jm,0),  data_gather(5)%data)
      call h5wa3d_r8_struct(varname='p', var=data2write,offset=offset)
      data2write=add_kface(tmp(0:im,0:jm,0),  data_gather(6)%data)
      call h5wa3d_r8_struct(varname='t', var=data2write,offset=offset)
      if(lcomb) then
        data2write=add_kface(tve(0:im,0:jm,0),data_gather(7+num_species)%data)
        call h5wa3d_r8_struct(varname='tv',var=data2write,offset=offset)
      endif
      do jsp=1,num_species
        write(spname,'(i3.3)')jsp
        data2write=add_kface(spc(0:im,0:jm,0,jsp),  data_gather(6+jsp)%data)
        call h5wa3d_r8_struct(varname='sp'//spname, var=data2write,offset=offset)
      enddo

#ifdef ASTR_AIR5_CHEMISTRY
      if(air5_compensated) then
        do jsp=1,11
          write(compensation_name,'(A,I2.2)') 'acq',jsp
          data2write=add_kface(q(0:im,0:jm,0,jsp),data_gather(basevar+jsp)%data)
          call h5wa3d_r8_struct(varname=compensation_name,var=data2write,offset=offset)
          write(compensation_name,'(A,I2.2)') 'acc',jsp
          data2write=add_kface(air5_carry(0:im,0:jm,0,jsp),data_gather(basevar+11+jsp)%data)
          call h5wa3d_r8_struct(varname=compensation_name,var=data2write,offset=offset)
        enddo
        call h5write(varname='air5_compensation_version',var=1)
      endif
      if(lcomb) call write_air5_top_checkpoint()
#endif
      call h5io_end

      deallocate(data2write)

      ! call writetecbin3d1var(filename='tectest'//mpirankname//'.plt',var1=data_gather_k,var1name='data')
    endif

  end subroutine write_io_tree

#ifdef ASTR_AIR5_CHEMISTRY
  subroutine initialize_air5_compensated_flow()
    use mpi
    use ieee_arithmetic, only: ieee_is_finite
    use commvar, only: lcomb,flowtype,lfilter,limmbou,rkscheme,lrestart,numq,ndims,conschm,difschm
    use commarray, only: q
    use sponge_layer, only: lsponge
#ifdef ASTR_GPU_CPP
    use commvar, only: use_gpu,spg_def
    use bc, only: bctype
#endif
    use fludyna, only: updatefvar
    use chemistry_compensation, only: configure_air5_compensation,air5_carry
    use chemistry_flow_runtime, only: configure_air5_integration_control
    use hdf5io
    character(len=32) :: value,restart_mode
    character(len=5) :: name
    integer :: choice,low,high,status,length,ierr,m,version
    logical :: present_version,present_high,present_carry,unsupported_sponge
    if(lcomb) call configure_air5_integration_control(im,jm,km)
    value='off'
    call get_case_option('compensation',value,length,status)
    if(status==1) value='off'
    choice=-1
    if(status==0 .or. status==1) then
      if(trim(value)=='off') choice=0
      if(trim(value)=='on') choice=1
    endif
    call MPI_Allreduce(choice,low,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    call MPI_Allreduce(choice,high,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(low<0 .or. low/=high) error stop 'invalid or inconsistent ASTR_AIR5_COMPENSATION'
    if(choice==1) then
#ifdef ASTR_GPU_CPP
      if(use_gpu.and.flowtype=='air5hbl'.and.spg_def=='layer'.and.all(bctype==[11,21,41,50,1,1]))then
        unsupported_sponge=.false.
      else
        unsupported_sponge=lsponge
      endif
#else
      unsupported_sponge=lsponge
#endif
      if(.not.lcomb .or. numq/=11 .or. ndims/=3 .or. limmbou .or. unsupported_sponge .or. &
         rkscheme/='rk3' .or. (trim(flowtype)/='air5hbl' .and. trim(flowtype)/='air5sbli')) &
        error stop 'AIR5 compensation requires HBL/SBLI RK3, no immersed body, and a supported sponge configuration'
      if(lfilter.and.(conschm(4:4)/='e'.or.difschm(4:4)/='e')) &
        error stop 'compensated AIR5 filtering requires explicit schemes'
      if(lfilter) then
        value=''
        call get_environment_variable('ASTR_AIR5_FILTER_VALIDATION',value,status=status)
        low=0
        if(status==0.and.trim(value)=='on') low=1
        call MPI_Allreduce(low,high,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
        if(high/=1) error stop 'compensated AIR5 filter requires explicit validation opt-in'
      endif
    endif
    call configure_air5_compensation(choice==1,im,jm,km)
    if(lio .and. choice==1) print *, 'ASTR_AIR5_COMPENSATION=on (q minus carry)'
    if(.not.lrestart .or. .not.lcomb) return
#ifdef HDF5
    call h5io_init('outdat/flowfield.h5','read')
    call h5lexists_f(h5file_id,'air5_compensation_version',present_version,ierr)
    if(ierr/=0) error stop 'cannot inspect compensation checkpoint version'
    if(choice==0) then
      if(present_version) error stop 'compensated checkpoint requires ASTR_AIR5_COMPENSATION=on'
      call h5io_end
      return
    endif
    if(.not.present_version) then
      do m=1,11
        write(name,'(A,I2.2)') 'acq',m
        call h5lexists_f(h5file_id,name,present_high,ierr)
        if(ierr/=0) error stop 'cannot inspect checkpoint conservative state'
        write(name,'(A,I2.2)') 'acc',m
        call h5lexists_f(h5file_id,name,present_carry,ierr)
        if(ierr/=0) error stop 'cannot inspect checkpoint carry'
        if(present_high .or. present_carry) error stop 'incomplete compensation checkpoint schema'
      enddo
      restart_mode=''
      call get_case_option('compensation_restart',restart_mode,status=status)
      choice=0
      if(status==0 .and. trim(restart_mode)=='initialize') choice=1
      call MPI_Allreduce(choice,low,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
      if(low/=1) error stop 'legacy checkpoint requires explicit compensation restart=initialize'
      call h5io_end
      if(lio) print *, 'AIR5 compensation: legacy checkpoint, zero initial carry'
      return
    endif
    call h5read('air5_compensation_version',version)
    if(version/=1) error stop 'unsupported compensation checkpoint version'
    do m=1,11
      write(name,'(A,I2.2)') 'acq',m
      call h5read(name,q(0:im,0:jm,0:km,m),mode='h')
      write(name,'(A,I2.2)') 'acc',m
      call h5read(name,air5_carry(:,:,:,m),mode='h')
    enddo
    call h5io_end
    choice=0
    if(any(.not.ieee_is_finite(q(0:im,0:jm,0:km,:))) .or. &
       any(.not.ieee_is_finite(air5_carry))) choice=1
    if(any(abs(air5_carry)>4.0e0_real_kind*spacing(q(0:im,0:jm,0:km,:)))) choice=1
    call MPI_Allreduce(choice,high,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(high/=0) error stop 'nonfinite or invalid low-part compensated checkpoint'
    call updatefvar
    if(lio) print *, 'AIR5 compensation: restored conservative state and carry'
#else
    error stop 'compensated restart requires HDF5'
#endif
  end subroutine initialize_air5_compensated_flow
#endif

  subroutine write_validation_rk_snapshot
    use commvar, only: hm,im,jm,km,numq,num_species
    use commarray, only: q,rho,vel,prs,tmp
    use bc, only: boucon,bctype,turbinf
    use parallel, only: qswap
    use conservative_boundary_runtime, only: conservative_boundary
    implicit none

    character(len=1024) :: snapshot_path
    integer :: env_status,path_length
    logical :: dynamic_inflow_snapshot
    real(real_kind),allocatable :: q_save(:,:,:,:),rho_save(:,:,:),prs_save(:,:,:),tmp_save(:,:,:)
    real(real_kind),allocatable :: vel_save(:,:,:,:)

    snapshot_path=''
    call get_environment_variable('ASTR_VALIDATION_RK_SNAPSHOT',snapshot_path, &
                                  length=path_length,status=env_status)
    if(env_status/=0 .or. path_length<=0) return
    if(numq/=5 .or. num_species/=0) then
      stop 'ASTR_VALIDATION_RK_SNAPSHOT supports non-reacting q(1:5) only'
    endif

    allocate(q_save(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:numq))
    allocate(rho_save(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
    allocate(vel_save(-hm:im+hm,-hm:jm+hm,-hm:km+hm,1:3))
    allocate(prs_save(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
    allocate(tmp_save(-hm:im+hm,-hm:jm+hm,-hm:km+hm))
    q_save=q
    rho_save=rho
    vel_save=vel
    prs_save=prs
    tmp_save=tmp

    dynamic_inflow_snapshot=bctype(1)==11 .and. trim(turbinf)=='intp'
    if(.not.conservative_boundary%enabled .and. .not.dynamic_inflow_snapshot) then
      if(any(bctype==22) .or. any(bctype==52)) call qswap()
      call boucon()
      call qswap()
    endif
    call write_io_tree(trim(snapshot_path(1:path_length)))

    q=q_save
    rho=rho_save
    vel=vel_save
    prs=prs_save
    tmp=tmp_save
    deallocate(q_save,rho_save,vel_save,prs_save,tmp_save)
  end subroutine write_validation_rk_snapshot

  function add_kface(data_face,data_vol) result(data)

    use commvar, only: ka
    
    real(real_kind),intent(in) :: data_face(0:im,0:jm),data_vol(0:im,0:jm,1:ka)
    real(real_kind) :: data(0:im,0:jm,0:ka)
    
    data(0:im,0:jm,0)=data_face(0:im,0:jm)
    data(0:im,0:jm,1:ka)=data_vol(0:im,0:jm,1:ka)

  end function add_kface

  subroutine writeflfed_2d(timerept)
    !
    use commvar, only: time,nstep,filenumb,fnumslic,num_species,im,jm, &
                       km,lwsequ,turbmode,feqwsequ,force
    use commarray,only : x,rho,vel,prs,tmp,spc,q,ssf,lshock,crinod
    use models,   only : tke,omg,miut
    use statistic,only : nsamples,liosta,massflux,massflux_target
    use bc,       only : ninflowslice
    use hdf5io
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    integer :: i,j,k,jsp
    character(len=4) :: stepname
    character(len=64) :: outfilename,outauxiname
    character(len=64),save :: savfilenmae='first'
    character(len=3) :: spname
    real(real_kind),allocatable :: rshock(:,:,:),rcrinod(:,:,:)
    !
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    !
    if(present(timerept)) then

      if(timerept) time_beg=ptime()

    endif
    !
    if(lwsequ .and. nstep==nxtwsequ) then
      !
      if(nstep/=0) filenumb=filenumb+1
      !
      write(stepname,'(i4.4)')filenumb
      !
      outfilename='outdat/flowfield2d'//stepname//'.'//iomode//'5'
      outauxiname='outdat/auxiliary2d'//stepname//'.'//iomode//'5'
      !
    else
      stepname=''
      outfilename='outdat/flowfield2d.'//iomode//'5'
      outauxiname='outdat/auxiliary2d.'//iomode//'5'
    endif
    !
    ! outfilename='outdat/flowfield.h5'
    call h5io_init(trim(outfilename),mode='write')
    !
    call h5write(varname='ro',var=rho(0:im,0:jm,0),  dir='k')
    !
    call h5write(varname='u1',var=vel(0:im,0:jm,0,1),dir='k')
    call h5write(varname='u2',var=vel(0:im,0:jm,0,2),dir='k')
    call h5write(varname='t', var=tmp(0:im,0:jm,0),  dir='k')
    if(num_species>0) then
      do jsp=1,num_species
         write(spname,'(i3.3)')jsp
        call h5write(varname='sp'//spname,var=spc(0:im,0:jm,0,jsp),dir='k')
      enddo
    endif
    !
    call h5io_end
    !
    ! if(allocated(ssf)) then
    !   call h5write(varname='ssf', var=ssf(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! if(allocated(lshock)) then
    !   allocate(rshock(0:im,0:jm,0:km))
    !   allocate(rcrinod(0:im,0:jm,0:km))
    !   do k=0,km
    !   do j=0,jm
    !   do i=0,im
    !     !
    !     if(lshock(i,j,k)) then
    !       rshock(i,j,k)=1.d0
    !     else
    !       rshock(i,j,k)=0.d0
    !     endif
    !     !
    !     if(crinod(i,j,k)) then
    !       rcrinod(i,j,k)=1.d0
    !     else
    !       rcrinod(i,j,k)=0.d0
    !     endif
    !     !
    !   enddo
    !   enddo
    !   enddo
    !   !
    !   ! call h5write(varname='lshk', var=rshock(0:im,0:jm,0:km),mode=iomode)
    !   ! call h5write(varname='crit', var=rcrinod(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! !
    ! if(trim(turbmode)=='k-omega') then
    !   call h5write(varname='k',     var=tke(0:im,0:jm,0:km),mode=iomode)
    !   call h5write(varname='omega', var=omg(0:im,0:jm,0:km),mode=iomode)
    !   call h5write(varname='miut',  var=miut(0:im,0:jm,0:km),mode=iomode)
    ! elseif(trim(turbmode)=='udf1') then
    !   call h5write(varname='miut',  var=miut(0:im,0:jm,0:km),mode=iomode)
    ! endif
    ! !
    ! call h5io_end
    ! !
    if(lio) then
      !
      ! call h5srite(varname='nstep',var=nstep,filename=trim(outfilename))
      ! call h5srite(varname='time',var=time,filename=trim(outfilename))
      !
      call h5srite(varname='nstep',var=nstep,                          &
                          filename=trim(outauxiname),newfile=.true.)
      call h5srite(varname='filenumb',var=filenumb,                    &
                      filename=trim(outauxiname))
      call h5srite(varname='fnumslic',var=fnumslic,                    &
                                         filename=trim(outauxiname))
      call h5srite(varname='ninflowslice',var=ninflowslice,            &
                                         filename=trim(outauxiname))
      call h5srite(varname='massflux',var=massflux,                    &
                                         filename=trim(outauxiname))
      call h5srite(varname='massflux_target',var=massflux_target,      &
                                         filename=trim(outauxiname))
      call h5srite(varname='force',var=force,                          &
                                         filename=trim(outauxiname))
      call h5srite(varname='nsamples',var=nsamples,                    &
                                         filename=trim(outauxiname))
    endif
    ! !
    ! ! if(trim(savfilenmae)=='first' .or. savfilenmae==outfilename) then
    ! !   call xdmfwriter(flowh5file=trim(outfilename),dataname='ro',timesec=time,mode='newvisu')
    ! ! else
    ! !   call xdmfwriter(flowh5file=trim(outfilename),dataname='ro',timesec=time,mode='animati')
    ! ! endif
    ! ! !
    ! ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u1',mode='data')
    ! ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u2',mode='data')
    ! ! call xdmfwriter(flowh5file=trim(outfilename),dataname='u3',mode='data')
    ! ! call xdmfwriter(flowh5file=trim(outfilename),dataname='p',mode='data')
    ! ! call xdmfwriter(flowh5file=trim(outfilename),dataname='t',mode='data')
    ! !
    ! if(ndims==1) then
    !   !
    !   open(18,file='outdat/profile'//trim(stepname)//mpirankname//'.dat')
    !   write(18,"(5(1X,A15))")'x','ro','u','p','t'
    !   write(18,"(5(1X,E15.7E3))")(x(i,0,0,1),rho(i,0,0),vel(i,0,0,1),  &
    !                               prs(i,0,0),tmp(i,0,0),i=0,im)
    !   close(18)
    !   print*,' << outdat/profile',trim(stepname),mpirankname,'.dat'
    !   !
    ! elseif(ndims==2) then
    !   !
    !   ! call tecbin('testout/tecfield'//mpirankname//'.plt',           &
    !   !                                   x(0:im,0:jm,0,1),'x',        &
    !   !                                   x(0:im,0:jm,0,2),'y',        &
    !   !                                   rho(0:im,0:jm,0),'ro',       &
    !   !                                 vel(0:im,0:jm,0,1),'u',        &
    !   !                                 vel(0:im,0:jm,0,2),'v',        &
    !   !                                   tmp(0:im,0:jm,0),'T',        &
    !   !                                   prs(0:im,0:jm,0),'p',        &
    !   !                               rcrinod(0:im,0:jm,0),'c' )
    !   !
    ! endif
    !
    savfilenmae=outfilename
    nxtwsequ=nstep+feqwsequ
    !
    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='writeflfed2d', &
                                              timecost=subtime, &
                                              message='write flow data')
      !
      endif
    endif
    !
  end subroutine writeflfed_2d
  !+-------------------------------------------------------------------+
  !| The end of the subroutine writeflfed.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write a xdmf head file for             |
  !| visulisation of flow field.                                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 01-07-2022  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine xdmfwriter(gridh5file,flowh5file,dataname,timesec,mode)
    !
    use parallel,only : ia,ja,ka
    !
    ! arguments
    character(len=*),intent(in),optional :: gridh5file,flowh5file,dataname
    real(real_kind),intent(in),optional :: timesec
    character(*),intent(in) :: mode
    !
    ! local data
    integer :: fh,i
    !
    if(lio) then
      !
      fh=get_unit()
      !
      if(mode=='grid') then
        ! write the head of xdmf and grid
        open(fh,file='visu.xdmf',form='formatted')
        write(fh,'(A)')'<?xml version="1.0" ?>'
        write(fh,'(A)')'<!DOCTYPE Xdmf SYSTEM "Xdmf.dtd" []>'
        write(fh,'(A)')'<Xdmf xmlns:xi="http://www.w3.org/2001/XInclude" Version="2.0">'
        write(fh,'(A)')'  <Domain>'
        !
        write(fh,'(A,3(1X,I0),A)')'    <Topology name="topo" TopologyType="3DSMESH" Dimensions="',  &
                                  ka+1,ja+1,ia+1,'"> </Topology>'
        write(fh,'(A)')'    <Geometry name="geo" Type="X_Y_Z">'
        write(fh,'(A)')'      <DataItem Format="HDF" DataType="Float" Precision="8" Endian="little" Seek="0"'
        write(fh,'(A,3(1X,I0),3(A))')'                Dimensions="',ka+1,ja+1,ia+1,'"> ',gridh5file,':x </DataItem>'
        write(fh,'(A)')'      <DataItem Format="HDF" DataType="Float" Precision="8" Endian="little" Seek="0"'
        write(fh,'(A,3(1X,I0),3(A))')'                Dimensions="',ka+1,ja+1,ia+1,'"> ',gridh5file,':y </DataItem>'
        write(fh,'(A)')'      <DataItem Format="HDF" DataType="Float" Precision="8" Endian="little" Seek="0"'
        write(fh,'(A,3(1X,I0),3(A))')'                Dimensions="',ka+1,ja+1,ia+1,'"> ',gridh5file,':z </DataItem>'
        write(fh,'(A)')'    </Geometry>'
        !
        write(fh,'(A)')'  </Domain>'
        write(fh,'(A)')'</Xdmf>'
        close(fh)
        print*,' ** grid: ',gridh5file,' >> visu.xdmf'
      elseif(mode=='newvisu') then
        ! connect to a new flowfield data file
        open(fh,file='visu.xdmf',form='formatted')
        read(fh,'(////////////)')
        write(fh,*)
        write(fh,'(A)')'    <Grid Name="001" GridType="Uniform">'
        write(fh,'(A,F12.6,A)')'      <Time Value="',timesec,'" />'
        write(fh,'(A)')'      <Topology Reference="/Xdmf/Domain/Topology[1]"/>'
        write(fh,'(A)')'      <Geometry Reference="/Xdmf/Domain/Geometry[1]"/>'
        close(fh)
      elseif(mode=='animati') then
        open(fh,file='visu.xdmf',form='formatted',access='append')
        backspace(fh)
        backspace(fh)
        write(fh,*)
        write(fh,'(A)')'    <Grid Name="001" GridType="Uniform">'
        write(fh,'(A,F12.6,A)')'      <Time Value="',timesec,'" />'
        write(fh,'(A)')'      <Topology Reference="/Xdmf/Domain/Topology[1]"/>'
        write(fh,'(A)')'      <Geometry Reference="/Xdmf/Domain/Geometry[1]"/>'
        close(fh)
      elseif(mode=='data') then
        open(fh,file='visu.xdmf',form='formatted',access='append')
        backspace(fh)
        backspace(fh)
        backspace(fh)
      endif
      !
      if(present(dataname)) then
        write(fh,'(3(A))')'      <Attribute Name="',dataname,'" Center="Node">'
        write(fh,'(A)')'        <DataItem Format="HDF" DataType="Float" Precision="8" Endian="little" Seek="0"'
        write(fh,'(A,3(1X,I0),5(A))')'                   Dimensions="',ka+1,ja+1,ia+1,'"> ',flowh5file,':',dataname,'</DataItem>'
        write(fh,'(A)')'      </Attribute>'
      endif
      !
      ! open(fh,file='visu.xdmf',form='formatted',access='append')
      ! write(fh,'(A)')'    </Grid>'
      ! write(fh,'(A)')'  </Domain>'
      ! write(fh,'(A)')'</Xdmf>'
      ! close(fh)
      ! print*,' ** ',flowh5file,':',dataname,' >> visu.xdmf'
      !
    endif
    !
  end subroutine xdmfwriter
  !+-------------------------------------------------------------------+
  !| The end of the subroutine xdmfwriter.                             |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write mean flow statistics.            |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 28-12-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writemeanflow
    !
    use commvar,  only : nstep,iomode
    use statistic,only : nsamples,nstep_sbeg,time_sbeg,mean_time_weight, &
                         rom,u1m,u2m,u3m,pm,tm,                        &
                         u11,u22,u33,u12,u13,u23,pp,tt,tu1,tu2,tu3,    &
                         u111,u222,u333,u112,u113,                     &
                         u122,u133,u223,u233,u123,                     &
                         u1rem,u2rem,u3rem,pu1,pu2,pu3,                &
                         sgmam11,sgmam22,sgmam33,                      &
                         sgmam12,sgmam13,sgmam23,                      &
                         disspa,predil,visdif1,visdif2,visdif3
    use hdf5io
    !
    if(lio) call bakupfile(file='outdat/meanflow.'//iomode//'5')
    !
    call h5io_init('outdat/meanflow.'//iomode//'5',mode='write')
    call h5write(varname='rom',var=rom(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u1m',var=u1m(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u2m',var=u2m(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u3m',var=u3m(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='pm ',var=pm (0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='tm ',var=tm (0:im,0:jm,0:km),mode=iomode)
    call h5io_end
    !
    if(lio) call bakupfile(file='outdat/2ndsta.'//iomode//'5')
    call h5io_init('outdat/2ndsta.'//iomode//'5',mode='write')
    call h5write(varname='u11',var=u11(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u22',var=u22(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u33',var=u33(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u12',var=u12(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u13',var=u13(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u23',var=u23(0:im,0:jm,0:km),mode=iomode)
    !
    call h5write(varname='pp', var=pp(0:im,0:jm,0:km) ,mode=iomode)
    call h5write(varname='tt', var=tt(0:im,0:jm,0:km) ,mode=iomode)
    call h5write(varname='tu1',var=tu1(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='tu2',var=tu2(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='tu3',var=tu3(0:im,0:jm,0:km),mode=iomode)
    call h5io_end
    !
    if(lio) call bakupfile(file='outdat/3rdsta.'//iomode//'5')
    call h5io_init('outdat/3rdsta.'//iomode//'5',mode='write')
    call h5write(varname='u111',var=u111(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u222',var=u222(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u333',var=u333(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u112',var=u112(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u113',var=u113(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u122',var=u122(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u133',var=u133(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u223',var=u223(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u233',var=u233(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='u123',var=u123(0:im,0:jm,0:km),mode=iomode)
    call h5io_end
    !
    if(lio) call bakupfile(file='outdat/budget.'//iomode//'5')
    call h5io_init('outdat/budget.'//iomode//'5',mode='write')
    call h5write(varname='disspa', var=disspa(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='predil', var=predil(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='pu1',    var=pu1(0:im,0:jm,0:km)   ,mode=iomode)
    call h5write(varname='pu2',    var=pu2(0:im,0:jm,0:km)   ,mode=iomode)
    call h5write(varname='pu3',    var=pu3(0:im,0:jm,0:km)   ,mode=iomode)
    call h5write(varname='u1rem',  var=u1rem(0:im,0:jm,0:km) ,mode=iomode)
    call h5write(varname='u2rem',  var=u2rem(0:im,0:jm,0:km) ,mode=iomode)
    call h5write(varname='u3rem',  var=u3rem(0:im,0:jm,0:km) ,mode=iomode)
    call h5write(varname='visdif1',var=visdif1(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='visdif2',var=visdif2(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='visdif3',var=visdif3(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam11',var=sgmam11(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam22',var=sgmam22(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam33',var=sgmam33(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam12',var=sgmam12(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam13',var=sgmam13(0:im,0:jm,0:km),mode=iomode)
    call h5write(varname='sgmam23',var=sgmam23(0:im,0:jm,0:km),mode=iomode)
    call h5io_end
    !
    if(lio) then
      call h5srite(varname='nstep',     var=nstep,     filename='outdat/meanflow.'//iomode//'5')
      call h5srite(varname='nsamples',  var=nsamples,  filename='outdat/meanflow.'//iomode//'5')
      call h5srite(varname='nstep_sbeg',var=nstep_sbeg,filename='outdat/meanflow.'//iomode//'5')
      call h5srite(varname='time_sbeg', var=time_sbeg, filename='outdat/meanflow.'//iomode//'5')
      call h5srite(varname='mean_time_weight',var=mean_time_weight,filename='outdat/meanflow.'//iomode//'5')
      call h5srite(varname='nstep',     var=nstep,     filename=  'outdat/2ndsta.'//iomode//'5')
      call h5srite(varname='nsamples',  var=nsamples,  filename=  'outdat/2ndsta.'//iomode//'5')
      call h5srite(varname='nstep_sbeg',var=nstep_sbeg,filename=  'outdat/2ndsta.'//iomode//'5')
      call h5srite(varname='time_sbeg', var=time_sbeg, filename=  'outdat/2ndsta.'//iomode//'5')
      call h5srite(varname='mean_time_weight',var=mean_time_weight,filename='outdat/2ndsta.'//iomode//'5')
      call h5srite(varname='nstep',     var=nstep,     filename=  'outdat/3rdsta.'//iomode//'5')
      call h5srite(varname='nsamples',  var=nsamples,  filename=  'outdat/3rdsta.'//iomode//'5')
      call h5srite(varname='nstep_sbeg',var=nstep_sbeg,filename=  'outdat/3rdsta.'//iomode//'5')
      call h5srite(varname='time_sbeg', var=time_sbeg, filename=  'outdat/3rdsta.'//iomode//'5')
      call h5srite(varname='mean_time_weight',var=mean_time_weight,filename='outdat/3rdsta.'//iomode//'5')
      call h5srite(varname='nstep',     var=nstep,     filename=  'outdat/budget.'//iomode//'5')
      call h5srite(varname='nsamples',  var=nsamples,  filename=  'outdat/budget.'//iomode//'5')
      call h5srite(varname='nstep_sbeg',var=nstep_sbeg,filename=  'outdat/budget.'//iomode//'5')
      call h5srite(varname='time_sbeg', var=time_sbeg, filename=  'outdat/budget.'//iomode//'5')
      call h5srite(varname='mean_time_weight',var=mean_time_weight,filename='outdat/budget.'//iomode//'5')
    endif
    !
  end subroutine writemeanflow
  !+-------------------------------------------------------------------+
  !| The end of the subroutine writemeanflow.                          |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to dump all computation data              |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writechkpt(timerept)
    !
    use commvar, only: time,nstep,filenumb,fnumslic,num_species,im,jm, &
                       km,lwsequ,lavg,force,numq,imbroot,limmbou,      &
                       turbmode,feqchkpt,iomode
    use commarray,only : x,rho,vel,prs,tmp,spc,q,ssf,lshock,crinod
    use models,   only : tke,omg,miut
    use statistic,only : liosta!,nsamples,massflux,massflux_target
    ! use bc,       only : ninflowslice
    !
    use hdf5io
    !
    !
    ! arguments
    logical,intent(in),optional :: timerept
    !
    ! local data
    real(real_kind),allocatable :: rshock(:,:,:),rcrinod(:,:,:)
    character(len=2) :: qname
    character(len=3) :: spname
    integer :: jsp,i,fh,ios,j,k
    logical :: lfopen
    real(clock_kind) :: time_beg
    real(clock_kind),save :: subtime=0.e0_clock_kind
    integer(int64),save :: nstep_save=0
    
    if(nstep<=nstep_save) return

    if(present(timerept)) then


      if(timerept) time_beg=ptime()


    endif 
    !
    call writeflfed()

    if(lavg .and. liosta) then
      !
      call writemeanflow
      !
    endif
    !
    ! flush all openned files
    fh=20
    lfopen=.true.
    !
    do while(lfopen)
      inquire(unit=fh, opened=lfopen,iostat=ios)
      !
      if(lfopen .and. ios==0) then
        flush(fh)
        fh=fh+1
      elseif(ios .ne. 0) then
        print*,' !! error with opening file unit:',fh
      endif
    enddo
    !
    nxtchkpt=nstep+feqchkpt

    nstep_save=nstep

    if(present(timerept)) then
      if(timerept) then
      !
      subtime=subtime+ptime()-time_beg
      !
      if(lio .and. lreport .and. ltimrpt) call timereporter(routine='writechkpt', &
                                              timecost=subtime, &
                                              message='write checkpoint')
      !
      endif
    endif
    
    return
    !
  end subroutine writechkpt
  !+-------------------------------------------------------------------+
  !| The end of the subroutine writechkpt.                             |
  !+-------------------------------------------------------------------+
  !!
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write slice cut.                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 10-10-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writeslice(subtime,include_derivatives)
    !
    use parallel, only: irk_islice,jrk_jslice,krk_kslice,mpi_islice,   &
                        mpi_jslice,mpi_kslice
    use commvar,  only: fnumslic,nstep,time,islice,jslice,kslice,im,jm,km
    use commarray,only: rho,vel,prs,tmp,dvel,dtmp
    use hdf5io
    !
    ! arguments
    real(clock_kind),intent(inout),optional :: subtime
    logical,intent(in),optional :: include_derivatives
    !
    ! local data
    character(len=5) :: stepname
    character(len=14) :: filename
    integer :: i,j,k
    integer(int64),save :: nstep_save=0
    real(clock_kind) :: time_beg
    logical :: write_derivatives
    !
    if(present(subtime)) time_beg=ptime() 
    write_derivatives=.true.
    if(present(include_derivatives)) write_derivatives=include_derivatives
    
    if(nstep<=nstep_save) return

    if(irk==irk_islice) then
      !
      i=islice-ig0
      !
      if(i<0 .or. i>im) then
        print*,' !! islice location error !! i=',i
        stop
      endif
      !
      write(stepname,'(i5.5)')fnumslic
      !
      filename='islice'//stepname//'.h5'
      !
      call h5io_init(filename='islice/'//filename,mode='write',        &
                                                        comm=mpi_islice)
      ! call h5write(varname='ro',var=rho(i,0:jm,0:km),  dir='i')
      call h5write(varname='u1',var=vel(i,0:jm,0:km,1),dir='i')
      call h5write(varname='u2',var=vel(i,0:jm,0:km,2),dir='i')
      call h5write(varname='u3',var=vel(i,0:jm,0:km,3),dir='i')
      call h5write(varname='p', var=prs(i,0:jm,0:km)  ,dir='i')
      call h5write(varname='t', var=tmp(i,0:jm,0:km)  ,dir='i')
      !
      if(write_derivatives) then
        call h5write(varname='dudx',var=dvel(i,0:jm,0:km,1,1),dir='i')
        call h5write(varname='dudy',var=dvel(i,0:jm,0:km,1,2),dir='i')
        call h5write(varname='dudz',var=dvel(i,0:jm,0:km,1,3),dir='i')
        call h5write(varname='dvdx',var=dvel(i,0:jm,0:km,2,1),dir='i')
        call h5write(varname='dvdy',var=dvel(i,0:jm,0:km,2,2),dir='i')
        call h5write(varname='dvdz',var=dvel(i,0:jm,0:km,2,3),dir='i')
        call h5write(varname='dwdx',var=dvel(i,0:jm,0:km,3,1),dir='i')
        call h5write(varname='dwdy',var=dvel(i,0:jm,0:km,3,2),dir='i')
        call h5write(varname='dwdz',var=dvel(i,0:jm,0:km,3,3),dir='i')
      endif
      !
      call h5io_end
      !
      if(jrk==0 .and. krk==0) then
        call h5srite(filename='islice/'//filename,varname='nstep',var=nstep)
        call h5srite(filename='islice/'//filename,varname='time', var=time)
      endif
      !
    endif
    !
    if(jrk==jrk_jslice) then
      !
      j=jslice-jg0
      !
      if(j<0 .or. j>jm) then
        print*,' !! jslice location error !! j=',j
        stop
      endif
      !
      write(stepname,'(i5.5)')fnumslic
      !
      filename='jslice'//stepname//'.h5'
      !
      call h5io_init(filename='jslice/'//filename,mode='write',        &
                                                        comm=mpi_jslice)
      ! call h5write(varname='ro',var=rho(0:im,j,0:km),  dir='j')
      call h5write(varname='u1',var=vel(0:im,j,0:km,1),dir='j')
      call h5write(varname='u2',var=vel(0:im,j,0:km,2),dir='j')
      call h5write(varname='u3',var=vel(0:im,j,0:km,3),dir='j')
      call h5write(varname='p', var=prs(0:im,j,0:km)  ,dir='j')
      call h5write(varname='t', var=tmp(0:im,j,0:km)  ,dir='j')
      !
      if(write_derivatives) then
        call h5write(varname='dudx',var=dvel(0:im,j,0:km,1,1),dir='j')
        call h5write(varname='dudy',var=dvel(0:im,j,0:km,1,2),dir='j')
        call h5write(varname='dudz',var=dvel(0:im,j,0:km,1,3),dir='j')
        call h5write(varname='dvdx',var=dvel(0:im,j,0:km,2,1),dir='j')
        call h5write(varname='dvdy',var=dvel(0:im,j,0:km,2,2),dir='j')
        call h5write(varname='dvdz',var=dvel(0:im,j,0:km,2,3),dir='j')
        call h5write(varname='dwdx',var=dvel(0:im,j,0:km,3,1),dir='j')
        call h5write(varname='dwdy',var=dvel(0:im,j,0:km,3,2),dir='j')
        call h5write(varname='dwdz',var=dvel(0:im,j,0:km,3,3),dir='j')
        call h5write(varname='dtdy',var=dtmp(0:im,j,0:km,2),dir='j')
      endif
      !
      call h5io_end
      !
      if(irk==0 .and. krk==0) then
        call h5srite(filename='jslice/'//filename,varname='nstep',var=nstep)
        call h5srite(filename='jslice/'//filename,varname='time', var=time)
      endif
      !
    endif
    !
    if(krk==krk_kslice) then
      !
      k=kslice-kg0
      !
      if(k<0 .or. k>km) then
        print*,' !! kslice location error !! k=',k
        stop
      endif
      !
      write(stepname,'(i5.5)')fnumslic
      !
      filename='kslice'//stepname//'.h5'
      !
      call h5io_init(filename='kslice/'//filename,mode='write',        &
                                                        comm=mpi_kslice)
      ! call h5write(varname='ro',var=rho(0:im,0:jm,k),  dir='k')
      call h5write(varname='u1',var=vel(0:im,0:jm,k,1),dir='k')
      call h5write(varname='u2',var=vel(0:im,0:jm,k,2),dir='k')
      call h5write(varname='u3',var=vel(0:im,0:jm,k,3),dir='k')
      call h5write(varname='p', var=prs(0:im,0:jm,k)  ,dir='k')
      call h5write(varname='t', var=tmp(0:im,0:jm,k)  ,dir='k')
      !
      if(write_derivatives) then
        call h5write(varname='dudx',var=dvel(0:im,0:jm,k,1,1),dir='k')
        call h5write(varname='dudy',var=dvel(0:im,0:jm,k,1,2),dir='k')
        call h5write(varname='dudz',var=dvel(0:im,0:jm,k,1,3),dir='k')
        call h5write(varname='dvdx',var=dvel(0:im,0:jm,k,2,1),dir='k')
        call h5write(varname='dvdy',var=dvel(0:im,0:jm,k,2,2),dir='k')
        call h5write(varname='dvdz',var=dvel(0:im,0:jm,k,2,3),dir='k')
        call h5write(varname='dwdx',var=dvel(0:im,0:jm,k,3,1),dir='k')
        call h5write(varname='dwdy',var=dvel(0:im,0:jm,k,3,2),dir='k')
        call h5write(varname='dwdz',var=dvel(0:im,0:jm,k,3,3),dir='k')
      endif
      !
      call h5io_end
      !
      if(irk==0 .and. jrk==0) then
        call h5srite(filename='kslice/'//filename,varname='nstep',var=nstep)
        call h5srite(filename='kslice/'//filename,varname='time', var=time)
      endif
      !
    endif
    !
    fnumslic=fnumslic+1
    
    nstep_save=nstep

    if(present(subtime)) subtime=subtime+ptime()-time_beg 
    !
    return
    !
  end subroutine writeslice
  !+-------------------------------------------------------------------+
  !| The end of the subroutine output.                                 |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write data at the immersed boundary.   |
  !| for cylinder configuration.                                       |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 20-07-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine writecylimmbou
    !
    use commtype,  only : sboun
    use commvar,   only : immbond,num_species,pinf
    use fludyna,   only : fvar2q,q2fvar
    !
    ! local data
    integer :: fh,jb,kb,nb
    real(real_kind) :: xc,yc,radi,varmin
    real(real_kind) :: vel_bou(3),prs_bou,rho_bou,tmp_bou,spc_bou(num_species)
    real(real_kind),allocatable,save :: alfa(:)
    integer,allocatable,save :: ialf(:)
    type(sboun),pointer :: pb
    !
    logical,save :: firstcall=.true.
    !
    nb=size(immbond)
    !
    if(firstcall) then
      !
      xc=5.e0_real_kind
      yc=5.e0_real_kind
      ! radi=0.5d0
      !
      allocate(alfa(nb),ialf(nb))
      !
      do jb=1,nb
        !
        pb=>immbond(jb)
        !
        radi=sqrt((pb%x(1)-xc)**2+(pb%x(2)-yc)**2)
        !
        if(pb%x(2)-yc>=0.e0_real_kind) then
          alfa(jb)=pi-acos((pb%x(1)-xc)/radi)
        else
          alfa(jb)=pi+acos((pb%x(1)-xc)/radi)
        endif
        !
      enddo
      !
      ! sort the array according to the order of alfa
      ialf=0
      do kb=1,nb
        !
        varmin=1.e10_real_kind
        do jb=1,nb
          !
          if(any(ialf(1:kb)==jb)) cycle
          !
          if(alfa(jb)<varmin) then
            varmin=alfa(jb)
            ialf(kb)=jb
          endif
          !
        enddo
        !
      enddo
      !
      firstcall=.false.
      !
    endif
    !
    ! do jb=1,nb
    !   write(*,*)jb,ialf(jb),alfa(ialf(jb))
    !   print*,'------------------------------------------'
    ! enddo
    !
    fh=get_unit()
    open(fh,file='outdat/immbou.dat')
    write(fh,'(2(1X,A20))')'alfa','p'
    !
    do jb=1,nb
      !
      kb=ialf(jb)
      !
      pb=>immbond(kb)
      !
      call q2fvar(      q=  pb%qimag,                 &
                    density=rho_bou,                  &
                   velocity=vel_bou(:),               &
                   pressure=prs_bou,                  &
                temperature=tmp_bou,                  &
                    species=spc_bou                   )
      !
      write(fh,'(2(1X,E20.13E2))')alfa(kb),2.e0_real_kind*(prs_bou-pinf)
      !
    enddo
    !
    close(fh)
    print*,' << outdat/immbou.dat'
    !
    ! call mpistop
    !
    ! fh=get_unit()
    !
  end subroutine writecylimmbou
  !+-------------------------------------------------------------------+
  !| The end of the subroutine writecylimmbou.                         |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is used to write report file.                     |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 12-02-2021  | Created by J. Fang @ Warrington                     |
  !+-------------------------------------------------------------------+
  subroutine timerept
    !
    use commvar, only : nstep,maxstep,ctime,flowtype,conschm,          &
                        difschm,rkscheme,ia,ja,ka,preptime,nsrpt
    use parallel,only : mpirankmax
    use grid_count_math, only: grid_count64
    !
    ! local data
    logical,save :: linit=.true.
    logical :: lexist
    integer :: i
    integer,save :: hand_rp
    integer(int64),save :: repsp
    !
    if(lio) then
      !
      if(linit) then
        !
        preptime=ptime()-preptime
        !
        inquire(file='report.txt', exist=lexist)
        !
        if(lexist) call system('mv -v report.txt report.bak')
        !
        call system('echo "----------------------------------------------------------------" > report.txt')
        call system('echo "CPU infomation" >> report.txt')
        call system('echo "----------------------------------------------------------------" >> report.txt')
        call system('lscpu | grep "Model name" >> report.txt')
        call system('lscpu | grep "CPU MHz" >> report.txt')
        call system('lscpu | grep "Socket(s):" >> report.txt')
        call system('lscpu | grep "Core(s) per socket:" >> report.txt')
        call system('lscpu | grep "Thread(s) per core:" >> report.txt')
        call system('lscpu | grep "cache" >> report.txt')
        call system('echo "----------------------------------------------------------------" >> report.txt')
        !
        hand_rp=get_unit()
        !
        open(hand_rp,file='report.txt',position="append")
        write(hand_rp,'(A)')'  statistic of computing time'
        write(hand_rp,'(A,A)')'     flowtype: ',trim(flowtype)
        write(hand_rp,'(A,A)')'  conv scheme: ',trim(conschm)
        write(hand_rp,'(A,A)')'  diff scheme: ',trim(difschm)
        write(hand_rp,'(A,A)')'    rk scheme: ',trim(rkscheme)
        write(hand_rp,'(4(A,I0))')'    grid size: ',ia,' x ',ja,' x ', &
                                           ka,' = ',grid_count64([ia+1,ja+1,ka+1])
        write(hand_rp,'(1(A,I0))')'     mpi size: ',mpirankmax+1
        write(hand_rp,'(2X,A,E13.6E2)')'time cost for preparation : ',preptime
        !
        close(hand_rp)
        !
        repsp=0
        !
        linit=.false.
        !
      endif
      !
      if(nstep<=repsp+1) return 
      ! just reported
      !
      open(hand_rp,file='report.txt',position="append")
      !
      write(hand_rp,'(2X,62A)')('-',i=1,62)
      write(hand_rp,'(2X,2(A,I7))')'time report from nstep : ',repsp,  &
                                                ' to nstep : ',nstep
      write(hand_rp,'(2X,62A)')('-',i=1,62)
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'total time cost : ',    &
                            ctime(2),' - ',100.e0_real_kind*ctime(2)/ctime(2),' %'
      !
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'  - rk          : ',    &
                            ctime(3),' - ',100.e0_real_kind*ctime(3)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - rhs       : ',    &
                            ctime(4),' - ',100.e0_real_kind*ctime(4)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - Convc   : ',    &
                            ctime(9),' - ',100.e0_real_kind*ctime(9)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'        - ssf   : ',    &
                          ctime(12),' - ',100.e0_real_kind*ctime(12)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - Diffu   : ',    &
                          ctime(10),' - ',100.e0_real_kind*ctime(10)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - React   : ',    &
                          ctime(13),' - ',100.e0_real_kind*ctime(13)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - filter    : ',    &
                            ctime(8),' - ',100.e0_real_kind*ctime(8)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - io        : ',    &
                            ctime(6),' - ',100.e0_real_kind*ctime(6)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - io_slices : ',    &
                          ctime(23),' - ',100.e0_real_kind*ctime(23)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - sta       : ',    &
                            ctime(5),' - ',100.e0_real_kind*ctime(5)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - ib        : ',    &
                          ctime(11),' - ',100.e0_real_kind*ctime(11)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - image   : ',    &
                          ctime(24),' - ',100.e0_real_kind*ctime(24)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - sync    : ',    &
                          ctime(25),' - ',100.e0_real_kind*ctime(25)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'      - ghost   : ',    &
                          ctime(26),' - ',100.e0_real_kind*ctime(26)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - com         : ',    &
                           ctime(7), ' - ',100.e0_real_kind*ctime(7)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - q_sum       : ',    &
                         ctime(14), ' - ',100.e0_real_kind*ctime(14)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - q2var       : ',    &
                         ctime(15), ' - ',100.e0_real_kind*ctime(15)/ctime(2),' %'
      write(hand_rp,'(2X,A,E13.6E2,A,F6.2,A)')'    - crfix       : ',    &
                         ctime(16), ' - ',100.e0_real_kind*ctime(16)/ctime(2),' %'
      !
      flush(hand_rp)
      !
      close(hand_rp)
      !
      print*,' << report.txt'
      !
    endif
    !
    repsp=nstep
    ctime=0.e0_real_kind
    !
  end subroutine timerept
  !+-------------------------------------------------------------------+
  !| The end of the subroutine timerept.                               |
  !+-------------------------------------------------------------------+
  !
  !+-------------------------------------------------------------------+
  !| This subroutine is to write immersed boundary structure           |
  !+-------------------------------------------------------------------+
  !| CHANGE RECORD                                                     |
  !| -------------                                                     |
  !| 18-Aug-2021: Created by J. Fang @ Appleton                        |
  !+-------------------------------------------------------------------+
  subroutine write_sboun(abound,item2w)
    !
    use commtype, only : sboun
    use commvar,  only : ndims
    use commarray,only : x,cell
    use commcal,  only : ijkin,ijkcellin
    !
    ! arguments
    type(sboun),intent(in) :: abound(:)
    character(len=*),intent(in) :: item2w
    !
    ! local data
    integer :: counter,n,n1,m,i,j,k,fh
    real(real_kind),allocatable :: xcell(:,:)
    !
    select case(item2w)
    case('bound')
      !
      counter=0
      do n=1,size(abound)
        if(abound(n)%localin) counter=counter+1
      enddo
      !
      if(counter>0) then
        fh=get_unit()
        open(fh,file='tecbound'//mpirankname//'.dat')
        write(fh,'(A)')' VARIABLES = "x" "y" "z" '
        write(fh,'(A)')'ZONE T="ZONE 001"'
        write(fh,'(A,I0,A)')'I=',counter,', J=1, K=1, ZONETYPE=Ordered'
        write(fh,'(A)')'DATAPACKING=POINT'
        do n=1,size(abound)
          if(abound(n)%localin) then
            write(fh,'(3(1X,E20.13E2))')abound(n)%x(:)
          endif
        enddo
        close(fh)
        print*,' << tecbound',mpirankname,'.dat'
      endif
      !
    case('ghost')
      !
      counter=0
      do n=1,size(abound)
        i=abound(n)%igh(1)-ig0
        j=abound(n)%igh(2)-jg0
        k=abound(n)%igh(3)-kg0
        if(ijkin(i,j,k)) counter=counter+1
      enddo
      !
      if(counter>0) then
        !
        fh=get_unit()
        open(fh,file='tecghost'//mpirankname//'.dat')
        write(fh,'(A)')' VARIABLES = "x" "y" "z" '
        write(fh,'(A)')'ZONE T="ZONE 001"'
        write(fh,'(A,I0,A)')'I=',counter,', J=1, K=1, ZONETYPE=Ordered'
        write(fh,'(A)')'DATAPACKING=POINT'
        do n=1,size(abound)
          i=abound(n)%igh(1)-ig0
          j=abound(n)%igh(2)-jg0
          k=abound(n)%igh(3)-kg0
          if(ijkin(i,j,k)) then
            write(fh,'(3(1X,E20.13E2))')x(i,j,k,:)
          endif
        enddo
        close(fh)
        print*,' << tecghost',mpirankname,'.dat'
        !
      endif
      !
    case('image')
      !
      counter=0
      do n=1,size(abound)
        if(abound(n)%localin) counter=counter+1
      enddo
      !
      if(mpirank==0) then
        fh=get_unit()
        open(fh,file='tecimage'//mpirankname//'.dat')
        write(fh,'(A)')' VARIABLES = "x" "y" "z" '
        write(fh,'(A)')'ZONE T="ZONE 001"'
        write(fh,'(A,I0,A)')'I=',size(abound),', J=1, K=1, ZONETYPE=Ordered'
        write(fh,'(A)')'DATAPACKING=POINT'
        do n=1,size(abound)
          write(fh,'(3(1X,E20.13E2))')abound(n)%ximag(:)
        enddo
        close(fh)
        print*,' << tecimage',mpirankname,'.dat'
      endif
      !
    case('icell')
      !
      allocate(xcell(1:2**ndims,1:3))
      !
      counter=0
      do n=1,size(abound)
        !
        i=abound(n)%icell(1)-ig0
        j=abound(n)%icell(2)-jg0
        k=abound(n)%icell(3)-kg0
        !
        if(ijkcellin(i,j,k)) then
          counter=counter+1
        endif
        !
      enddo
      !
      if(counter>0) then
        !
        fh=get_unit()
        open(fh,file='tecicell'//mpirankname//'.dat')
        !
        if(ndims==2) then
          write(fh,'(A)')'TITLE = "FE-Volume QUADRILATERAL Data"'
          write(fh,'(a)')'variables = "x", "y", "z"'
          write(fh,'((A,I0,A))')'ZONE T="',mpirank,'"'
          write(fh,'(2(A,I0),A)')'DATAPACKING=POINT, NODES= ',counter*4, &
                                 ', ELEMENTS= ',counter,', ZONETYPE=FEQUADRILATERAL'
        elseif(ndims==3) then
          write(fh,'(A)')'TITLE = "FE-Volume BRICK Data"'
          write(fh,'(a)')'variables = "x", "y", "z"'
          write(fh,'((A,I0,A))')'ZONE T="',mpirank,'"'
          write(fh,'(2(A,I0),A)')'DATAPACKING=POINT, NODES= ',counter*8, &
                                 ', ELEMENTS= ',counter,', ZONETYPE=FEBRICK'
        endif
        !
        do n=1,size(abound)
          !
          i=abound(n)%icell(1)-ig0
          j=abound(n)%icell(2)-jg0
          k=abound(n)%icell(3)-kg0
          !
          if(ijkcellin(i,j,k)) then
            !
            write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(1,:)
            write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(2,:)
            write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(3,:)
            write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(4,:)
            !
            if(ndims==3 ) then
              write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(5,:)
              write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(6,:)
              write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(7,:)
              write(fh,'(3(1X,E20.13E2))')cell(i,j,k)%x(8,:)
            endif
            !
          endif
          !
        enddo
        write(fh,'(8(1X,I0))')(m,m=1,counter*2**ndims)
        close(fh)
        print*,' << tecicell',mpirankname,'.dat'
        !
      endif
      !
      deallocate(xcell)
      !
    case default
      stop ' ERROR 1, item2w not defined @ write_sboun'
    end select
    !
    !
  end subroutine write_sboun
  !+-------------------------------------------------------------------+
  !| The end of the subroutine write_sboun.                            |
  !+-------------------------------------------------------------------+
  !!
  !
end module readwrite
!+---------------------------------------------------------------------+
!| The end of the module readwrite.                                    |
!+---------------------------------------------------------------------+
