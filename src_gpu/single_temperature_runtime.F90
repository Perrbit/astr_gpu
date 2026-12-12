module single_temperature_runtime
  use iso_c_binding, only: c_double,c_int
  use iso_fortran_env, only: int64
  use ieee_arithmetic, only: ieee_is_finite
  use astr_precision, only: real_kind
  use commvar, only: ia,ja,ka,im,jm,km,hm,numq
  use commarray, only: q,x
  use parallel, only: ig0,jg0,kg0,lio,mpirank
  use mpi
  use hdf5
  use checkpoint_state_io, only: checkpoint_state_require
  use hdf5io, only: h5io_init,h5file_id
  use output_input_resources, only: initial_source_path
  use single_temperature_mechanism_data, only: mechanism_digest,mechanism_species=>num_species
  use insitu_checkpoint_batch, only: file_fingerprint
  use case_model_options, only: apply_ode_tolerances,apply_local_activity,get_case_option
  implicit none
  private
  public :: read_single_temperature_initial,configure_single_temperature_spacing,single_temperature_inverse_spacing
  public :: single_temperature_checkpoint_metadata
  public :: configure_single_temperature_ode,single_temperature_ode,single_temperature_activity
  public :: single_temperature_soret_enabled
  public :: premixed_boundary_enabled,inlet_temperature,inlet_mass_flux,inlet_mass_fractions,outlet_pressure
  public :: single_temperature_open_ends,single_temperature_open_targets,single_temperature_metadata_size
  public :: single_temperature_swbli_ends,read_single_temperature_swbli_targets
  real(c_double),save :: single_temperature_inverse_spacing(3)
  logical,save :: premixed_boundary_enabled=.false.
  real(c_double),save :: inlet_temperature=0._c_double,inlet_mass_flux=0._c_double,outlet_pressure=0._c_double
  real(c_double),save :: inlet_mass_fractions(mechanism_species)=0._c_double
  integer,parameter :: single_temperature_boundary_end=14+mechanism_species
  integer,parameter :: single_temperature_metadata_size=single_temperature_boundary_end+4
  real(c_double),protected,save :: single_temperature_ode(2)=[1.e-6_c_double,1.e-17_c_double]
  real(c_double),protected,save :: single_temperature_activity(1)=0._c_double
  integer(int64),save :: build_identity(2)
  logical,save :: build_identity_ready=.false.
contains
  logical function single_temperature_soret_enabled()
    character(3) :: mode
    call get_case_option('single_temperature_soret',mode)
    single_temperature_soret_enabled=mode=='on'
  end function

  subroutine require(condition,label)
    logical,intent(in) :: condition
    character(*),intent(in) :: label
    call checkpoint_state_require(condition,MPI_COMM_WORLD,'fixed single temperature: '//label)
  end subroutine

  subroutine configure_single_temperature_ode()
    logical :: ok
    call apply_ode_tolerances(single_temperature_ode,ok)
    call require(ok,'expected positive ode_rtol and ode_atol_y; ode_atol_ev_factor requires two temperatures')
    if(lio) write(*,'(a,2(1x,es25.16e3))') 'ASTR_SINGLE_TEMPERATURE_ODE rtol/atol_y=',single_temperature_ode
    call apply_local_activity(single_temperature_activity,ok)
    call require(ok,'expected nonnegative local_activity_threshold; local_vt_threshold requires two temperatures')
    if(lio.and.single_temperature_activity(1)>0._c_double) write(*,'(a,1x,es25.16e3)') &
      'ASTR_SINGLE_TEMPERATURE_ACTIVITY threshold=',single_temperature_activity(1)
  end subroutine

  subroutine single_temperature_checkpoint_metadata(metadata)
    integer(int64),intent(out) :: metadata(single_temperature_metadata_size)
    integer :: err,i
    logical :: ok
    character(16) :: hex_word
    if(.not.build_identity_ready) then
      ok=.true.
      if(mpirank==0) call file_fingerprint('/proc/self/exe',build_identity(1),build_identity(2),ok)
      call require(ok,'cannot identify the running executable')
      call MPI_Bcast(build_identity,2,MPI_INTEGER8,0,MPI_COMM_WORLD,err)
      call require(err==MPI_SUCCESS,'checkpoint executable identity broadcast')
      build_identity_ready=.true.
    endif
    metadata(1)=5_int64
    do i=1,4
      hex_word=mechanism_digest(16*i-15:16*i)
      read(hex_word,'(Z16)') metadata(i+1)
    enddo
    metadata(6:7)=build_identity
    metadata(8:10)=transfer(single_temperature_inverse_spacing,metadata(8:10))
    metadata(11)=merge(1_int64,0_int64,premixed_boundary_enabled)
    metadata(12:single_temperature_boundary_end)=transfer(single_temperature_open_targets(),metadata(12:))
    metadata(single_temperature_boundary_end+1:single_temperature_metadata_size-1)= &
      transfer([single_temperature_ode,single_temperature_activity],metadata(12:))
    metadata(single_temperature_metadata_size)=merge(1_int64,0_int64,single_temperature_soret_enabled())
  end subroutine

  function single_temperature_open_ends() result(ends)
    integer(c_int) :: ends(2)
    ends=int(merge(1,0,[ig0==0,ig0+im==ia]),c_int)
  end function

  function single_temperature_swbli_ends() result(ends)
    integer(c_int) :: ends(4)
    ends=int(merge(1,0,[ig0==0,ig0+im==ia,jg0==0,jg0+jm==ja]),c_int)
  end function

  subroutine read_single_temperature_swbli_targets(inlet,top)
    real(c_double),intent(out) :: inlet(0:jm,numq),top(0:im,numq)
    integer :: err
    call h5io_init(trim(initial_source_path(3)),'read')
    call read_target('swbli_inlet_q',ja,jg0,inlet)
    call read_target('swbli_top_q',ia,ig0,top)
    call h5fclose_f(h5file_id,err)
    call require(err==0,'close SWBLI target file')
  contains
    subroutine read_target(name,intervals,start,part)
      character(*),intent(in) :: name
      integer,intent(in) :: intervals,start
      real(c_double),intent(out),contiguous :: part(:,:)
      integer(hid_t) :: dataset,filespace,memory
      integer(hsize_t) :: dims(2),maximum(2),shape_part(2)
      integer :: rank,stat
      call h5dopen_f(h5file_id,name,dataset,stat)
      call require(stat==0,'missing SWBLI target: '//name)
      call h5dget_space_f(dataset,filespace,stat)
      call require(stat==0,'read SWBLI target dataspace')
      call h5sget_simple_extent_ndims_f(filespace,rank,stat)
      call require(stat==0.and.rank==2,'SWBLI target must have node and conserved axes')
      call h5sget_simple_extent_dims_f(filespace,dims,maximum,stat)
      call require(stat==2.and.all(dims==[int(intervals+1,hsize_t),int(numq,hsize_t)]),'SWBLI target dimensions')
      shape_part=int(shape(part),hsize_t)
      call h5sselect_hyperslab_f(filespace,H5S_SELECT_SET_F,[int(start,hsize_t),0_hsize_t],shape_part,stat)
      call require(stat==0,'SWBLI target hyperslab')
      call h5screate_simple_f(2,shape_part,memory,stat)
      call require(stat==0,'SWBLI target memory dataspace')
      call h5dread_f(dataset,H5T_NATIVE_DOUBLE,part,shape_part,stat,mem_space_id=memory,file_space_id=filespace)
      call require(stat==0.and.all(ieee_is_finite(part)),'read SWBLI target values')
      call h5sclose_f(memory,stat)
      call h5sclose_f(filespace,stat)
      call h5dclose_f(dataset,stat)
    end subroutine
  end subroutine

  function single_temperature_open_targets() result(targets)
    real(c_double) :: targets(3+mechanism_species)
    targets=[inlet_temperature,inlet_mass_flux,outlet_pressure,inlet_mass_fractions]
  end function

  subroutine read_single_temperature_initial()
    integer(hid_t) :: dataset,filespace,memspace,xfer
    integer(hsize_t) :: global(4),maximum(4),local(4),memory(4)
    integer :: err,digest(64),i,rank
    call h5io_init(trim(initial_source_path(3)),'read')
    call h5dopen_f(h5file_id,'mechanism_digest_ascii',dataset,err)
    call require(err==0,'initial HDF5 mechanism_digest_ascii')
    call h5dget_space_f(dataset,filespace,err)
    call require(err==0,'initial mechanism digest dataspace')
    call h5sget_simple_extent_ndims_f(filespace,rank,err)
    call require(err==0.and.rank==1,'initial mechanism digest must be a vector')
    call h5sget_simple_extent_dims_f(filespace,global(:1),maximum(:1),err)
    call require(err==1.and.global(1)==64,'initial mechanism digest must contain 64 ASCII values')
    call h5dread_f(dataset,H5T_NATIVE_INTEGER,digest,[64_hsize_t],err)
    call require(err==0,'read initial mechanism digest')
    call require(all(digest==[(iachar(mechanism_digest(i:i)),i=1,64)]),'initial mechanism digest does not match this build')
    call h5sclose_f(filespace,err)
    call require(err==0,'close initial mechanism digest dataspace')
    call h5dclose_f(dataset,err)
    call require(err==0,'close initial mechanism digest')
    call h5dopen_f(h5file_id,'q',dataset,err)
    call require(err==0,'initial HDF5 q dataset')
    call h5dget_space_f(dataset,filespace,err)
    call require(err==0,'initial q dataspace')
    call h5sget_simple_extent_ndims_f(filespace,rank,err)
    call require(err==0.and.rank==4,'initial q must be a four-dimensional tensor')
    call h5sget_simple_extent_dims_f(filespace,global,maximum,err)
    call require(err==4.and.all(global==[ia+1,ja+1,ka+1,numq]),'initial q dimensions do not match the mesh and mechanism')
    local=int([im+1,jm+1,km+1,numq],hsize_t)
    memory=int(shape(q),hsize_t)
    call h5sselect_hyperslab_f(filespace,H5S_SELECT_SET_F,int([ig0,jg0,kg0,0],hsize_t),local,err)
    call require(err==0,'initial q file selection')
    call h5screate_simple_f(4,memory,memspace,err)
    call require(err==0,'initial q memory dataspace')
    call h5sselect_hyperslab_f(memspace,H5S_SELECT_SET_F,int([hm,hm,hm,0],hsize_t),local,err)
    call require(err==0,'initial q memory selection')
    call h5pcreate_f(H5P_DATASET_XFER_F,xfer,err)
    call require(err==0,'initial q transfer property')
    call h5pset_dxpl_mpio_f(xfer,H5FD_MPIO_COLLECTIVE_F,err)
    call require(err==0,'initial q collective transfer')
    q=0._real_kind
    call h5dread_f(dataset,h5kind_to_type(real_kind,H5_REAL_KIND),q,memory,err, &
      mem_space_id=memspace,file_space_id=filespace,xfer_prp=xfer)
    call require(err==0,'read initial conserved state')
    call h5pclose_f(xfer,err)
    call require(err==0,'close initial q transfer')
    call h5sclose_f(memspace,err)
    call require(err==0,'close initial q memory dataspace')
    call h5sclose_f(filespace,err)
    call require(err==0,'close initial q file dataspace')
    call h5dclose_f(dataset,err)
    call require(err==0,'close initial q')
    call h5fclose_f(h5file_id,err)
    call require(err==0,'close initial flow file')
  end subroutine

  subroutine configure_single_temperature_spacing()
    real(real_kind) :: origin(3),spacing(3),max_spacing(3),lower(3),upper(3),expected(3),tolerance(3),extent(3)
    integer :: i,j,k,err
    logical :: valid
    call require(min(im,jm,km)>=hm,'each MPI subdomain must span the stencil halo')
    origin=x(0,0,0,1:3)
    lower=x(0,0,0,1:3)
    upper=x(im,jm,km,1:3)
    call MPI_Allreduce(MPI_IN_PLACE,lower,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,err)
    call require(err==MPI_SUCCESS,'grid origin reduction')
    call MPI_Allreduce(MPI_IN_PLACE,upper,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,err)
    call require(err==MPI_SUCCESS,'grid extent reduction')
    extent=upper-lower
    max_spacing=extent/real([ia,ja,ka],real_kind)
    call require(all(ieee_is_finite(max_spacing)).and.all(max_spacing>0._real_kind),'positive Cartesian grid spacing')
    spacing=max_spacing
    tolerance=128._real_kind*epsilon(1._real_kind)*max(abs(lower),abs(upper),extent)
    valid=all(abs(origin-(lower+spacing*real([ig0,jg0,kg0],real_kind)))<=tolerance)
    do k=0,km
    do j=0,jm
    do i=0,im
      expected=lower+spacing*real([i+ig0,j+jg0,k+kg0],real_kind)
      valid=valid.and.all(abs(x(i,j,k,1:3)-expected)<=tolerance)
    enddo
    enddo
    enddo
    call require(valid,'the current single-temperature operator requires an axis-aligned uniform Cartesian mesh')
    single_temperature_inverse_spacing=1._real_kind/spacing
    if(lio) write(*,'(a,3(1x,es16.8))') 'ASTR_SINGLE_TEMPERATURE spacing_m=',spacing
  end subroutine
end module
