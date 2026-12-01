program parallel_slab_io_probe
  use astr_precision, only: real_kind
  use mpi
  use hdf5
  use parallel_slab_io
  implicit none
  integer,parameter :: global_shape(3)=[9,7,5], x_starts(3)=[0,2,5], x_widths(3)=[2,3,4]
  type(slab_layout) :: layout
  logical :: valid,assembled,failed
  integer :: err,rank,ranks,px,py,i,j,k,c,n,ry,rx,writer,start(3),extent(3),local_start(3),local_extent(3)
  integer :: origin(3),owned(3),ignored
  integer(hid_t) :: access,file,set,space,xfer,native
  integer(hsize_t) :: dims(4)
  real(real_kind) :: data(8),received(8),slab(24),observed(3,9,7,5)
  character(1024) :: path

  call MPI_Init(err)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,err)
  call MPI_Comm_size(MPI_COMM_WORLD,ranks,err)
  call check(ranks==6)
  px=mod(ranks-1-rank,3); py=(ranks-1-rank)/3
  origin=[x_starts(px+1),2*py,0]
  owned=[x_widths(px+1),merge(2,5,py==0),5]
  call slab_open(layout,MPI_COMM_WORLD,global_shape,origin,owned,valid)
  call check(valid.and.layout%rank==px.and.layout%ranks==3)
  call get_command_argument(1,path)
  call check(len_trim(path)>0)
  call h5open_f(err)
  call check(err==0)
  call h5pcreate_f(H5P_FILE_ACCESS_F,access,err)
  call check(err==0)
  call h5pset_fapl_mpio_f(access,MPI_COMM_WORLD,MPI_INFO_NULL,err)
  call check(err==0)
  call h5fcreate_f(trim(path),H5F_ACC_EXCL_F,file,err,access_prp=access)
  call check(err==0)
  call h5pclose_f(access,err)
  call check(err==0)
  dims=[3,global_shape]
  call h5screate_simple_f(4,dims,space,err)
  call check(err==0)
  native=h5kind_to_type(real_kind,H5_REAL_KIND)
  call h5dcreate_f(file,'velocity',native,space,set,err)
  call check(err==0)
  call h5pcreate_f(H5P_DATASET_XFER_F,xfer,err)
  call check(err==0)
  call h5pset_dxpl_mpio_f(xfer,H5FD_MPIO_INDEPENDENT_F,err)
  call check(err==0)
  do k=0,global_shape(3)-1
    do ry=0,owned(2)-1,2
      do rx=0,global_shape(1)-1,4
        start=[rx,origin(2)+ry,k]
        extent=[min(4,global_shape(1)-rx),min(2,owned(2)-ry),1]
        call slab_batch(layout,start,extent,local_start,local_extent,writer,assembled)
        do c=1,3
          n=0
          do j=0,local_extent(2)-1
            do i=0,local_extent(1)-1
              n=n+1
              data(n)=encoded(c,origin+local_start+[i,j,0])
            enddo
          enddo
          if(assembled) then
            call slab_assemble(layout,start,extent,data(:n),received,slab,c,3)
          elseif(layout%rank==writer) then
            slab(c:3*n:3)=data(:n)
          endif
        enddo
        err=0
        if(layout%rank==writer) call slab_write(set,space,native,xfer,start,extent,-3,slab(:3*product(extent)),err)
        failed=slab_any_failed(layout,err/=0)
        call check(.not.failed)
      enddo
    enddo
  enddo
  call slab_close(layout)
  call h5pclose_f(xfer,err)
  call check(err==0)
  call h5dclose_f(set,err)
  call check(err==0)
  call h5sclose_f(space,err)
  call check(err==0)
  call h5fclose_f(file,err)
  call check(err==0)
  call MPI_Barrier(MPI_COMM_WORLD,err)
  if(rank==0) then
    call h5fopen_f(trim(path),H5F_ACC_RDONLY_F,file,err)
    call check(err==0)
    call h5dopen_f(file,'velocity',set,err)
    call check(err==0)
    call h5dread_f(set,native,observed,dims,err)
    call check(err==0)
    do k=0,global_shape(3)-1
      do j=0,global_shape(2)-1
        do i=0,global_shape(1)-1
          do c=1,3
            call check(observed(c,i+1,j+1,k+1)==encoded(c,[i,j,k]))
          enddo
        enddo
      enddo
    enddo
    call h5dclose_f(set,err)
    call check(err==0)
    call h5fclose_f(file,err)
    call check(err==0)
    print *, 'PIO slabs: all 945 values match global indices and owning ranks'
  endif
  call MPI_Finalize(err)
contains
  subroutine check(ok)
    logical,intent(in) :: ok
    if(ok) return
    call MPI_Abort(MPI_COMM_WORLD,1,ignored)
    error stop 'PIO slab probe'
  end subroutine

  real(real_kind) function encoded(component,xyz) result(value)
    integer,intent(in) :: component,xyz(3)
    integer :: owner
    owner=maxloc(x_starts,dim=1,mask=x_starts<=xyz(1))-1
    owner=5-owner-3*merge(1,0,xyz(2)>=2)
    value=real(1000*component+100*xyz(3)+10*xyz(2)+xyz(1),real_kind)+real(owner,real_kind)/8
  end function
end program
