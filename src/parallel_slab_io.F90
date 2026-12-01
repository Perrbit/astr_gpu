module parallel_slab_io
  use iso_fortran_env, only: int64,error_unit
  use astr_precision, only: real_kind,real_bytes
  use astr_precision_mpi, only: mpi_real_type
  use mpi
  use hdf5
  implicit none
  private
  public :: slab_layout,slab_open,slab_close,slab_batch,slab_assemble,slab_write,slab_any_failed
  public :: slab_tiles

  type :: slab_layout
    integer :: comm=MPI_COMM_NULL,file_comm=MPI_COMM_NULL,rank=0,ranks=0
    integer :: origin(3)=0,owned(3)=0,first(3)=0,shape(3)=0
    integer,allocatable :: x_intervals(:,:),counts(:),displs(:)
  end type

contains

  subroutine mpi_check(comm,status,action)
    integer,intent(in) :: comm,status
    character(*),intent(in) :: action
    integer :: ignored
    if(status==MPI_SUCCESS) return
    write(error_unit,'(a,a,a,i0)') 'parallel slab I/O: ',action,', MPI status ',status
    call MPI_Abort(comm,status,ignored)
    error stop 'parallel slab I/O MPI call'
  end subroutine

  subroutine slab_open(layout,file_comm,global_shape,origin,owned,valid)
    type(slab_layout),intent(out) :: layout
    integer,intent(in) :: file_comm,global_shape(3),origin(3),owned(3)
    logical,intent(out) :: valid
    integer :: z_comm,err,r,x_next,yz(2)

    ! Split twice so the color never depends on the product of global dimensions.
    call MPI_Comm_split(file_comm,origin(3),origin(2),z_comm,err)
    call mpi_check(file_comm,err,'z partition')
    call MPI_Comm_split(z_comm,origin(2),origin(1),layout%comm,err)
    call mpi_check(file_comm,err,'x group')
    call MPI_Comm_free(z_comm,err)
    call mpi_check(file_comm,err,'free z partition')
    layout%file_comm=file_comm
    layout%origin=origin; layout%owned=owned
    layout%first=[0,origin(2:3)]
    layout%shape=[global_shape(1),owned(2:3)]
    call MPI_Comm_rank(layout%comm,layout%rank,err)
    call mpi_check(file_comm,err,'x rank')
    call MPI_Comm_size(layout%comm,layout%ranks,err)
    call mpi_check(file_comm,err,'x group size')
    yz=owned(2:3)
    call MPI_Bcast(yz,2,MPI_INTEGER,0,layout%comm,err)
    call mpi_check(file_comm,err,'x group transverse extent')
    valid=all(yz==owned(2:3)).and.all(owned>0).and.all(origin>=0)
    valid=valid.and.all(int(origin,int64)+owned<=global_shape)
    ! A singleton has no MPI counts or partition lookup to store.
    if(layout%ranks==1) then
      valid=valid.and.origin(1)==0.and.owned(1)==global_shape(1)
      return
    endif
    allocate(layout%x_intervals(2,layout%ranks),layout%counts(layout%ranks),layout%displs(layout%ranks),stat=err)
    if(err/=0) call mpi_check(file_comm,MPI_ERR_NO_MEM,'x group metadata allocation')
    call MPI_Allgather([origin(1),owned(1)],2,MPI_INTEGER,layout%x_intervals,2,MPI_INTEGER,layout%comm,err)
    call mpi_check(file_comm,err,'x ownership intervals')
    x_next=0
    do r=1,layout%ranks
      if(layout%x_intervals(1,r)/=x_next.or.layout%x_intervals(2,r)<=0) then
        valid=.false.
        return
      endif
      if(int(x_next,int64)+layout%x_intervals(2,r)>global_shape(1)) then
        valid=.false.
        return
      endif
      x_next=x_next+layout%x_intervals(2,r)
    enddo
    valid=valid.and.x_next==global_shape(1)
  end subroutine

  subroutine slab_close(layout)
    type(slab_layout),intent(inout) :: layout
    integer :: err
    call MPI_Comm_free(layout%comm,err)
    call mpi_check(layout%file_comm,err,'free x group')
    if(allocated(layout%x_intervals)) deallocate(layout%x_intervals,layout%counts,layout%displs)
  end subroutine

  subroutine slab_tiles(layout,device_nodes,buffer_bytes,host_budget,packed_components,want_vector, &
                        block,local_nodes,receive_nodes,slab_words,fused,peak_bytes,valid)
    type(slab_layout),intent(in) :: layout
    integer(int64),intent(in) :: device_nodes,buffer_bytes,host_budget
    integer,intent(in) :: packed_components
    logical,intent(in) :: want_vector
    integer,intent(out) :: block(3),local_nodes,receive_nodes,slab_words
    logical,intent(out) :: fused,valid
    integer(int64),intent(out) :: peak_bytes
    integer(int64) :: metadata_bytes,words,root_words,limits(2),low(2),rows,root_row,root_width,points
    integer :: err,vector_width,assembly_words

    metadata_bytes=0
    if(layout%ranks>1) metadata_bytes=4_int64*layout%ranks*(storage_size(0)/8)
    words=min(buffer_bytes,host_budget-metadata_bytes)/real_bytes
    limits(1)=min(device_nodes,words/packed_components,int(huge(local_nodes)/packed_components,int64))
    limits(2)=limits(1)/layout%owned(1)
    call MPI_Allreduce(limits,low,2,MPI_INTEGER8,MPI_MIN,layout%comm,err)
    call mpi_check(layout%file_comm,err,'tile capacity')
    root_words=words
    call MPI_Bcast(root_words,1,MPI_INTEGER8,0,layout%comm,err)
    call mpi_check(layout%file_comm,err,'writer capacity')
    valid=low(1)>=1
    if(.not.valid) return

    root_width=layout%shape(1)
    if(layout%ranks>1) root_width=layout%x_intervals(2,1)
    vector_width=merge(3,1,want_vector)
    do
      assembly_words=merge(1,0,layout%ranks>1)+merge(vector_width,0,layout%ranks>1.or.vector_width==3)
      root_row=root_width*packed_components+int(layout%shape(1),int64)*assembly_words
      rows=min(low(2),root_words/root_row, &
        int(huge(local_nodes),int64)/(int(layout%shape(1),int64)*max(1,vector_width)))
      if(rows>0.or.vector_width==1) exit
      vector_width=1
    enddo

    if(rows>0) then
      block(1)=layout%shape(1)
      block(2)=int(min(int(layout%shape(2),int64),rows))
      block(3)=int(min(int(layout%shape(3),int64),rows/block(2)))
    else
      ! Splitting a row down to one owned point needs no assembly workspace.
      block=[int(max(1_int64,min(int(layout%shape(1),int64),low(1),root_words/(packed_components+assembly_words)))),1,1]
    endif

    local_nodes=min(block(1),layout%owned(1))*block(2)*block(3)
    points=product(int(block,int64))
    fused=vector_width==3
    receive_nodes=0; slab_words=0
    if(layout%rank==0) then
      if(layout%ranks>1.and.block(1)>1) receive_nodes=int(points)
      if(receive_nodes>0.or.fused) slab_words=int(points*vector_width)
    endif
    peak_bytes=metadata_bytes+(int(local_nodes,int64)*packed_components+receive_nodes+slab_words)*real_bytes
    valid=peak_bytes<=host_budget.and.peak_bytes-metadata_bytes<=buffer_bytes.and.local_nodes<=device_nodes
  end subroutine

  subroutine slab_batch(layout,first,extent,local_start,local_extent,writer,assembled)
    type(slab_layout),intent(inout) :: layout
    integer,intent(in) :: first(3),extent(3)
    integer,intent(out) :: local_start(3),local_extent(3),writer
    logical,intent(out) :: assembled
    integer :: r,lo,hi,next,contributors,rows
    local_start=max(0,first-layout%origin)
    local_extent=extent
    if(layout%ranks==1) then
      writer=0
      assembled=.false.
      return
    endif
    rows=extent(2)*extent(3)
    next=0; contributors=0; writer=0
    do r=1,layout%ranks
      lo=max(first(1),layout%x_intervals(1,r))
      hi=min(first(1)+extent(1),sum(layout%x_intervals(:,r)))
      layout%counts(r)=max(0,hi-lo)*rows
      layout%displs(r)=next
      next=next+layout%counts(r)
      if(hi>lo) then
        contributors=contributors+1
        writer=r-1
      endif
      if(r-1==layout%rank) local_extent(1)=max(0,hi-lo)
    enddo
    ! A tile wholly owned by one rank needs neither a copy nor a gather.
    assembled=contributors>1
    if(assembled) writer=0
  end subroutine

  subroutine slab_assemble(layout,first,extent,data,gathered,slab,component,stride)
    type(slab_layout),intent(in) :: layout
    integer,intent(in) :: first(3),extent(3),component,stride
    real(real_kind),contiguous,intent(in) :: data(:)
    real(real_kind),intent(inout) :: gathered(:),slab(:)
    integer :: err,r,k,rows,width,source,dest
    rows=extent(2)*extent(3)
    call MPI_Gatherv(data,size(data),mpi_real_type,gathered,layout%counts,layout%displs,mpi_real_type,0,layout%comm,err)
    call mpi_check(layout%file_comm,err,'gather x segments')
    if(layout%rank/=0) return
    do r=1,layout%ranks
      if(layout%counts(r)==0) cycle
      width=layout%counts(r)/rows
      do k=0,rows-1
        source=layout%displs(r)+k*width
        dest=(max(first(1),layout%x_intervals(1,r))-first(1)+k*extent(1))*stride+component
        slab(dest:dest+(width-1)*stride:stride)=gathered(source+1:source+width)
      enddo
    enddo
  end subroutine

  subroutine slab_write(set,space,native,xfer,first,extent,component,data,status)
    integer(hid_t),intent(in) :: set,space,native,xfer
    integer,intent(in) :: first(3),extent(3),component
    real(real_kind),contiguous,intent(in) :: data(:)
    integer,intent(out) :: status
    integer :: shift,close_status
    integer(hid_t) :: mem
    integer(hsize_t) :: dims(1),offsets(4),counts(4)
    ! Zero denotes a scalar dataset; a negative value is the full vector width.
    shift=merge(1,0,component/=0)
    offsets(1)=max(0,component-1); counts(1)=max(1,-component)
    offsets(shift+1:shift+3)=int(first,hsize_t)
    counts(shift+1:shift+3)=int(extent,hsize_t)
    call h5sselect_hyperslab_f(space,H5S_SELECT_SET_F,offsets(:shift+3),counts(:shift+3),status)
    if(status/=0) return
    dims=size(data,kind=hsize_t)
    call h5screate_simple_f(1,dims,mem,status)
    if(status/=0) return
    call h5dwrite_f(set,native,data,dims,status,mem_space_id=mem,file_space_id=space,xfer_prp=xfer)
    call h5sclose_f(mem,close_status)
    if(status==0) status=close_status
  end subroutine

  logical function slab_any_failed(layout,failed) result(any_failed)
    type(slab_layout),intent(in) :: layout
    logical,intent(in) :: failed
    integer :: err
    call MPI_Allreduce(failed,any_failed,1,MPI_LOGICAL,MPI_LOR,layout%comm,err)
    call mpi_check(layout%file_comm,err,'check x group write status')
  end function

end module
