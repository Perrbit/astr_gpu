program checkpoint_state_probe
  use iso_fortran_env, only: int64
  use astr_precision, only: real_kind,real_bytes,real_to_word
  use mpi
  use checkpoint_state_io
  use insitu_velocity_statistics
  use checkpoint_probe_mpi_counts, only: allreduce_calls
  implicit none
  integer :: err,rank,np,axis,ncomp,halo,origin(3),cells(3),owned(3),i,j,k,m,bad,total_bad
  integer, parameter :: global_shape(3)=[9,7,5]
  integer(int64), parameter :: budget=2_int64*1024*1024
  real(real_kind), allocatable :: q(:,:,:,:)
  real(real_kind), allocatable :: carry(:,:,:,:)
  real(real_kind) :: expected
  character(1024) :: path,arg,mode
  logical :: writing,exact,is_owned,cache,lean
  integer(int64) :: write_buffer_bytes
  type(checkpoint_state_identity) :: identity
  call MPI_Init(err)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,err)
  call MPI_Comm_size(MPI_COMM_WORLD,np,err)
  call get_command_argument(1,path)
  call get_command_argument(2,mode)
  call get_command_argument(3,arg)
  read(arg,*) axis
  call get_command_argument(4,arg)
  read(arg,*) ncomp
  call get_command_argument(5,arg)
  read(arg,*) halo
  write_buffer_bytes=0
  call get_command_argument(6,arg)
  if(len_trim(arg)>0) read(arg,*) write_buffer_bytes
  if(trim(mode)=='context_reject'.or.trim(mode)=='context_clear') then
    call checkpoint_state_context('test-batch','test-last-complete')
    if(trim(mode)=='context_clear') call checkpoint_state_context('','')
    call checkpoint_state_require(rank/=np-1,MPI_COMM_WORLD,'injected single-rank failure')
  endif
  if(index(trim(mode),'inherited_')==1) then
    call inherited_roundtrip()
    call MPI_Finalize(err)
    stop
  endif
  if ((np/=1.and.np/=2.and.np/=4).or.axis<0.or.axis>3.or.(axis==0.and.np/=4).or. &
      (ncomp/=5.and.ncomp/=11.and.ncomp/=34).or.halo<0.or.halo>1) &
    call MPI_Abort(MPI_COMM_WORLD,2,err)
  writing=trim(mode)=='write'.or.trim(mode)=='cache_write'.or.trim(mode)=='air5_write'.or.trim(mode)=='lean_write'
  cache=index(trim(mode),'cache_')==1
  lean=index(trim(mode),'lean_')==1
  if (cache.and.ncomp/=11) call MPI_Abort(MPI_COMM_WORLD,2,err)
  if(lean.and.(ncomp/=5.or.halo/=0)) call MPI_Abort(MPI_COMM_WORLD,2,err)
  exact=writing.or.(trim(mode)/='repartition'.and..not.lean)
  origin=0
  cells=global_shape-1
  if(axis==0) then
    cells(1)=4
    cells(2)=merge(2,4,rank/2==0)
    origin=[4*mod(rank,2),2*(rank/2),0]
  else
    cells(axis)=cells(axis)/np
    origin(axis)=rank*cells(axis)
  endif
  owned=cells
  where (origin+cells==global_shape-1) owned=owned+1
  ! Account for q plus worst-case extras and metadata, not just HDF5 payload.
  if (3_int64*real_bytes*product(int(cells+2*halo+1,int64))*ncomp+4096>budget) &
    call MPI_Abort(MPI_COMM_WORLD,3,err)
  allocate(q(cells(1)+2*halo+1,cells(2)+2*halo+1,cells(3)+2*halo+1,ncomp))
  if(index(trim(mode),'statistics_')==1) then
    call statistics_roundtrip()
    call MPI_Finalize(err)
    stop
  endif
  if(ncomp==34.and.index(trim(mode),'air5_')/=1) call MPI_Abort(MPI_COMM_WORLD,2,err)
  q=-huge(1.0_real_kind)
  identity=checkpoint_state_identity(2147483650_int64,0.375_real_kind,0.125_real_kind,0.0625_real_kind)
  if (writing) then
    do m=1,ncomp
      do k=1,size(q,3)
        do j=1,size(q,2)
          do i=1,size(q,1)
            q(i,j,k,m)=value(i,j,k,m,.true.)
          enddo
        enddo
      enddo
    enddo
  else
    identity=checkpoint_state_identity()
  endif
  if(index(trim(mode),'air5_')==1) then
    if(ncomp/=34) call MPI_Abort(MPI_COMM_WORLD,2,err)
    allocate(carry(cells(1)+1,cells(2)+1,cells(3)+1,11))
    carry=-huge(1.0_real_kind)
    if(writing) carry=q(halo+1:halo+cells(1)+1,halo+1:halo+cells(2)+1,halo+1:halo+cells(3)+1,12:22)
    call checkpoint_air5_state(trim(path),writing,global_shape,origin,cells,halo, &
      q(:,:,:,1:11),carry,trim(mode)/='air5_compensation_off',q(:,:,:,23),q(:,:,:,24:26), &
      q(:,:,:,27),q(:,:,:,28),q(:,:,:,29),q(:,:,:,30:34),identity,budget,MPI_COMM_WORLD, &
      write_buffer_bytes=write_buffer_bytes)
    q(:,:,:,12:22)=0.0_real_kind
    q(halo+1:halo+cells(1)+1,halo+1:halo+cells(2)+1,halo+1:halo+cells(3)+1,12:22)=carry
  else if (cache) then
    call checkpoint_perfect_gas_state(trim(path),writing,global_shape,origin,cells,halo, &
      q(:,:,:,1:5),q(:,:,:,6),q(:,:,:,7:9),q(:,:,:,10),q(:,:,:,11), &
      identity,budget,MPI_COMM_WORLD,write_buffer_bytes=write_buffer_bytes)
  else if(lean) then
    call checkpoint_state_transfer(trim(path),writing,.false.,global_shape,origin,cells,halo,q,identity, &
      2_int64*np*64+real_bytes,MPI_COMM_WORLD,role=11,physical_only=.true.,write_buffer_bytes=write_buffer_bytes)
  else
    call checkpoint_state_transfer(trim(path),writing,exact,global_shape,origin,cells,halo,q,identity, &
                                   budget,MPI_COMM_WORLD)
  endif
  bad=0
  if (identity%step/=2147483650_int64.or.identity%time/=0.375_real_kind.or. &
      identity%dt_used/=0.125_real_kind.or.identity%dt_next/=0.0625_real_kind) bad=bad+1
  do m=1,ncomp
    do k=1,size(q,3)
      do j=1,size(q,2)
        do i=1,size(q,1)
          expected=value(i,j,k,m,exact)
          if(index(trim(mode),'air5_')==1.and.m>=12.and.m<=22.and. &
            (any([i,j,k]<halo+1).or.any([i,j,k]>halo+cells+1))) expected=0.0_real_kind
          if (real_to_word(q(i,j,k,m))/=real_to_word(expected)) bad=bad+1
        enddo
      enddo
    enddo
  enddo
  call MPI_Allreduce(bad,total_bad,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,err)
  if (total_bad/=0) then
    if (rank==0) print *, 'MISMATCHES ',total_bad
    call MPI_Abort(MPI_COMM_WORLD,4,err)
  endif
  if (rank==0) print *, 'PASS ',trim(mode),' NP=',np,' components=',ncomp,' halo=',halo
  if (rank==0) print *, 'CHECKPOINT_ALLREDUCE_CALLS ',allreduce_calls
  call MPI_Finalize(err)
contains
  subroutine inherited_roundtrip()
    integer(int64) :: metadata(12),header(13)
    real(real_kind),allocatable :: values(:,:,:,:)
    type(checkpoint_state_identity) :: saved
    allocate(values(9,7,5,17))
    metadata=[2_int64,8_int64,6_int64,4_int64,1_int64,1_int64,1_int64, &
      5_int64,1_int64,4_int64,0_int64,17_int64]
    saved=checkpoint_state_identity(5_int64,0.5_real_kind,0.1_real_kind,0.1_real_kind)
    if(trim(mode)=='inherited_write') then
      if(rank==0) then
        values=1.0_real_kind
        call checkpoint_state_transfer(trim(path),.true.,.true.,global_shape,[0,0,0],global_shape-1, &
          0,values,saved,budget,MPI_COMM_SELF,role=5,metadata=metadata)
        values=2.0_real_kind
        call checkpoint_state_transfer(trim(path),.true.,.true.,global_shape,[0,0,0],global_shape-1, &
          0,values,saved,budget,MPI_COMM_SELF,role=5,metadata=metadata,group_name='inherited')
      endif
      call MPI_Barrier(MPI_COMM_WORLD,err)
    else
      call checkpoint_state_header(trim(path),header,metadata,MPI_COMM_SELF)
      call checkpoint_state_require(header(13)==5.and.header(9)==5.and.metadata(8)==5, &
        MPI_COMM_WORLD,'inherited probe header')
      values=0.0_real_kind
      call checkpoint_state_transfer(trim(path),.false.,.true.,global_shape,[0,0,0],global_shape-1, &
        0,values,saved,budget,MPI_COMM_SELF,role=5,metadata=metadata)
      call checkpoint_state_require(all(values==1.0_real_kind),MPI_COMM_WORLD,'root payload was overwritten')
      call checkpoint_state_transfer(trim(path),.false.,.true.,global_shape,[0,0,0],global_shape-1, &
        0,values,saved,budget,MPI_COMM_SELF,role=5,metadata=metadata,group_name='inherited')
      call checkpoint_state_require(all(values==2.0_real_kind),MPI_COMM_WORLD,'inherited payload mismatch')
    endif
    if(rank==0) print *, 'PASS inherited group'
  end subroutine

  subroutine statistics_roundtrip()
    type(velocity_statistics) :: original,recovered
    real(real_kind) :: values(34),saved(34),continued(34),t
    integer :: role
    integer(int64) :: metadata(4),expected_metadata(4)
    logical :: ok
    if(ncomp/=34) call MPI_Abort(MPI_COMM_WORLD,2,err)
    writing=trim(mode)=='statistics_write'
    if(writing) then
      do k=1,size(q,3)
        do j=1,size(q,2)
          do i=1,size(q,1)
            call seed_statistics(original)
            call pack_velocity_state(original,values,ok)
            call checkpoint_state_require(ok,MPI_COMM_WORLD,'pack synthetic statistics')
            q(i,j,k,:)=values
          enddo
        enddo
      enddo
    endif
    identity=checkpoint_state_identity(1_int64,1.0_real_kind,1.0_real_kind,1.0_real_kind)
    role=3
    expected_metadata=[1_int64,real_to_word(-0.0_real_kind),real_to_word(0.5_real_kind),2147483650_int64]
    metadata=expected_metadata
    if(.not.writing) metadata=0
    if(trim(mode)=='statistics_wrong_role') role=1
    call checkpoint_state_transfer(trim(path),writing,.true.,global_shape,origin,cells,halo, &
      q,identity,budget,MPI_COMM_WORLD,role=role,metadata=metadata)
    bad=0
    if(any(metadata/=expected_metadata)) bad=bad+1
    do k=1,size(q,3)
      do j=1,size(q,2)
        do i=1,size(q,1)
          call seed_statistics(original)
          call pack_velocity_state(original,values,ok)
          if(.not.ok) bad=bad+1
          saved=q(i,j,k,:)
          if(any(real_to_word(saved)/=real_to_word(values))) bad=bad+1
          call unpack_velocity_state(saved,recovered,1.0_real_kind,0.0_real_kind,3.0_real_kind,ok)
          if(.not.ok) bad=bad+1
          t=real(i+j+k+rank,real_kind)/8
          call push_velocity_sample(original,2.0_real_kind,2.0_real_kind+t,[t,-t,2*t],ok)
          if(.not.ok) bad=bad+1
          call push_velocity_sample(recovered,2.0_real_kind,2.0_real_kind+t,[t,-t,2*t],ok)
          if(.not.ok) bad=bad+1
          call pack_velocity_state(original,continued,ok)
          if(.not.ok) bad=bad+1
          call pack_velocity_state(recovered,values,ok)
          if(.not.ok) bad=bad+1
          if(any(real_to_word(continued)/=real_to_word(values))) bad=bad+1
        enddo
      enddo
    enddo
    call MPI_Allreduce(bad,total_bad,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,err)
    call checkpoint_state_require(total_bad==0,MPI_COMM_WORLD,'statistics exact continuation')
    if(rank==0) print *, 'PASS statistics storage/continuation NP=',np
  end subroutine

  subroutine seed_statistics(state)
    type(velocity_statistics),intent(out) :: state
    real(real_kind) :: v
    logical :: ok
    v=real(i+2*j+3*k+rank,real_kind)/8
    call configure_velocity_statistics(state,0.0_real_kind,3.0_real_kind,ok)
    if(.not.ok) error stop 'configure synthetic statistics'
    call push_velocity_sample(state,0.0_real_kind,1.0_real_kind+v,[-0.0_real_kind,v,-v],ok)
    if(.not.ok) error stop 'initial synthetic statistics'
    call push_velocity_sample(state,1.0_real_kind,2.0_real_kind+v,[v,-v,2*v],ok)
    if(.not.ok) error stop 'second synthetic statistics'
  end subroutine

  real(real_kind) function value(i,j,k,m,original) result(v)
    integer,intent(in) :: i,j,k,m
    logical,intent(in) :: original
    integer :: xyz(3)
    xyz=[i,j,k]-halo-1
    is_owned=all(xyz>=0).and.all(xyz<owned)
    if (original.and..not.is_owned) then
      v=-real(1000000*rank+100000*m+10000*k+100*j+i,real_kind)/8
      if(m==1.and.i==1.and.j==1.and.k==1) v=-0.0_real_kind
    else if (.not.original.and.(any(xyz<0).or.any(xyz>cells))) then
      v=-huge(1.0_real_kind)
    else
      xyz=xyz+origin
      v=real(10000*m+1000*xyz(3)+100*xyz(2)+xyz(1),real_kind)/8
      if (m==1.and.all(xyz==0)) v=-0.0_real_kind
    endif
  end function
end program
