subroutine single_temperature_metadata_probe(counts, digest) bind(C)
  use, intrinsic :: iso_c_binding, only: c_int,c_char
  use single_temperature_mechanism_data, only: num_species,num_conserved,num_reactions,num_active,mechanism_digest
  implicit none
  integer(c_int), intent(out) :: counts(4)
  character(kind=c_char), intent(out) :: digest(64)
  integer :: i
  counts=[num_species,num_conserved,num_reactions,num_active]
  do i=1,len(mechanism_digest)
    digest(i)=mechanism_digest(i:i)
  enddo
end subroutine
