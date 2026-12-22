! Coordinate-only checkpoint: no equilibrium preparation or determinant evaluations.
program observe_plane
  use alps_var, only: proc0,iproc,nproc,ierror,unit_error
  use alps_io, only: alps_error_init,init_param
  use alps_nyquist_driver, only: nyq_scan_coordinates
  use mpi
  implicit none
  real(8), allocatable :: z(:,:)
  integer, allocatable :: segments(:),indices(:,:)
  integer :: j
  call MPI_Init(ierror)
  call MPI_Comm_rank(MPI_COMM_WORLD,iproc,ierror)
  call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierror)
  proc0=iproc==0
  if(proc0) then
    call alps_error_init
    call init_param
    call nyq_scan_coordinates(.true.,z,segments,indices)
    do j=1,size(segments)
      write(*,'(a,2(1x,i0),2(1x,es25.16e3))') 'B2_COORD',indices(:,j),z(:,j)
    enddo
    close(unit_error)
  endif
  call MPI_Finalize(ierror)
end program
