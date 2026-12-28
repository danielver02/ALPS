! Exercise the production reader and configuration broadcast without loading a VDF.
program test_poly_basis
  use mpi
  use alps_var, only: iproc,nproc,ierror,proc0,unit_error,nspec,poly_basis_id,poly_order,poly_derivative_type
  use alps_io, only: alps_error_init,init_param,poly_read
  use alps_com, only: pass_instructions
  implicit none
  integer :: u,is
  character(32) :: filename

  call mpi_init(ierror)
  call mpi_comm_rank(MPI_COMM_WORLD,iproc,ierror)
  call mpi_comm_size(MPI_COMM_WORLD,nproc,ierror)
  proc0=iproc==0
  if(proc0) then
     call alps_error_init
     call init_param
     ! Probe recognition separately from production kernel availability.
     if(command_argument_count()==2) then
        call get_command_argument(2,filename)
        open(newunit=u,file=filename,status='old')
        do is=1,nspec-1
           call poly_read(is,u)
        enddo
        close(u)
     endif
     close(unit_error)
  endif
  call pass_instructions
  write(filename,'("rank",i0)') iproc
  open(newunit=u,file=filename,status='new')
  do is=1,nspec
     write(u,*) poly_basis_id(is),poly_order(is),poly_derivative_type(is)
  enddo
  close(u)
  call mpi_finalize(ierror)
end program
