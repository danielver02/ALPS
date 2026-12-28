! Validation-only calls inserted after startup_report and refine_guess in a temporary main.
subroutine observe_response
  use mpi
  use alps_var
  use alps_analyt
  use alps_fns, only: disp
  use iso_fortran_env, only: int64
  implicit none
  integer :: a,b,c,d,e,f,j,s,g,status,file
  integer(int64) :: before,after,total,bytes
  double complex :: om,det,v,dv,z
  double precision, parameter :: damping(4)=[1.d-4,0.d0,-1.d-5,-2.d-3]
  type(cheb_model) :: model
  type(nr_cheb_row_info) :: nr_info
  type(rel_cheb_row_info) :: rel

  if(proc0) then
     open(newunit=file,file='rows.csv',status='new')
     write(file,'(a)') 'species,row,basis,target,degree,effective,initial_rank,rank,attempts,retained,fit_status,'// &
          'center,scale,smin,smax,residual,zr,zi,fr,fi,dr,di,status'
     do s=1,nspec
        if(ACmethod(s)/=2.or.usebm(s)) cycle
        do g=0,merge(ngamma,nperp,relativistic(s))
           if(relativistic(s)) then
              call get_rel_cheb_row(count(relativistic(:s)),g,model,rel,status)
           else
              call get_nr_cheb_row(s,g,model,nr_info,status)
           endif
           ! Use the same physical query across the three families.
           a=min(model%requested_degree,model%retained_sample_count-1)
           z=model%center+model%scale*(.1d0,-.02d0)
           if(model%basis==POLY_HERMITE.and..not.model%degenerate_interval) &
                z=model%center+model%scale*min(6.d0,.6d0*sqrt(2.d0*a+1.d0))*(.1d0,-.02d0)
           call cheb_evaluate(model,z,v,status,dv)
           write(file,'(*(g0,:,","))') s,g,model%basis,model%representation,model%requested_degree,model%effective_degree, &
                model%initial_rank,model%rank,model%fit_attempts,model%retained_sample_count,model%fit_status, &
                model%center,model%scale,model%singular_value_min,model%singular_value_max,model%residual_norm, &
                real(z),aimag(z),real(v),aimag(v),real(dv),aimag(dv),status
        enddo
     enddo
     close(file)
     open(newunit=file,file='response.dat',status='new')
  endif
  do j=1,size(damping)
     om=cmplx(merge(.04d0,.03d0,any(relativistic)),damping(j),kind(1.d0))
     call nr_cheb_collection_info(a,b,c,d,e,f)
     call rel_cheb_collection_info(a,b,c,bytes,d,before)
     det=disp(om)
     call rel_cheb_collection_info(a,b,c,bytes,d,after)
     call nr_cheb_collection_info(a,b,c,d,f,s)
     after=after-before+f-e
     call mpi_reduce(after,total,1,MPI_INTEGER8,MPI_SUM,0,MPI_COMM_WORLD,ierror)
     if(proc0) write(file,'(*(es26.17e3,1x))') om,dble(total),det,chi0,chi0_low
  enddo
  if(proc0) close(file)
end subroutine

subroutine observe_roots
  use alps_var, only: proc0,nroots,wroots
  implicit none
  integer :: file
  if(.not.proc0) return
  open(newunit=file,file='roots.dat',status='new')
  write(file,'(*(es26.17e3,1x))') wroots(:nroots)
  close(file)
end subroutine
