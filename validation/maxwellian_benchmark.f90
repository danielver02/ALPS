! Supply the numeric family ID and degree as driver arguments.
program maxwellian_benchmark
  use alps_analyt
  use alps_var, only: POLY_HERMITE_MAXWELLIAN
  implicit none
  type(cheb_model) :: model
  integer :: i,j,status,basis,degree
  integer, parameter :: fits=30,queries=2000
  double precision :: u(101),f(101),t0,t1,t2,t3
  double complex :: z,v,d
  character(16) :: arg
  call get_command_argument(1,arg)
  read(arg,*) basis
  call get_command_argument(2,arg)
  read(arg,*) degree
  u=[(-1.d0+i/50.d0,i=0,100)]
  f=exp(-u*u)
  do j=0,5
     call cpu_time(t0)
     do i=1,fits
        if(basis==POLY_HERMITE_MAXWELLIAN) then
           call cheb_fit(u,f,degree,model,status,basis=basis,p_center=0.d0,p_scale=1.d0)
        else
           call cheb_fit(u,f,degree,model,status,basis=basis)
        endif
        if(status/=0) error stop 'fit'
     enddo
     call cpu_time(t1)
     do i=1,queries
        z=cmplx(-.5d0+dble(i)/queries,.02d0,8)
        call cheb_evaluate(model,z,v,status)
        if(status/=0) error stop 'value'
     enddo
     call cpu_time(t2)
     do i=1,queries
        z=cmplx(-.5d0+dble(i)/queries,.02d0,8)
        call cheb_evaluate(model,z,v,status,d)
        if(status/=0) error stop 'derivative'
     enddo
     call cpu_time(t3)
     if(j>0) write(*,'(*(g0,:,","))') basis,degree,j,1.d6*(t1-t0)/fits,1.d6*(t2-t1)/queries,1.d6*(t3-t2)/queries
  enddo
end program
