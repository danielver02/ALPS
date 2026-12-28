! Stream protocol used by check_cross_basis.py. One model record followed by query records.
program cross_basis
  use alps_var, only: POLY_CHEBYSHEV,POLY_LEGENDRE,POLY_HERMITE
  use alps_analyt
  use, intrinsic :: ieee_arithmetic
  implicit none
  type(cheb_model) :: model
  integer :: family,target,degree,n,nq,i,ios,status,vs,ds
  real(8), allocatable :: x(:),f(:)
  complex(8) :: z,p,v,d
  real(8) :: re,im

  call status_tests
  do
     read(*,*,iostat=ios) family,target,degree,n,nq
     if(ios<0) exit
     if(ios/=0) error stop 'invalid case'
     allocate(x(n),f(n))
     read(*,*) x
     read(*,*) f
     call cheb_fit(x,f,degree,model,status,representation=target,basis=family)
     write(*,*) model%basis,model%representation,status,degree,model%effective_degree,model%initial_rank,model%rank, &
          model%fit_attempts,model%retained_sample_count,model%lower_tail_zeros,model%upper_tail_zeros, &
          model%center,model%scale,model%singular_value_max,model%singular_value_min,model%residual_norm, &
          model%relative_residual,model%rms_residual
     do i=1,nq
        read(*,*) re,im
        z=cmplx(re,im,kind(1.d0))
        call cheb_evaluate_polynomial(model,z,p,status)
        call cheb_evaluate(model,z,v,status,d,vs,ds)
        write(*,*) status,vs,ds,real(p),aimag(p),real(v),aimag(v),real(d),aimag(d)
     enddo
     deallocate(x,f)
  enddo
contains
  subroutine status_tests
    real(8) :: nan
    integer :: b
    nan=ieee_value(0.d0,ieee_quiet_nan)
    do b=POLY_LEGENDRE,POLY_HERMITE
       call cheb_from_coefficients([0.d0,1.d0],1,0.d0,1.d0,CHEB_DIRECT,model,status,b)
       call cheb_evaluate(model,nan,v%re,status)
       if(status/=CHEB_INVALID_COORDINATES) error stop 'NaN'
       call cheb_evaluate(model,huge(1.d0),v%re,status)
       if(status/=CHEB_EVALUATION_FAILURE) error stop 'range'
       call cheb_from_coefficients([merge(300.d0*sqrt(2.d0),300.d0,b==POLY_LEGENDRE),1.d20],1,0.d0,1.d0,CHEB_LOG10,model,status,b)
       call cheb_evaluate(model,(0.d0,0.d0),v,status,d,vs,ds)
       if(vs/=CHEB_SUCCESS.or.ds==CHEB_SUCCESS.or.status/=CHEB_LOG_DERIVATIVE_FAILURE) error stop 'derivative'
       call cheb_evaluate(model,(1.d0,0.d0),v,status)
       if(status/=CHEB_LOG_OVERFLOW) error stop 'overflow'
       call cheb_evaluate(model,(-1.d0,0.d0),v,status)
       if(status/=CHEB_LOG_UNDERFLOW) error stop 'underflow'
    enddo
    call cheb_from_coefficients([1.d0,1.d0],1,0.d0,1.d-300,CHEB_DIRECT,model,status,POLY_HERMITE)
    call cheb_evaluate(model,(0.d0,0.d0),v,status,d,vs,ds)
    if(status/=0.or.abs(d*1.d-300-sqrt(2.d0))>1.d-14) error stop "scale"
    call cheb_fit([-huge(1.d0),huge(1.d0)],[1.d0,1.d0],0,model,status,basis=POLY_HERMITE)
    if(status/=CHEB_INVALID_NORMALIZATION) error stop "unrepresentable scale"
  end subroutine
end program
