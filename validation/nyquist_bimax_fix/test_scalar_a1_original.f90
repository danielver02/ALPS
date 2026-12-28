program test_scalar_a1
  use ALPS_nyquist
  implicit none
  type(nyq_path) :: path
  type(nyq_options) :: opts
  type(nyq_result) :: result
  integer :: mode,code
  integer, parameter :: expect(6)=[1,2,-1,1,0,1]
  call nyq_rectangle(-10._nyq_dp,10._nyq_dp,1.e-4_nyq_dp,0.1_nyq_dp,path,code)
  if (code/=nyq_ok) stop 2
  do mode=1,6
    call nyq_evaluate(evaluator,path,opts,result)
    write(*,'(a,i0,a,i0,a,l1,a,i0,a,i0,a,i0)') 'case=',mode,' status=',result%status, &
       ' accepted=',result%integer_accepted,' winding=',result%winding, &
       ' requests=',result%evaluations,' passes=',result%passes
    if (result%status/=nyq_ok.or..not.result%integer_accepted.or.result%winding/=expect(mode)) stop 3
  enddo
contains
  subroutine evaluator(z,f,status)
    complex(nyq_dp), intent(in) :: z
    complex(nyq_dp), intent(out) :: f
    integer, intent(out) :: status
    complex(nyq_dp) :: a,b,c
    status=0
    a=cmplx(-0.068_nyq_dp,0.0021_nyq_dp,nyq_dp)
    b=cmplx(-0.068_nyq_dp,-0.0019_nyq_dp,nyq_dp)
    c=cmplx(0._nyq_dp,0.05_nyq_dp,nyq_dp)
    select case(mode)
    case(1)
      f=z-c
    case(2)
      f=(z-c)*(z-cmplx(1._nyq_dp,0.03_nyq_dp,nyq_dp))
    case(3)
      f=1._nyq_dp/(z-c)
    case(4)
      f=(z-a)/(z-b)
    case(5)
      f=(z-a)/(z-cmplx(-0.068_nyq_dp,0.0031_nyq_dp,nyq_dp))
    case(6)
      f=z-cmplx(-0.068_nyq_dp,0.0002_nyq_dp,nyq_dp)
    end select
  end subroutine
end program
