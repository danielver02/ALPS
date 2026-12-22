module growth_test_functions
  use ALPS_nyquist
  use alps_nyquist_growth
  use, intrinsic :: ieee_arithmetic
  implicit none
  type(nyq_raw_cache) :: cache
  integer :: mode=1,calls=0,logical_calls=0,fail_after=huge(0)
  logical :: caching=.false.
  real(nyq_dp), parameter :: gamma_root=.086_nyq_dp
contains
  subroutine evaluate(z,f,status)
    complex(nyq_dp), intent(in) :: z
    complex(nyq_dp), intent(out) :: f
    integer, intent(out) :: status
    logical :: found
    status=0; logical_calls=logical_calls+1; found=.false.
    if (caching) call nyq_cache_get(cache,z,f,found)
    if (found) return
    calls=calls+1
    f=(z-cmplx(.4_nyq_dp,gamma_root,nyq_dp))*(z-cmplx(-.4_nyq_dp,gamma_root,nyq_dp))
    if (mode==2) f=z-cmplx(0._nyq_dp,.5_nyq_dp*.01_nyq_dp+.5_nyq_dp*.2_nyq_dp,nyq_dp)
    if (mode==3) f=1/(z-cmplx(0._nyq_dp,gamma_root,nyq_dp))
    if (mode==4.and.calls>fail_after) f=cmplx(ieee_value(0._nyq_dp,ieee_quiet_nan),0._nyq_dp,nyq_dp)
    if (mode==5) f=(z-cmplx(.4_nyq_dp,gamma_root,nyq_dp))*(z-cmplx(-.4_nyq_dp,.15_nyq_dp,nyq_dp))
    if (caching) call nyq_cache_put(cache,z,f,status)
  end subroutine
end module
program test_growth
  use growth_test_functions
  implicit none
  type(nyq_options) :: options
  type(nyq_result) :: initial,uncached_initial
  type(nyq_growth_result) :: answer,uncached
  type(nyq_raw_cache) :: table
  complex(nyq_dp) :: z,value
  logical :: found
  integer :: j,code,uncached_calls,checks=0
  call nyq_growth_search(evaluate,-1._nyq_dp,1._nyq_dp,.01_nyq_dp,.2_nyq_dp,options,1.e-4_nyq_dp,32, &
       initial,answer,.false.)
  call check(initial%winding==2.and.answer%converged,'equal growth pair converged')
  call check(answer%lower<gamma_root.and.gamma_root<answer%upper,'analytic growth bracket')
  call check(answer%upper-answer%lower<1.e-4_nyq_dp.and.answer%iterations==11,'width and iterations')
  do j=1,answer%attempts
    call check(answer%history(j)%accepted,'accepted strip')
    call check(answer%history(j)%winding==0.or.answer%history(j)%winding==2,'two-to-zero jump')
    call check(answer%history(j)%strip_upper<=.2_nyq_dp,'within original upper boundary')
  enddo
  uncached=answer; uncached_initial=initial; uncached_calls=calls
  caching=.true.; calls=0; logical_calls=0
  call run()
  call check(answer%lower==uncached%lower.and.answer%upper==uncached%upper,'cache preserves bracket exactly')
  call check(initial%phase==uncached_initial%phase,'cache preserves initial phase exactly')
  call check(logical_calls==uncached_calls.and.calls<logical_calls,'actual cache savings across passes and strips')
  caching=.false.; calls=0; logical_calls=0
  mode=2
  call run()
  call check(initial%winding==1.and.answer%status==growth_strip_failed,'boundary zero strip failure')
  call check(answer%failure_status==nyq_bad_value.and.answer%attempts==1.and.answer%iterations==0, &
       'bad strip never advances bracket')
  call check(answer%lower==.01_nyq_dp.and.answer%upper==.2_nyq_dp.and.answer%bracket_valid,'valid bracket retained')
  mode=1; options%max_evaluations=10
  call run()
  call check(answer%status==growth_initial_failed.and.answer%failure_status==nyq_budget,'evaluation budget failure')
  call check(.not.answer%no_roots.and..not.answer%bracket_valid,'failure is not no roots')
  options=nyq_options()
  call nyq_growth_search(evaluate,-1._nyq_dp,1._nyq_dp,.1_nyq_dp,.2_nyq_dp,options,1.e-4_nyq_dp,32, &
       initial,answer,.false.)
  call check(answer%no_roots.and.initial%winding==0.and.answer%attempts==0,'above-root no search')
  call check(.not.answer%bracket_valid.and..not.answer%converged,'no artificial growth estimate')
  call nyq_growth_search(evaluate,-1._nyq_dp,1._nyq_dp,.01_nyq_dp,.2_nyq_dp,options,1.e-4_nyq_dp,1, &
       initial,answer,.false.)
  call check(answer%status==growth_iteration_limit.and.answer%iterations==1,'iteration limit')
  call check(answer%bracket_valid.and..not.answer%converged,'limited search preserves bracket')
  call nyq_growth_search(evaluate,-1._nyq_dp,1._nyq_dp,.01_nyq_dp,.2_nyq_dp,options,0._nyq_dp,32, &
       initial,answer,.false.)
  call check(answer%status==growth_initial_failed.and.answer%failure_status==nyq_bad_input,'invalid tolerance')
  mode=3
  call run()
  call check(initial%winding==-1.and.answer%status==growth_inconsistent,'negative winding rejected, never abs')
  mode=1; calls=0; logical_calls=0
  call nyq_evaluate(evaluate,rectangle(),options,initial)
  fail_after=calls; calls=0; logical_calls=0; mode=4
  call run()
  call check(answer%status==growth_strip_failed.and.answer%failure_status==nyq_bad_value,'nonfinite after initial count')
  call check(answer%bracket_valid.and..not.answer%converged,'nonfinite strip retains last bracket')
  mode=5
  call run()
  call check(answer%converged.and.answer%lower<.15_nyq_dp.and.answer%upper>.15_nyq_dp, &
       'distinct growth rates select the largest')
  call check(any(answer%history(:answer%attempts)%winding==1),'positive count can decrease from two to one')

  ! Exact matching, signed zero, adjacent representable coordinates, rehashing.
  do j=1,5000
    z=cmplx(real(j,nyq_dp)/7,real(j,nyq_dp)/13,nyq_dp)
    call nyq_cache_put(table,z,2*z,code)
    call check(code==0,'cache insertion')
  enddo
  do j=1,5000
    z=cmplx(real(j,nyq_dp)/7,real(j,nyq_dp)/13,nyq_dp)
    call nyq_cache_get(table,z,value,found)
    call check(found.and.value==2*z,'rehash preserves exact values')
  enddo
  z=cmplx(1,0,nyq_dp)
  call nyq_cache_put(table,z,cmplx(3,4,nyq_dp),code)
  call nyq_cache_get(table,cmplx(nearest(1._nyq_dp,1._nyq_dp),0._nyq_dp,nyq_dp),value,found)
  call check(.not.found,'no approximate frequency matching')
  call nyq_cache_get(table,cmplx(1._nyq_dp,-0._nyq_dp,nyq_dp),value,found)
  call check(found.and.value==cmplx(3,4,nyq_dp),'signed-zero equality')
  write(*,'(a,i0,a)') 'PASS: ',checks,' growth/cache mathematical checks'
contains
  subroutine check(test,label)
    logical, intent(in) :: test
    character(*), intent(in) :: label
    checks=checks+1
    if (.not.test) then
      write(*,*) 'FAIL: ',label
      stop 1
    endif
  end subroutine
  function rectangle() result(p)
    type(nyq_path) :: p
    integer :: stat
    call nyq_rectangle(-1._nyq_dp,1._nyq_dp,.01_nyq_dp,.2_nyq_dp,p,stat)
  end function
  subroutine run()
    call nyq_growth_search(evaluate,-1._nyq_dp,1._nyq_dp,.01_nyq_dp,.2_nyq_dp,options,1.e-4_nyq_dp,32, &
         initial,answer,.false.)
  end subroutine
end program
