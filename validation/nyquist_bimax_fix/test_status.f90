program test_status
 use ALPS_nyquist
 implicit none
 type(nyq_path)::path
 type(nyq_options)::opts
 type(nyq_result)::r
 integer::mode,code
 call nyq_rectangle(-1._nyq_dp,1._nyq_dp,.0001_nyq_dp,.1_nyq_dp,path,code)
 do mode=1,3
  opts=nyq_options()
  if(mode==3) opts%max_evaluations=10
  call nyq_evaluate(evaluator,path,opts,r)
  print '(a,i0,a,i0,a,i0,a,l1)', 'case=',mode,' status=',r%status,' evaluator=',r%evaluator_status,' accepted=',r%integer_accepted
  if(r%integer_accepted) stop 2
  select case(mode)
  case(1)
   if(r%status/=nyq_evaluator_failed.or.r%evaluator_status/=37) stop 3
  case(2)
   if(r%status/=nyq_bad_value) stop 4
  case(3)
   if(r%status/=nyq_budget) stop 5
  end select
 enddo
contains
 subroutine evaluator(z,f,status)
  complex(nyq_dp),intent(in)::z
  complex(nyq_dp),intent(out)::f
  integer,intent(out)::status
  status=0;f=z-cmplx(0._nyq_dp,.05_nyq_dp,nyq_dp)
  if(mode==1) status=37
  if(mode==2) f=cmplx(0._nyq_dp,0._nyq_dp,nyq_dp)
 end subroutine
end program
