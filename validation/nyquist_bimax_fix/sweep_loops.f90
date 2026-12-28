program sweep_loops
 use ALPS_nyquist
 implicit none
 type(nyq_path)::path
 type(nyq_options)::opts
 type(nyq_result)::r
 integer::i,j,k,code
 real(nyq_dp)::zi,pb,xc
 real(nyq_dp),parameter::zero_heights(7)=[.00011_nyq_dp,.0002_nyq_dp,.0005_nyq_dp,.001_nyq_dp,.002_nyq_dp,.005_nyq_dp,.01_nyq_dp]
 real(nyq_dp),parameter::pole_heights(8)=[.00009_nyq_dp,0._nyq_dp,-.0005_nyq_dp,-.002_nyq_dp,-.005_nyq_dp,-.01_nyq_dp,-.02_nyq_dp,-.05_nyq_dp]
 real(nyq_dp),parameter::centers(4)=[-.068_nyq_dp,-.075_nyq_dp,-.064_nyq_dp,-.058_nyq_dp]
 call nyq_rectangle(-10._nyq_dp,10._nyq_dp,.0001_nyq_dp,.1_nyq_dp,path,code)
 do k=1,size(centers)
  xc=centers(k)
  do i=1,size(zero_heights)
   zi=zero_heights(i)
   do j=1,size(pole_heights)
    pb=pole_heights(j)
    call nyq_evaluate(evaluator,path,opts,r)
    if(r%status/=0.or.r%winding/=1) print '(3(i0,1x),3(es12.4,1x),3(i0,1x))',k,i,j,xc,zi,pb,r%status,r%winding,r%evaluations
   enddo
  enddo
 enddo
contains
 subroutine evaluator(z,f,status)
  complex(nyq_dp),intent(in)::z
  complex(nyq_dp),intent(out)::f
  integer,intent(out)::status
  status=0
  f=(z-cmplx(xc,zi,nyq_dp))/(z-cmplx(xc,pb,nyq_dp))
 end subroutine
end program
