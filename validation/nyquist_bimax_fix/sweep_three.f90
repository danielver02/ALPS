program sweep_three
 use ALPS_nyquist
 implicit none
 type(nyq_path)::path
 type(nyq_options)::opts
 type(nyq_result)::r
 integer::i,j,k,code
 real(nyq_dp)::a,b,c
 real(nyq_dp),parameter::heights(6)=[.0003_nyq_dp,.001_nyq_dp,.003_nyq_dp,.006_nyq_dp,.01_nyq_dp,.02_nyq_dp]
 real(nyq_dp),parameter::outside(5)=[0._nyq_dp,-.001_nyq_dp,-.003_nyq_dp,-.01_nyq_dp,-.03_nyq_dp]
 real(nyq_dp),parameter::offset(7)=[-.008_nyq_dp,-.004_nyq_dp,-.002_nyq_dp,0._nyq_dp,.002_nyq_dp,.004_nyq_dp,.008_nyq_dp]
 call nyq_rectangle(-10._nyq_dp,10._nyq_dp,.0001_nyq_dp,.1_nyq_dp,path,code)
 do i=1,size(heights)
  a=heights(i)
  do j=1,size(outside)
   b=outside(j)
   do k=1,size(offset)
    c=offset(k)
    call nyq_evaluate(evaluator,path,opts,r)
    if(r%status/=0.or.r%winding/=1) print '(3(i0,1x),3(es12.4,1x),3(i0,1x))',i,j,k,a,b,c,r%status,r%winding,r%evaluations
   enddo
  enddo
 enddo
contains
 subroutine evaluator(z,f,status)
  complex(nyq_dp),intent(in)::z
  complex(nyq_dp),intent(out)::f
  integer,intent(out)::status
  status=0
  f=(z-cmplx(-.068_nyq_dp,a,nyq_dp))*(z-cmplx(-.068_nyq_dp+c,b,nyq_dp))/ &
    (z-cmplx(-.068_nyq_dp-c,b,nyq_dp))
 end subroutine
end program
