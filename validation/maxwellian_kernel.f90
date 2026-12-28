! Stream adapter for check_maxwellian.py. n=0 imports a known series.
program maxwellian_kernel
  use alps_var, only: POLY_HERMITE_MAXWELLIAN
  use alps_analyt
  use, intrinsic :: ieee_arithmetic
  implicit none
  type(cheb_model) :: m
  integer :: n,d,nq,i,ios,status,vs,ds
  double precision :: center,width,re,im,design(1,0:400),nan
  double precision, allocatable :: u(:),y(:),c(:)
  double complex :: v,dv,z

  call cheb_from_coefficients([huge(1.d0)],0,0.d0,1.d0,CHEB_DIRECT,m,status,POLY_HERMITE_MAXWELLIAN)
  call cheb_evaluate(m,0.d0,re,status,im)
  if(status/=0.or.re/=huge(1.d0).or.im/=0) error stop "largest coefficient at center"
  call maxwellian_design([28.d0],design)
  if(design(1,0)/=0.or.design(1,100)==0) error stop 'premature seed underflow'
  write(*,*) design(1,100),design(1,400)
  call cheb_fit([100.d0,101.d0],[1.d0,2.d0],1,m,status,basis=POLY_HERMITE_MAXWELLIAN,p_center=0.d0,p_scale=1.d0)
  if(status/=CHEB_RANK_FAILURE) error stop 'unresolved design'
  call cheb_fit([27.d0,27.01d0],[1.d-310,1.d-310],0,m,status,basis=POLY_HERMITE_MAXWELLIAN,p_center=0.d0,p_scale=1.d0)
  if(status/=CHEB_SUCCESS.or.m%rank/=1) error stop "remote tail"
  call cheb_evaluate(m,27.d0,re,status)
  if(status/=0.or.abs(re/1.d-310-1.d0)>.5d0) error stop "tail value"
  call cheb_fit([0.d0],[1.d0],0,m,status,basis=POLY_HERMITE_MAXWELLIAN,p_center=0.d0,p_scale=1.d0)
  nan=ieee_value(0.d0,ieee_quiet_nan)
  call cheb_evaluate(m,nan,re,status)
  if(status/=CHEB_INVALID_COORDINATES) error stop 'nan'
  call cheb_evaluate(m,1.d0,re,status,im)
  if(status/=0.or.abs(im+2.d0*exp(-1.d0))>1.d-14) error stop 'real wrapper'
  do
     read(*,*,iostat=ios) n,d,nq,center,width
     if(ios<0) exit
     if(ios/=0) error stop 'bad input'
     if(n>0) then
        allocate(u(n),y(n))
        read(*,*) u
        read(*,*) y
        call cheb_fit(u,y,d,m,status,basis=POLY_HERMITE_MAXWELLIAN,p_center=center,p_scale=width)
        if(status/=CHEB_SUCCESS.and.status/=CHEB_REDUCED) error stop 'fit'
        if(m%center/=center.or.m%scale/=width.or.m%retained_sample_count/=n) error stop 'map'
        write(*,*) status,m%effective_degree,m%initial_rank,m%rank,m%fit_attempts,m%singular_value_max, &
          m%singular_value_min,m%residual_norm,m%relative_residual,m%rms_residual, &
          m%residual_norm_status,m%relative_residual_status,m%rms_residual_status
        write(*,*) m%coefficients
        deallocate(u,y)
     else
        allocate(c(0:d))
        read(*,*) c
        call cheb_from_coefficients(c,d,center,width,CHEB_DIRECT,m,status,POLY_HERMITE_MAXWELLIAN)
        if(status/=0) error stop 'import'
        deallocate(c)
     endif
     do i=1,nq
        read(*,*) re,im
        z=cmplx(re,im,8)
        call cheb_evaluate(m,z,v,status,dv,vs,ds)
        write(*,'(3i5,4es27.17e3)') status,vs,ds,v,dv
     enddo
  enddo
end program
