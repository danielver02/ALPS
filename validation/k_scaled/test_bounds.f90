program test_bounds
  use ALPS_nyquist
  use, intrinsic :: ieee_arithmetic
  implicit none
  real(nyq_dp) :: lo,hi,c1,c2,floor,cap,kp,kt,nan,inf
  real(nyq_dp), parameter :: ks(7)=[.01d0,.03d0,.1d0,.3d0,.5d0,1.d0,3.d0]
  real(nyq_dp), parameter :: expected(7)=[.00544662309368d0,.015d0,.05d0,.18d0,.5d0,2.d0,2.d0]
  integer :: code,i,j
  character(256) :: message
  character(16) :: mode,geometry
  c1=.5d0; c2=2; floor=.00544662309368d0; cap=2
  mode='fixed'; geometry='rectangle'; kp=.3d0; kt=.4d0
  call calculate
  call require(code==nyq_ok.and.lo==-.7d0.and.hi==1.3d0,'asymmetric fixed')
  mode='k_scaled'
  call calculate
  call require(abs(hi-.5d0)<1.d-14.and.lo==-hi,'total k = 0.5')
  do i=1,7
    do j=1,3
      kp=ks(i); kt=0
      if(j==2) then
        kp=0; kt=ks(i)
      else if(j==3) then
        kp=.6d0*ks(i); kt=.8d0*ks(i)
      endif
      call calculate
      call require(code==nyq_ok.and.abs(hi-expected(i))<1.d-14.and.lo==-hi,'table and propagation limits')
    enddo
  enddo
  ! Repeated calls in a nested plane, returning to the first point, retain fixed inputs.
  do i=0,2
    do j=0,2
      kp=.1d0*i; kt=.1d0*j
      call calculate
      call require(code==nyq_ok.and.abs(hi-min(cap,max(floor,c1*sqrt(kp**2+kt**2), &
           c2*(kp**2+kt**2))))<1.d-14,'nested scan')
    enddo
  enddo
  nan=ieee_value(0.d0,ieee_quiet_nan); inf=ieee_value(0.d0,ieee_positive_inf)
  mode='unknown'; call rejected
  mode='k_scaled'; geometry='horizontal'; call rejected
  geometry='rectangle'; c1=-1; call rejected
  c1=nan; call rejected
  c1=inf; call rejected
  c1=.5d0; c2=-1; call rejected
  c2=nan; call rejected
  c2=2; floor=-1; call rejected
  floor=inf; call rejected
  floor=3; call rejected
  floor=0; cap=0; call rejected
  cap=-1; call rejected
  cap=nan; call rejected
  cap=2; kp=nan; call rejected
  kp=inf; call rejected
  kp=0; kt=0; call rejected ! zero floor and k: degenerate
  floor=.00544662309368d0; kp=huge(kp)/2; kt=0
  call calculate
  call require(code==nyq_ok.and.hi==2,'large finite k without overflow')
  mode='fixed'; kp=0; kt=0
  call nyq_frequency_bounds(mode,geometry,1.d0,1.d0,kp,kt,c1,c2,floor,cap,lo,hi,code,message)
  call require(code/=nyq_ok,'degenerate fixed')
  call nyq_frequency_bounds(mode,geometry,nan,2.d0,kp,kt,c1,c2,floor,cap,lo,hi,code,message)
  call require(code/=nyq_ok,'nonfinite fixed')
  print *, 'PASS: fixed, total k, seven examples, propagation, nested scan, invalid and degenerate bounds'
contains
  subroutine calculate
    call nyq_frequency_bounds(trim(mode),trim(geometry),-.7d0,1.3d0,kp,kt,c1,c2,floor,cap,lo,hi,code,message)
  end subroutine
  subroutine rejected
    call calculate
    call require(code/=nyq_ok.and.len_trim(message)>0,'invalid input diagnostic')
  end subroutine
  subroutine require(ok,label)
    logical :: ok
    character(*) :: label
    if(.not.ok) then
      print *, 'FAIL: ',label,lo,hi,trim(message)
      stop 1
    endif
  end subroutine
end program
