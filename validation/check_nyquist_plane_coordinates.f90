program compare_plane_coordinates
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer :: a,b,ia,ib,ja,jb,ios,n
  real(8) :: xa,ya,xb,yb
  character(4096) :: left,right,line
  logical :: done_a,done_b
  call get_command_argument(1,left)
  call get_command_argument(2,right)
  open(newunit=a,file=trim(left),status='old')
  open(newunit=b,file=trim(right),status='old')
  n=0
  do
    call next(a,ia,ja,xa,ya,done_a)
    call next(b,ib,jb,xb,yb,done_b)
    if(done_a.neqv.done_b) error stop 'plane coordinate row count differs'
    if(done_a) exit
    n=n+1
    if(ia/=ib.or.ja/=jb) error stop 'plane coordinate ordering/index mismatch'
    if(.not.all(ieee_is_finite([xa,ya,xb,yb]))) error stop 'nonfinite coordinates'
    if(max(abs(xa-xb),abs(ya-yb))>2.d-15) then
      write(*,*) 'coordinate mismatch ',ia,ja,xa,ya,xb,yb
      stop 1
    endif
  enddo
  if(n==0) error stop 'no plane coordinates observed'
  write(*,'(a,i0,1x,a)') 'PASS: plane coordinates ',n,trim(left)
contains
  subroutine next(unit,i,j,x,y,done)
    integer, intent(in) :: unit
    integer, intent(out) :: i,j
    real(8), intent(out) :: x,y
    logical, intent(out) :: done
    integer :: p
    do
      read(unit,'(a)',iostat=ios) line
      done=ios/=0
      if(done) return
      p=index(line,'B2_COORD ')
      if(p==0) cycle
      read(line(p+9:),*) i,j,x,y
      return
    enddo
  end subroutine
end program
