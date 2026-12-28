! Line-oriented validation adapter for the independent Python reference.
program legendre_kernel
  use alps_analyt
  implicit none
  real(8), allocatable :: x(:),a(:,:),c(:),d(:)
  complex(8) :: z,v,w
  integer :: m,n,i,ios
  logical :: ok
  read(*,*) m,n
  allocate(x(m),a(m,n+1))
  read(*,*) x
  call legendre_design(x,a,ok)
  if(.not.ok) error stop 'design failed'
  do i=1,m
     write(*,*) a(i,:)
  enddo
  do
     read(*,*,iostat=ios) n,z
     if(ios<0) exit
     if(ios/=0) error stop 'invalid series'
     allocate(c(0:n),d(0:max(0,n-1)))
     read(*,*) c
     call legendre_differentiate(c,d,ok)
     if(ok) call legendre_clenshaw(c,z,v,ok)
     if(ok) call legendre_clenshaw(d,z,w,ok)
     if(ok) then
        write(*,*) real(v),aimag(v),real(w),aimag(w)
     else
        write(*,*) 'failure'
     endif
     deallocate(c,d)
  enddo
end program
