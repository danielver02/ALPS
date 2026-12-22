program check_plane
  use scan_validation
  implicit none
  type(scan_row), allocatable :: r(:),other(:)
  type(observation) :: o
  integer, allocatable :: indices(:,:)
  real(nyq_dp) :: values(28),extra,kp,ka
  integer :: nx,ny,u,v,ios,p,j,k,n,i,outer,inner,matches,first,last,type_s
  character(4096) :: mode,prefix,arg,line,name,tag,template
  logical :: system_group
  call get_command_argument(1,mode)
  call get_command_argument(2,prefix)
  call get_command_argument(3,arg)
  call rows(trim(prefix),r) ! Independent detailed/compact/aggregate checks shared with B1.
  call grid_indices
  select case(trim(mode))
  case('check')
    read(arg,*) n
    call check(size(r)==n,'plane requested point count')
  case('coordinates')
    open(newunit=u,file=trim(arg),status='old')
    j=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      p=index(line,'B2_COORD ')
      if(p==0) cycle
      j=j+1
      call check(j<=size(r),'captured coordinate row present')
      read(line(p+9:),*) outer,inner,kp,ka
      call check(all(indices(:,j)==[outer,inner]),'captured plane ordering and indices')
      call check(max(abs(kp-r(j)%kp),abs(ka-r(j)%ka))<2.e-15_nyq_dp,'pre-B2 independent plane coordinates')
    enddo
    close(u)
    call check(j==size(r),'all captured plane rows compared')
  case('match')
    call rows(trim(arg),other)
    do j=1,size(other)
      matches=0
      do k=1,size(r)
        if(max(abs(r(k)%kp-other(j)%kp),abs(r(k)%ka-other(j)%ka))>2.e-15_nyq_dp) cycle
        matches=matches+1
        call check(r(k)%a1==other(j)%a1.and.r(k)%growth==other(j)%growth,'order-independent statuses')
        call check(same(r(k)%winding,other(j)%winding),'order-independent original count')
        call check(same(r(k)%lower,other(j)%lower).and.same(r(k)%upper,other(j)%upper), &
            'order-independent accepted bracket')
        call check(same(r(k)%mid,other(j)%mid),'order-independent midpoint')
        call check(r(k)%logical==other(j)%logical.and.r(k)%physical==other(j)%physical.and. &
            r(k)%hits==other(j)%hits,'cache reset and order-independent call accounting')
      enddo
      call check(matches==1,'unique matching physical wavevector')
    enddo
  case('emit_lines')
    ! Cartesian row and column inputs use existing option-4 scan definitions.
    template=arg
    do i=1,nx+ny
      if(i<=nx) then
        first=(i-1)*ny+1; last=i*ny; type_s=4
        write(name,'(a,i3.3,a)') 'row_',i,'.in'
        extra=r(last)%ka
      else
        first=i-nx; last=(nx-1)*ny+i-nx; type_s=3
        write(name,'(a,i3.3,a)') 'column_',i-nx,'.in'
        extra=r(last)%kp
      endif
      open(newunit=u,file=trim(template),status='old')
      open(newunit=v,file=trim(name),status='replace')
      system_group=.false.
      do
        read(u,'(a)',iostat=ios) line
        call check(ios==0,'line input template complete')
        if(index(adjustl(line),'&scan_input_1')==1) exit
        if(index(adjustl(line),'&system')==1) system_group=.true.
        p=index(line,'scan_option=5')
        if(p>0) line(p:p+12)='scan_option=4'
        p=index(line,'n_scan=2')
        if(p>0) line(p:p+7)='n_scan=1'
        p=index(line,'/')
        if(system_group.and.p>0) then
          write(v,'(a)') trim(line(:p-1))
          write(v,'(a,es25.16,a,es25.16,a)') ' kperp=',r(first)%kp,',kpar=',r(first)%ka,' /'
          system_group=.false.
        else
          write(v,'(a)') trim(line)
        endif
      enddo
      write(v,'(a)') '&scan_input_1'
      write(v,'(a,i0,a,es25.16,a,i0,a)') ' scan_type=',type_s,',swf=',extra, &
          ',swlog=F,ns=',merge(ny-1,nx-1,type_s==4),',nres=1'
      write(v,'(a)') '/'
      close(u); close(v)
    enddo
  case('failure')
    call check(size(r)==9,'failed plane retains all nine rows')
    call check(count(r%a1/=0)==1.and.r(5)%a1/=0,'only interior original contour fails')
    call check(ieee_is_nan(r(5)%winding).and.ieee_is_nan(r(5)%mid),'interior failure not stable/estimated')
    call check(all(r(6:)%a1==0).and.all(r(6:)%growth==0),'later grid points converge')
    call rows(trim(arg),other)
    do j=1,size(r)
      if(j==5) cycle
      call check(r(j)%a1==other(j)%a1.and.r(j)%growth==other(j)%growth.and. &
          same(r(j)%winding,other(j)%winding),'unaffected full counts and statuses after failure')
      call check(same(r(j)%lower,other(j)%lower).and.same(r(j)%upper,other(j)%upper).and. &
          same(r(j)%mid,other(j)%mid),'failure does not corrupt other growth brackets')
      call check(r(j)%logical==other(j)%logical.and.r(j)%physical==other(j)%physical.and. &
          r(j)%hits==other(j)%hits,'failure does not corrupt later cache/call accounting')
    enddo
  case('mirror')
    call check(all(r%growth==0).and.all(r%relative<1.e-4_nyq_dp),'relative mirror brackets converge')
    matches=0
    do j=1,size(r)
      if(max(abs(r(j)%kp-.3_nyq_dp),abs(r(j)%ka-.05_nyq_dp))>2.e-15_nyq_dp) cycle
      matches=matches+1
      call check(r(j)%winding==1,'central independent reference count is one')
      call check(r(j)%lower<.0381697286245976_nyq_dp.and.r(j)%upper>.0381697286245976_nyq_dp, &
          'central bracket contains independent ordinary mirror growth')
    enddo
    call check(matches==1,'central reference appears exactly once')
  case('coverage')
    do i=1,3
      j=2*i+1
      write(name,'(a,i3.3,a)') trim(arg)//'/expanded_',j,'.nyquist.summary'
      call read_summary(trim(name),o)
      call check(o%a1==0.and.o%initial>=nint(r(j)%winding),'nested expanded-domain count does not decrease')
      if(o%initial==nint(r(j)%winding).and.o%converged) call check(o%lower<r(j)%upper.and.o%upper>r(j)%lower, &
          'same inventory maximum has overlapping brackets')
    enddo
  case default
    error stop 'unknown plane check mode'
  end select
  write(*,'(a,1x,a,1x,a)') 'PASS:',trim(mode),trim(prefix)
contains
  subroutine grid_indices
    integer :: point,dims(2),summary_dims(2)
    open(newunit=u,file=trim(prefix)//'.scan',status='old')
    dims=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      if(index(line,'# grid_dimensions=')==1) read(line(19:),*) dims
    enddo
    call check(all(dims>0),'plane grid dimensions recorded')
    nx=dims(1); ny=dims(2)
    call check(nx*ny==size(r),'grid dimensions match row count')
    allocate(indices(2,size(r)))
    rewind(u); point=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      if(len_trim(line)==0) error stop 'blank plane separator row'
      if(line(1:1)=='#') cycle
      point=point+1
      read(line,*,iostat=ios) values
      call check(ios==0,'B1 columns plus explicit plane indices')
      read(line,*,iostat=ios) values,extra
      call check(ios<0,'exactly 28 detailed plane columns')
      indices(:,point)=[int(values(27)),int(values(28))]
      call check(all(indices(:,point)==[(point-1)/ny+1,mod(point-1,ny)+1]),'one-based outer-major grid indices')
      call check(r(point)%segment==indices(1,point),'segment slot is outer row for a plane')
    enddo
    close(u)
    open(newunit=u,file=trim(prefix)//'.summary',status='old')
    summary_dims=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      if(index(line,'grid_dimensions=')==1) read(line(17:),*) summary_dims
    enddo
    close(u)
    call check(all(dims==summary_dims),'summary grid dimensions agree')
  end subroutine
end program
