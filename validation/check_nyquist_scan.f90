module scan_validation
  use growth_validation
  implicit none
  type :: scan_row
    integer :: point,segment,a1,growth,logical,physical,hits,passes,refinements,depth,iterations,rank_min,rank_max,status,evaluator
    real(nyq_dp) :: kp,ka,winding,lower,upper,mid,width,relative,wall,update,determinant
  end type
contains
  subroutine rows(prefix,r)
    character(*), intent(in) :: prefix
    type(scan_row), allocatable, intent(out) :: r(:)
    type(scan_row) :: tmp
    integer :: u,v,n,j,ios,p,value,aggregates
    real(nyq_dp) :: kp,ka,wn,mid,extra
    character(4096) :: line
    open(newunit=u,file=prefix//'.scan',status='old')
    n=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      if(line(1:1)/='#'.and.len_trim(line)>0) n=n+1
    enddo
    rewind(u); allocate(r(n)); j=0
    open(newunit=v,file=prefix//'.dat',status='old')
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      if(line(1:1)=='#'.or.len_trim(line)==0) cycle
      j=j+1
      read(line,*) tmp%point,tmp%segment,tmp%kp,tmp%ka,tmp%winding,tmp%a1,tmp%growth, &
          tmp%lower,tmp%upper,tmp%mid,tmp%width,tmp%relative,tmp%logical,tmp%physical,tmp%hits, &
          tmp%wall,tmp%update,tmp%determinant,tmp%passes,tmp%refinements,tmp%depth,tmp%iterations, &
          tmp%rank_min,tmp%rank_max,tmp%status,tmp%evaluator
      r(j)=tmp
      do
        read(v,'(a)',iostat=ios) line
        call check(ios==0,'compact row present')
        if(line(1:1)/='#'.and.len_trim(line)>0) exit
      enddo
      read(line,*,iostat=ios) kp,ka,wn,mid
      call check(ios==0,'four parseable numerical compact columns')
      read(line,*,iostat=ios) kp,ka,wn,mid,extra
      call check(ios<0,'exactly four compact columns')
      call check(kp==tmp%kp.and.ka==tmp%ka,'detailed/compact coordinate order')
      call check(same(wn,tmp%winding).and.same(mid,tmp%mid),'detailed/compact scientific data')
      call check(tmp%point==j,'contiguous point index')
      call check(tmp%logical==tmp%physical+tmp%hits,'per-point cache accounting')
      call check(tmp%rank_min==tmp%physical.and.tmp%rank_max==tmp%physical,'all ranks participate')
      if(tmp%a1==0) then
        call check(ieee_is_finite(wn),'accepted original full contour count')
        if(wn==0) call check(ieee_is_nan(mid),'zero winding has no growth estimate')
      else
        call check(ieee_is_nan(wn).and.ieee_is_nan(mid),'unresolved contour missing values')
      endif
      if(tmp%growth==0) then
        call check(tmp%lower<tmp%mid.and.tmp%mid<tmp%upper,'converged bracket midpoint')
        call check(abs(tmp%mid-(.5_nyq_dp*tmp%lower+.5_nyq_dp*tmp%upper))<1.e-15_nyq_dp,'arithmetic estimate')
      else
        call check(ieee_is_nan(mid),'disabled/failed/incomplete search has no midpoint')
      endif
    enddo
    do
      read(v,'(a)',iostat=ios) line
      if(ios/=0) exit
      call check(line(1:1)=='#'.or.len_trim(line)==0,'no extra compact rows')
    enddo
    close(u); close(v)
    open(newunit=u,file=prefix//'.summary',status='old')
    aggregates=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      p=index(line,'=')
      if(p==0) cycle
      select case(line(:p-1))
      case('requested_points','evaluated_points')
        read(line(p+1:),*) value
        call check(value==n,'aggregate requested/evaluated points'); aggregates=aggregates+1
      case('disp_calls')
        read(line(p+1:),*) value
        call check(value==sum(r%physical),'aggregate determinant calls'); aggregates=aggregates+1
      case('unresolved_initial_contours')
        read(line(p+1:),*) value
        call check(value==count(r%a1/=0),'aggregate unresolved initial contours'); aggregates=aggregates+1
      case('successful_growth_searches')
        read(line(p+1:),*) value
        call check(value==count(r%growth==0),'aggregate successful growth searches'); aggregates=aggregates+1
      end select
    enddo
    close(u)
    call check(aggregates==5,'aggregate fields present')
  end subroutine
  logical function same(x,y)
    real(nyq_dp), intent(in) :: x,y
    same=.false.
    if(ieee_is_nan(x).or.ieee_is_nan(y)) then
      same=ieee_is_nan(x).and.ieee_is_nan(y)
    else
      same=x==y
    endif
  end function
end module
program check_scan
  use scan_validation
  implicit none
  type(scan_row), allocatable :: r(:)
  type(scan_row), allocatable :: other(:)
  type(observation) :: o
  character(4096) :: mode,prefix,arg,line,name,template
  integer :: expected,j,u,v,ios,p,ip,seg,rows_seen
  real(nyq_dp) :: kp,ka
  logical :: system_group
  call get_command_argument(1,mode)
  call get_command_argument(2,prefix)
  call get_command_argument(3,arg)
  call rows(trim(prefix),r)
  select case(trim(mode))
  case('check')
    read(arg,*) expected
    call check(size(r)==expected,'requested output point count')
  case('emit')
    template=arg
    do j=1,size(r)
      write(name,'(a,i3.3,a)') 'single_',j,'.in'
      open(newunit=u,file=trim(template),status='old')
      open(newunit=v,file=trim(name),status='replace')
      system_group=.false.
      do
        read(u,'(a)',iostat=ios) line
        if(ios/=0) exit
        if(index(adjustl(line),'&system')==1) system_group=.true.
        p=index(line,'scan_option=4')
        if(p==0) p=index(line,'scan_option=5')
        if(p>0) line(p:p+12)='scan_option=3'
        p=index(line,'/')
        if(system_group.and.p>0) then
          write(v,'(a)') trim(line(:p-1))
          write(v,'(a,es25.16,a,es25.16,a)') ' kperp=',r(j)%kp,',kpar=',r(j)%ka,' /'
          system_group=.false.
        else
          write(v,'(a)') trim(line)
        endif
      enddo
      close(u);close(v)
    enddo
  case('compare')
    do j=1,size(r)
      write(name,'(a,i3.3,a)') trim(arg)//'/single_',j,'.nyquist.summary'
      call read_summary(trim(name),o)
      call check(o%a1==r(j)%a1.and.o%initial==nint(r(j)%winding),'single-point full contour status/count')
      call check(o%physical==r(j)%physical.and.o%logical==r(j)%logical.and.o%hits==r(j)%hits, &
          'fresh cache and identical single-point accounting')
      if(r(j)%growth>=0) call check(o%status==r(j)%growth,'single-point growth status')
      if(o%bracket) call check(o%lower==r(j)%lower.and.o%upper==r(j)%upper,'single-point retained bracket')
      if(o%converged) call check(o%mid==r(j)%mid,'single-point converged estimate')
    enddo
  case('coordinates')
    open(newunit=u,file=trim(arg),status='old')
    rows_seen=0
    do
      read(u,'(a)',iostat=ios) line
      if(ios/=0) exit
      p=index(line,'B1_COORD ')
      if(p==0) cycle
      read(line(p+9:),*) ip,seg,kp,ka
      if(ip==0.and.rows_seen>0) cycle ! one combined row at a shared segment boundary
      rows_seen=rows_seen+1
      call check(rows_seen<=size(r),'legacy coordinate row count')
      call check(seg==r(rows_seen)%segment,'legacy segment index agreement')
      call check(abs(kp-r(rows_seen)%kp)<2.e-15_nyq_dp.and.abs(ka-r(rows_seen)%ka)<2.e-15_nyq_dp, &
          'pre-B1 ordinary scan coordinate agreement')
    enddo
    close(u)
    call check(rows_seen==size(r),'all legacy coordinates compared')
  case('failure')
    call check(size(r)==3,'failure scan complete')
    call check(r(1)%a1==0.and.r(2)%a1/=0.and.r(3)%a1==0,'interior failure followed by recovery')
    call check(ieee_is_nan(r(2)%winding).and.ieee_is_nan(r(2)%mid),'failure is never zero/stable')
  case('failed_growth')
    call check(all(r%winding>0).and.all(r%growth==growth_iteration_limit),'positive full count despite failed bisection')
    call check(all(ieee_is_finite(r%lower)).and.all(ieee_is_finite(r%upper)),'last valid brackets retained')
    call check(all(ieee_is_nan(r%mid)),'no incomplete bracket estimates')
  case('stable')
    call check(all(r%a1==0).and.all(r%winding==0),'independently checked zero windings')
    call check(all(ieee_is_nan(r%mid)),'no artificial stable growth estimates')
  case('reference')
    call check(r(1)%winding==2.and.r(1)%iterations==11.and.r(1)%physical==5005.and.r(1)%logical==8690, &
        'original linear reference work and count')
    call check(abs(r(1)%lower-.0859814453125_nyq_dp)<1.e-15_nyq_dp.and. &
        abs(r(1)%upper-.08607421875_nyq_dp)<1.e-15_nyq_dp,'original linear reference bracket')
  case('domain')
    call rows(trim(arg),other)
    call check(size(r)==size(other),'expanded-domain point count')
    call check(all(r%winding==other%winding).and.all(r%a1==0).and.all(other%a1==0), &
        'expanded real-frequency boundaries preserve accepted mirror counts')
  case('mirror')
    call check(all(r%growth==0).and.all(r%relative<1.e-4_nyq_dp),'relative mirror brackets converge')
    do j=1,size(r)
      if(abs(r(j)%kp-.3_nyq_dp)<1.e-15_nyq_dp.and.abs(r(j)%ka-.05_nyq_dp)<1.e-15_nyq_dp) &
          call check(r(j)%lower<.0381697286245976_nyq_dp.and.r(j)%upper>.0381697286245976_nyq_dp, &
          'independent ordinary mirror growth enclosed')
    enddo
  case default
    error stop 'unknown scan validation mode'
  end select
  write(*,'(a,1x,a,1x,a)') 'PASS:',trim(mode),trim(prefix)
end program
