module growth_validation
  use ALPS_nyquist
  use alps_nyquist_growth
  use, intrinsic :: ieee_arithmetic
  implicit none
  type :: observation
    integer :: status=-99,initial=-99,iterations=-99,attempts=-99,physical=-99,logical=-99,hits=-99,misses=-99
    integer :: first_requests=-99,rank_min=-99,rank_max=-99,a1=-99,failure=-99
    logical :: converged=.false.,no_roots=.false.,bracket=.false.,estimate=.false.,cache=.false.
    real(nyq_dp) :: lower=0,upper=0,width=0,tolerance=0,mid=0,gmin=0,gmax=0,phase=0,xmin=0,xmax=0
    character(16) :: spacing='linear'
    character(16) :: tolerance_type=''
    real(nyq_dp) :: relative_width=-1
  end type
contains
  subroutine check(test,message)
    logical, intent(in) :: test
    character(*), intent(in) :: message
    if (.not.test) then
      write(*,'(a)') 'FAIL: '//message
      stop 1
    endif
  end subroutine
  subroutine read_summary(file,o)
    character(*), intent(in) :: file
    type(observation), intent(out) :: o
    integer :: u,ios,p
    real(nyq_dp) :: xmin,xmax
    character(1024) :: line,key,rhs
    open(newunit=u,file=file,status='old')
    do
      read(u,'(a)',iostat=ios) line
      if (ios/=0) exit
      p=index(line,'=')
      if (p<1) cycle
      key=trim(line(:p-1)); rhs=adjustl(line(p+1:))
      select case(trim(key))
      case('growth_status')
        read(rhs,*) o%status
      case('growth_spacing')
        o%spacing=trim(rhs)
      case('growth_tolerance_type')
        o%tolerance_type=trim(rhs)
      case('growth_relative_width')
        read(rhs,*) o%relative_width
      case('growth_initial_winding','accepted_winding')
        if (trim(rhs)/='NONE') read(rhs,*) o%initial
      case('growth_iterations')
        read(rhs,*) o%iterations
      case('growth_attempts')
        read(rhs,*) o%attempts
      case('growth_converged')
        read(rhs,*) o%converged
      case('growth_no_roots')
        read(rhs,*) o%no_roots
      case('growth_bracket_valid')
        read(rhs,*) o%bracket
      case('growth_midpoint_estimate')
        o%estimate=trim(rhs)/='NONE'
        if (o%estimate) read(rhs,*) o%mid
      case('growth_lower')
        read(rhs,*) o%lower
      case('growth_upper')
        read(rhs,*) o%upper
      case('growth_width')
        read(rhs,*) o%width
      case('growth_tolerance')
        read(rhs,*) o%tolerance
      case('disp_calls')
        read(rhs,*) o%physical
      case('logical_requests')
        read(rhs,*) o%logical
      case('initial_logical_requests')
        read(rhs,*) o%first_requests
      case('cache_hits')
        read(rhs,*) o%hits
      case('cache_misses')
        read(rhs,*) o%misses
      case('rank_calls_min_max')
        read(rhs,*) o%rank_min,o%rank_max
      case('cache_enabled')
        read(rhs,*) o%cache
      case('omega_min_max_gamma_min_max')
        read(rhs,*) xmin,xmax,o%gmin,o%gmax
        o%xmin=xmin; o%xmax=xmax
      case('status')
        read(rhs,*) o%a1
      case('growth_failure_A1_status')
        read(rhs,*) o%failure
      case('total_phase')
        read(rhs,*) o%phase
      end select
    enddo
    close(u)
  end subroutine
  subroutine read_history(file,steps)
    character(*), intent(in) :: file
    type(nyq_growth_step), allocatable, intent(out) :: steps(:)
    integer :: u,n,ios,j,index_step
    character(2048) :: line
    character(32) :: winding,above
    open(newunit=u,file=file,status='old')
    n=0
    do
      read(u,'(a)',iostat=ios) line
      if (ios/=0) exit
      if (len_trim(line)==0.or.line(1:1)=='#') cycle
      n=n+1
    enddo
    rewind(u)
    allocate(steps(n))
    j=0
    do
      read(u,'(a)',iostat=ios) line
      if (ios/=0) exit
      if (len_trim(line)==0.or.line(1:1)=='#') cycle
      j=j+1
      associate(s=>steps(j))
        read(line,*) index_step,s%trial,s%strip_lower,s%strip_upper,winding,s%status,s%lower,s%upper, &
             s%requests,s%phase,s%passes,s%refinements,s%depth
        call check(index_step==j,'history sequence')
        s%accepted=trim(winding)/='NONE'
        if (s%accepted) read(winding,*) s%winding
        read(line,*,iostat=ios) index_step,s%trial,s%strip_lower,s%strip_upper,winding,s%status,s%lower,s%upper, &
             s%requests,s%phase,s%passes,s%refinements,s%depth,s%anchor,above,s%spacing
        if(ios==0) then
          if(trim(above)/='NONE') read(above,*) s%above
        else
          s%above=s%winding ! Legacy linear history with its original 13 columns.
        endif
      end associate
    enddo
    close(u)
  end subroutine
end module
program check_growth
  use growth_validation
  implicit none
  character(1024) :: mode,prefix,arg,line,file,template,tag
  type(observation) :: o,other
  type(nyq_growth_step), allocatable :: history(:),reference(:)
  integer :: expected,j,u,input,ios,logical_total
  real(nyq_dp) :: lower,upper
  call get_command_argument(1,mode)
  call get_command_argument(2,prefix)
  call get_command_argument(3,arg)
  call read_summary(trim(prefix)//'.summary',o)
  call read_history(trim(prefix)//'.growth',history)
  select case(trim(mode))
  case('validate')
    read(arg,*) expected
    call check(o%status==expected,'overall growth status')
    call check(o%tolerance_type=='absolute','linear absolute tolerance recorded')
    if(o%bracket) call check(abs(o%relative_width-nyq_growth_relative_width(o%lower,o%upper)) &
        <1.e-15_nyq_dp,'reported relative width')
    call check(o%physical==o%rank_min.and.o%physical==o%rank_max,'MPI physical calls match on all ranks')
    call check(o%logical==o%hits+o%misses.and.o%misses==o%physical,'logical and physical accounting')
    call check(size(history)==o%attempts,'attempt count')
    call check(o%logical==o%first_requests+sum(history%requests),'initial and strip logical accounting')
    if (expected==growth_ok) then
      call check(o%initial==2.and.o%converged.and.o%estimate.and.o%bracket,'successful bounded estimate')
      call check(o%lower<.085986_nyq_dp.and.o%upper>.085986_nyq_dp,'independent physical growth in bracket')
      call check(o%width<o%tolerance.and.abs(o%width-(o%upper-o%lower))<1.e-15_nyq_dp,'width tolerance')
      call check(abs(o%mid-(.5_nyq_dp*o%lower+.5_nyq_dp*o%upper))<1.e-15_nyq_dp,'midpoint is estimate')
      call check(o%iterations==o%attempts,'completed steps')
      if (o%cache) call check(o%hits>0.and.o%physical<o%logical,'cache savings')
    else if (expected==growth_no_roots) then
      call check(o%initial==0.and.o%no_roots.and.o%iterations==0.and.o%attempts==0,'zero initial count skips search')
      call check(.not.o%estimate.and..not.o%bracket.and..not.o%converged,'no artificial estimate')
    else
      call check(.not.o%converged.and..not.o%estimate.and..not.o%no_roots,'failed search never stable or successful')
      if (expected==growth_initial_failed) then
        call check(o%initial==-99.and..not.o%bracket,'initial failure has no accepted count or bracket')
      else
        call check(o%bracket.and.o%lower<.085986_nyq_dp.and.o%upper>.085986_nyq_dp,'failed strip retains bracket')
      endif
    endif
    lower=o%gmin; upper=o%gmax; logical_total=o%first_requests
    do j=1,size(history)
      associate(s=>history(j))
        call check(s%trial==.5_nyq_dp*lower+.5_nyq_dp*upper,'true bisection trial')
        call check(s%strip_lower==s%trial.and.s%strip_upper==upper,'actual smaller closed strip bounds')
        logical_total=logical_total+s%requests
        if (s%accepted) then
          call check(s%status==nyq_ok.and.(s%winding==0.or.s%winding==2),'physical degenerate pair count')
          call check(s%passes>=3,'independent A1 global passes preserved')
          if (s%winding>0) then
            lower=s%trial
          else
            upper=s%trial
          endif
        else
          call check(j==size(history).and.expected==growth_strip_failed,'only last attempt can fail')
        endif
        call check(s%lower==lower.and.s%upper==upper,'bracket updates and failure preservation')
      end associate
    enddo
  case('compare')
    call read_summary(trim(arg)//'.summary',other)
    call read_history(trim(arg)//'.growth',reference)
    call check(o%initial==other%initial.and.o%lower==other%lower.and.o%upper==other%upper,'same count and bracket')
    call check(size(history)==size(reference),'same bisection steps')
    if (o%cache.and..not.other%cache) call check(o%physical<other%physical,'cached physical savings against baseline')
    do j=1,size(history)
      call check(history(j)%winding==reference(j)%winding.and.history(j)%trial==reference(j)%trial,'same strip decisions')
    enddo
  case('cross_strip_hit')
    call read_summary(trim(arg)//'.summary',other)
    call check(o%logical==other%logical+2,'first strip made two logical requests before injected failure')
    call check(o%physical==other%physical+1.and.o%hits==other%hits+1,'one cross-contour hit made no collective call')
  case('strips')
    template=arg
    call get_command_argument(4,tag)
    do j=1,size(history)
      write(file,'(a,i2.2,a)') trim(tag),j,'.in'
      open(newunit=u,file=trim(file),status='replace')
      open(newunit=input,file=trim(template),status='old')
      do
        read(input,'(a)',iostat=ios) line
        call check(ios==0,'template has Nyquist group')
        if (index(adjustl(line),'&nyquist')==1) exit
        write(u,'(a)') trim(line)
      enddo
      close(input)
      write(u,'(a)') '&nyquist nyq_omega_min=-1,nyq_omega_max=1,nyq_sampling%max_depth=32,'
      write(u,'(a,es25.16,a,es25.16)') ' nyq_gamma_min=',history(j)%strip_lower, &
           ',nyq_gamma_max=',history(j)%strip_upper
      call get_command_argument(5,line)
      if (trim(line)=='normalized') write(u,'(a)') ' nyq_normalize_rectangle=T,'
      write(u,'(a)') '/'
      close(u)
    enddo
  case('verify_strips')
    do j=1,size(history)
      write(file,'(a,i2.2,a)') trim(arg),j,'.nyquist.summary'
      call read_summary(trim(file),other)
      call check(other%a1==nyq_ok.and.other%initial==history(j)%winding,'independent uncached rectangle count')
      call check(other%logical==history(j)%requests.and.other%physical==other%logical,'same A1 requests, no cache')
      call check(abs(other%phase-history(j)%phase)<1.e-10_nyq_dp,'independent strip phase')
    enddo
  case default
    error stop 'unknown growth check mode'
  end select
  write(*,'(a,a,1x,a)') 'PASS: ',trim(mode),trim(prefix)
end program
