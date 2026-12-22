! Fail-loud checks on the real executable's summaries and ordinary root files.
program check_nyquist_summary
  use, intrinsic :: ieee_arithmetic
  implicit none
  character(512) :: filename,line,key,mode,arg,comparison
  integer :: u,ios,p,status=-99,evaluations=-1,rank_min=-2,rank_max=-3,passes=0,expected,j,index_root
  logical :: converged=.false.,accepted=.false.,have_phase=.false.,have_winding=.false.,closure_unverified=.false.
  logical :: have_bottom=.false.,have_other=.false.
  real(8) :: phase=0,raw_winding=0,bottom=0,other=0,x,y,ld,re,im,target_x,target_y,comparison_phase
  call get_command_argument(1,filename)
  call get_command_argument(2,mode)
  call get_command_argument(3,arg)
  open(newunit=u,file=trim(filename),status='old',iostat=ios)
  if (ios/=0) error stop 'missing result file'
  if (trim(mode)=='root'.or.trim(mode)=='stable_root') then
    target_x=.39666d0; target_y=.085986d0
    if (trim(mode)=='stable_root') then
      target_x=.40460d0; target_y=-.0018543d0
    endif
    do j=1,2
      read(u,*,iostat=ios) index_root,x,y,ld,re,im
      if (ios/=0) error stop 'missing ordinary reference root'
      if (.not.all(ieee_is_finite([x,y,ld,re,im]))) error stop 'nonfinite root observation'
      if (abs(x-(-1.d0)**(j+1)*target_x)>1.d-5.or.abs(y-target_y)>1.d-6) error stop 'root moved'
      if (sqrt(re**2+im**2)>1.d-13) error stop 'reference root residual failed'
    enddo
  else
    do
      read(u,'(a)',iostat=ios) line
      if (ios/=0) exit
      p=index(line,'=')
      if (p==0) cycle
      key=trim(line(:p-1))
      select case(trim(key))
      case('status')
        read(line(p+1:),*) status
      case('sampling_converged')
        read(line(p+1:),*) converged
      case('integer_accepted')
        read(line(p+1:),*) accepted
      case('total_phase')
        read(line(p+1:),*) phase
        have_phase=.true.
      case('phase_over_2pi')
        read(line(p+1:),*) raw_winding
      case('accepted_winding')
        if (trim(adjustl(line(p+1:)))/='NONE') then
          read(line(p+1:),*) expected
          have_winding=.true.
          if (trim(mode)=='closed') then
            read(arg,*) j
            if (j/=expected) error stop 'incorrect closed winding'
          endif
        endif
      case('disp_calls')
        read(line(p+1:),*) evaluations
      case('rank_calls_min_max')
        read(line(p+1:),*) rank_min,rank_max
      case('passes')
        read(line(p+1:),*) passes
      case('asymptotic_closure')
        closure_unverified=index(line,'UNVERIFIED')>0
      case('bottom_phase')
        read(line(p+1:),*) bottom
        have_bottom=.true.
      case('other_three_phase')
        read(line(p+1:),*) other
        have_other=.true.
      end select
    enddo
    if (.not.have_phase) error stop 'missing phase'
    if (.not.all(ieee_is_finite([phase,raw_winding]))) error stop 'invalid reported phase'
    if (abs(phase/(2*acos(-1.d0))-raw_winding)>1.d-12) error stop 'phase ratio mismatch'
    if (evaluations<0.or.evaluations/=rank_min.or.rank_min/=rank_max) error stop 'collective call mismatch'
    select case(trim(mode))
    case('smoke')
      if (status/=0.or..not.converged) error stop 'integration smoke did not converge'
    case('closed')
      if (status/=0.or..not.converged.or..not.accepted.or..not.have_winding.or.passes<3) &
          error stop 'closed result not accepted'
    case('open')
      if (status/=0.or..not.converged.or.accepted.or.have_winding.or..not.closure_unverified.or.passes<3) &
          error stop 'incorrect finite open result'
      if (len_trim(arg)>0) then
        read(arg,*) comparison_phase
        if (abs(phase-comparison_phase)>1.d-8) error stop 'finite horizontal phase regression'
      endif
    case('failed')
      read(arg,*) expected
      if (status/=expected.or.converged.or.accepted.or.have_winding) error stop 'incorrect unresolved result'
    case default
      error stop 'unknown check mode'
    end select
    if (have_bottom.neqv.have_other) error stop 'incomplete closure diagnostic'
    if (have_bottom.and.abs(bottom+other-phase)>1.d-10) error stop 'closure sum mismatch'
  endif
  close(u)
  call get_command_argument(4,comparison)
  if (len_trim(comparison)>0) then
    if (.not.have_bottom) error stop 'closure comparison requires bottom phase'
    open(newunit=u,file=trim(comparison),status='old')
    have_phase=.false.
    do
      read(u,'(a)',iostat=ios) line
      if (ios/=0) exit
      if (index(line,'total_phase=')/=1) cycle
      read(line(13:),*) comparison_phase
      have_phase=.true.
    enddo
    close(u)
    if (.not.have_phase) error stop 'missing comparison phase'
    if (abs(comparison_phase-bottom)>1.d-8) error stop 'independent bottom phase disagreement'
  endif
  write(*,'(a,a)') 'PASS: ',trim(filename)
end program
