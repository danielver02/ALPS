module analytic_evaluators
  use ALPS_nyquist
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer :: mode=1, calls=0
  real(nyq_dp) :: multiplier=1, separation=1.e-4_nyq_dp
  complex(nyq_dp), parameter :: ii=(0._nyq_dp,1._nyq_dp)
contains
  subroutine evaluate(z,f,status)
    complex(nyq_dp), intent(in) :: z
    complex(nyq_dp), intent(out) :: f
    integer, intent(out) :: status
    calls=calls+1; status=0
    select case(mode)
    case(1)
      f=multiplier*(z-ii)
    case(2)
      f=(z-ii)*(z-2*ii)
    case(3)
      f=(z-ii)**2
    case(4)
      f=1/(z-ii)
    case(5)
      f=(z-ii)/(z-2*ii)
    case(6)
      f=(z-ii)*(z-ii-separation)*(z-ii+separation)
    case(7)
      f=exp(650*z)
    case(8)
      f=cmplx(ieee_value(0._nyq_dp,ieee_quiet_nan),0._nyq_dp,nyq_dp)
    case(9)
      f=1; status=37
    case(10)
      f=(z-ii)/(z+ii)
    case(11)
      f=(z-ii)*(z-2*ii)/((z+ii)*(z+2*ii))
    case(12)
      f=z**6*(z-ii)/(z+ii)
    case(13)
      f=z
    case(14)
      f=exp(ii*16*acos(-1._nyq_dp)*z)
    case(15)
      f=(z+ii)/(z+2*ii) ! all zeros/poles below path
    case(16)
      f=cmplx(ieee_value(0._nyq_dp,ieee_positive_inf),0._nyq_dp,nyq_dp)
    case(17)
      f=((z-ii)/(z+ii))**20
    case default
      f=1
    end select
  end subroutine
end module

program test_nyquist
  use analytic_evaluators
  implicit none
  type(nyq_path) :: path
  type(nyq_options) :: options, default_options
  type(nyq_result) :: result, normalized, raw, zphase
  real(nyq_dp), parameter :: pi=acos(-1._nyq_dp), gamma=0.25_nyq_dp
  real(nyq_dp) :: phase, maximum, cum(5), radii(4), expected, r, error, previous
  complex(nyq_dp) :: values(5), reversed(4), bad
  integer :: failures=0, checks=0, status, j, k, unitno, lines, ios
  character(256) :: line

  ! Exact ordered samples crossing both principal branches, independently known +2pi.
  values=[cmplx(1,0,nyq_dp),ii,cmplx(-1,0,nyq_dp),-ii,cmplx(1,0,nyq_dp)]
  call nyq_accumulate(values,phase,status,cum,maximum)
  call check(status==nyq_ok.and.abs(phase-2*pi)<1.e-13_nyq_dp,'branch crossing +2pi')
  call check(all(abs(cum-[0._nyq_dp,pi/2,pi,3*pi/2,2*pi])<1.e-13_nyq_dp),'cumulative phase')
  values=values(5:1:-1)
  call nyq_accumulate(values,phase,status)
  call check(status==nyq_ok.and.abs(phase+2*pi)<1.e-13_nyq_dp,'branch crossing -2pi')
  values=values*1.e-300_nyq_dp
  call nyq_accumulate(values,phase,status)
  call check(status==nyq_ok.and.abs(phase+2*pi)<1.e-13_nyq_dp,'tiny samples')
  values=[cmplx(1,1,nyq_dp),cmplx(-1,1,nyq_dp),cmplx(-1,-1,nyq_dp), &
          cmplx(1,-1,nyq_dp),cmplx(1,1,nyq_dp)]*(0.8_nyq_dp*huge(1._nyq_dp))
  call nyq_accumulate(values,phase,status)
  call check(status==nyq_ok.and.abs(phase-2*pi)<1.e-13_nyq_dp,'components finite but modulus overflows')
  values(3)=0
  call nyq_accumulate(values,phase,status)
  call check(status==nyq_bad_value,'zero sample rejected')
  bad=cmplx(ieee_value(0._nyq_dp,ieee_quiet_nan),0._nyq_dp,nyq_dp)
  values(3)=bad
  call nyq_accumulate(values,phase,status)
  call check(status==nyq_bad_value,'NaN sample rejected')

  call rectangle(-1._nyq_dp,1._nyq_dp,0.5_nyq_dp,2.5_nyq_dp)
  mode=1; call closed_case(1,'single root included')
  mode=2; call closed_case(2,'two roots included')
  mode=3; call closed_case(2,'double root')
  mode=4; call closed_case(-1,'pole signed')
  mode=5; call closed_case(0,'zero minus pole')
  mode=6; call closed_case(3,'three close zeros')
  reversed=path%vertices(4:1:-1); path%vertices=reversed
  mode=1; call closed_case(-1,'reversed rectangle')
  call rectangle(-1._nyq_dp,1._nyq_dp,0.5_nyq_dp,1.5_nyq_dp)
  mode=2; call closed_case(1,'one of two roots')
  call rectangle(-1._nyq_dp,1._nyq_dp,1.5_nyq_dp,2.5_nyq_dp)
  mode=1; call closed_case(0,'single root excluded')
  call rectangle(-1._nyq_dp,1._nyq_dp,-1._nyq_dp,1.5_nyq_dp)
  call closed_case(1,'generic rectangle crosses real axis')
  call rectangle(-1._nyq_dp,1._nyq_dp,0.5_nyq_dp,1.5_nyq_dp)
  multiplier=1.e280_nyq_dp; call closed_case(1,'large multiplicative constant')
  multiplier=1.e-280_nyq_dp; call closed_case(1,'small multiplicative constant')
  multiplier=1
  mode=7; call closed_case(0,'exponential: 564 decades of magnitude')
  mode=1
  call rectangle(-1._nyq_dp,1._nyq_dp,1._nyq_dp,2._nyq_dp)
  call run()
  call check(result%status==nyq_bad_value.and..not.result%integer_accepted,'sampled boundary zero')
  call rectangle(-1._nyq_dp,1._nyq_dp,1._nyq_dp-1.e-4_nyq_dp,2._nyq_dp)
  call closed_case(1,'root near lower boundary resolved')
  call rectangle(-1._nyq_dp,1._nyq_dp,1._nyq_dp+1.e-4_nyq_dp,2._nyq_dp)
  call closed_case(0,'root near lower boundary outside')
  call rectangle(-1._nyq_dp,1._nyq_dp,1._nyq_dp-1.e-12_nyq_dp,2._nyq_dp)
  call run()
  call check(result%status==nyq_depth.and..not.result%converged,'near boundary unresolved at depth cap')
  call rectangle(-1._nyq_dp,1._nyq_dp,0.5_nyq_dp,1.5_nyq_dp)
  mode=8; call run()
  call check(result%status==nyq_bad_value,'nonfinite evaluator NaN')
  mode=16; call run()
  call check(result%status==nyq_bad_value,'nonfinite evaluator infinity')
  mode=9; call run()
  call check(result%status==nyq_evaluator_failed.and.result%evaluator_status==37,'evaluator failure status')
  mode=1; options%max_evaluations=10; call run()
  call check(result%status==nyq_budget.and.result%evaluations==10,'total evaluation budget')
  options=default_options; options%initial_intervals=1; options%max_depth=0
  call run()
  call check(result%status==nyq_depth,'refinement depth limit')
  options=default_options

  ! Raw endpoint/midpoint grids alias eight complete loops. Independent pass must disagree.
  call nyq_horizontal(0._nyq_dp,1._nyq_dp,0._nyq_dp,path,status)
  mode=14; options%initial_intervals=1; options%max_passes=3
  call run()
  write(*,'(a,3f18.10)') 'alias pass windings: ',result%pass_phases/(2*pi)
  call check(abs(result%pass_phases(1))<1.e-12_nyq_dp.and. &
             abs(result%pass_phases(2))<1.e-12_nyq_dp,'first two passes miss full loops')
  call check(abs(result%pass_phases(3)-16*pi)<1.e-10_nyq_dp,'independent seed detects eight loops')
  call check(result%status==nyq_no_agreement.and..not.result%converged,'disagreement unresolved')
  options%max_passes=6; call run()
  call check(result%converged.and.abs(result%phase-16*pi)<1.e-10_nyq_dp,'aliased loop eventually resolves')
  call check(.not.result%integer_accepted,'open path has no accepted integer')
  options=default_options

  radii=[2._nyq_dp,10._nyq_dp,100._nyq_dp,1000._nyq_dp]
  do k=10,11
    mode=k; previous=huge(1._nyq_dp)
    do j=1,size(radii)
      r=radii(j)
      call horizontal(r,gamma)
      call run()
      expected=rational_phase(1._nyq_dp,-1._nyq_dp,r,gamma)
      if (k==11) expected=expected+rational_phase(2._nyq_dp,-2._nyq_dp,r,gamma)
      call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp,'analytic finite rational path')
      call check(.not.result%integer_accepted,'finite open phase remains noninteger result')
      error=abs(result%phase-2*pi*real(k-9,nyq_dp))
      call check(error<previous,'large-R error decreases')
      previous=error
      write(*,'(a,i2,a,f7.1,a,f17.12,a,es12.4,a,i7)') 'F',k-9,' R=',r, &
          ' phase=',result%phase,' closure error=',error,' evals=',result%evaluations
    end do
    call check(error>1.e-3_nyq_dp,'sampling convergence does not imply closure convergence')
  end do
  call horizontal(2._nyq_dp,gamma); mode=10; call run()
  call check(abs(result%phase/(2*pi)-1)>0.25_nyq_dp,'inadequate finite bounds')
  mode=15; call run()
  expected=rational_phase(-1._nyq_dp,-2._nyq_dp,2._nyq_dp,gamma)
  call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp,'no zeros or poles above path')
  mode=5; call run()
  expected=rational_phase(1._nyq_dp,2._nyq_dp,2._nyq_dp,gamma)
  call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp,'equal upper zeros and poles')
  mode=11; call horizontal(10._nyq_dp,3._nyq_dp); call run()
  expected=rational_phase(1._nyq_dp,-1._nyq_dp,10._nyq_dp,3._nyq_dp)+ &
           rational_phase(2._nyq_dp,-2._nyq_dp,10._nyq_dp,3._nyq_dp)
  call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp,'line above all zeros and poles')
  do k=1,3
    mode=15
    if (k==2) mode=5
    if (k==3) mode=11
    previous=huge(1._nyq_dp)
    do j=1,size(radii)
      r=radii(j)
      if (k<3) then
        call horizontal(r,gamma)
      else
        call horizontal(r,3._nyq_dp)
      end if
      call run()
      select case(k)
      case(1)
        expected=rational_phase(-1._nyq_dp,-2._nyq_dp,r,gamma)
      case(2)
        expected=rational_phase(1._nyq_dp,2._nyq_dp,r,gamma)
      case(3)
        expected=rational_phase(1._nyq_dp,-1._nyq_dp,r,3._nyq_dp)+ &
                 rational_phase(2._nyq_dp,-2._nyq_dp,r,3._nyq_dp)
      end select
      call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp,'zero-net finite phase')
      ! For these radii each known zero-net phase tends monotonically to zero.
      call check(abs(result%phase)<previous,'zero-net asymptotic convergence')
      previous=abs(result%phase)
    end do
  end do
  mode=7; call horizontal(1._nyq_dp,0._nyq_dp); call run()
  call check(result%converged.and.abs(result%phase)<1.e-12_nyq_dp,'open exponential magnitude variation')
  mode=17; call horizontal(1000._nyq_dp,0.999_nyq_dp); call run()
  expected=20*rational_phase(1._nyq_dp,-1._nyq_dp,1000._nyq_dp,0.999_nyq_dp)
  call check(result%converged.and.abs(result%phase-expected)<1.e-10_nyq_dp, &
      'normalized rational: over 60 decades of magnitude')
  write(*,'(a,f18.12,a,i7)') 'F1**20 finite phase=',result%phase,' evals=',result%evaluations
  mode=0; call run()
  call check(result%converged.and.abs(result%phase)<1.e-12_nyq_dp,'constant unity open path')

  ! Normalization is confined to the test evaluator, never part of the kernel.
  call rectangle(-1._nyq_dp,1._nyq_dp,0.25_nyq_dp,1.5_nyq_dp)
  mode=10; call closed_case(1,'normalized closed contour')
  mode=12; call closed_case(1,'z**6 times normalized closed contour')
  previous=huge(1._nyq_dp)
  do j=1,size(radii)
    r=radii(j); call horizontal(r,gamma)
    mode=10; call run(); normalized=result
    mode=12; call run(); raw=result
    mode=13; call run(); zphase=result
    expected=-12*atan(r/gamma)
    call check(normalized%converged.and.raw%converged.and.zphase%converged,'normalization sampling converged')
    call check(abs(raw%phase-normalized%phase-expected)<1.e-10_nyq_dp,'raw sixth-power phase contribution')
    call check(abs(raw%phase-6*zphase%phase-normalized%phase)<1.e-10_nyq_dp,'continuous six-power correction')
    error=abs(raw%phase-normalized%phase+6*pi)
    call check(error<previous,'raw minus normalized tends to -6pi')
    previous=error
    write(*,'(a,f7.1,a,3f18.12)') 'normalization R=',r,' normalized/raw/corrected=', &
        normalized%phase,raw%phase,raw%phase-6*zphase%phase
  end do
  call check(error<0.0031_nyq_dp,'asymptotic shift is minus three windings')
  call check(abs(aimag(log(raw%endpoints(2)))-aimag(log(raw%endpoints(1))))<0.01_nyq_dp.and. &
      abs(raw%phase)>12._nyq_dp,'similar endpoint phases hide interior winding')

  ! Ordered retained diagnostics and explicit ASCII opt-in.
  mode=10; call horizontal(10._nyq_dp,gamma)
  call nyq_evaluate(evaluate,path,options,result,.true.)
  call check(allocated(result%z).and.result%converged,'optional samples retained')
  call nyq_accumulate(result%values,phase,status)
  call check(abs(phase-result%phase)<1.e-12_nyq_dp.and. &
      abs(result%cumulative_phase(size(result%z))-phase)<1.e-12_nyq_dp,'sample phase agrees with result')
  call check(all(real(result%z(2:),nyq_dp)>real(result%z(:size(result%z)-1),nyq_dp)), &
      'open samples in geometric order')
  call nyq_write_ascii('samples.dat',result,status)
  call check(status==0,'ASCII output success')
  open(newunit=unitno,file='samples.dat',status='old')
  lines=0
  do
    read(unitno,'(a)',iostat=ios) line
    if (ios/=0) exit
    lines=lines+1
  end do
  close(unitno,status='delete')
  call check(lines==size(result%z)+1,'ASCII row count')
  options%initial_intervals=1; mode=0
  call rectangle(-1._nyq_dp,1._nyq_dp,0.5_nyq_dp,1.5_nyq_dp)
  call run()
  ! 3 passes, 1/2/4 intervals per edge: vertices reused, closure needs no evaluation.
  call check(result%evaluations==8*(1+2+4),'no duplicate rectangle corner/closure evaluations')
  options=default_options
  call nyq_rectangle(1._nyq_dp,-1._nyq_dp,0._nyq_dp,1._nyq_dp,path,status)
  call check(status==nyq_bad_input,'reversed bounds invalid')
  call nyq_horizontal(0._nyq_dp,1._nyq_dp,real(bad,nyq_dp),path,status)
  call check(status==nyq_bad_input,'nonfinite bounds invalid')
  call nyq_evaluate(evaluate,path,options,result)
  call check(result%status==nyq_bad_input.and.result%evaluations==0,'unconstructed path invalid')
  call horizontal(1._nyq_dp,gamma); options%phase_limit=-1
  call run()
  call check(result%status==nyq_bad_input.and.result%evaluations==0,'invalid options')
  write(*,'(a,i0,a,i0)') 'CHECKS ',checks,' FAILURES ',failures
  if (failures/=0) stop 1
contains
  subroutine check(condition,label)
    logical, intent(in) :: condition
    character(*), intent(in) :: label
    checks=checks+1
    if (.not.condition) then
      failures=failures+1
      write(*,'(a)') 'FAIL: '//label
    end if
  end subroutine
  subroutine rectangle(a,b,c,e)
    real(nyq_dp), intent(in) :: a,b,c,e
    call nyq_rectangle(a,b,c,e,path,status)
    call check(status==nyq_ok,'rectangle construction')
  end subroutine
  subroutine horizontal(radius,height)
    real(nyq_dp), intent(in) :: radius,height
    call nyq_horizontal(-radius,radius,height,path,status)
    call check(status==nyq_ok,'horizontal construction')
  end subroutine
  subroutine run()
    calls=0
    call nyq_evaluate(evaluate,path,options,result)
    call check(calls==result%evaluations,'exact evaluator count')
    call check(.not.allocated(result%z),'samples opt-in')
    if (.not.result%converged) call check(.not.result%integer_accepted,'failure never accepts integer')
  end subroutine
  subroutine closed_case(winding,label)
    integer, intent(in) :: winding
    character(*), intent(in) :: label
    call run()
    call check(result%converged.and.result%integer_accepted.and.result%winding==winding,label)
    write(*,'(a,a,a,i3,a,i7,a,i2,a,i7,a,f8.5)') 'closed ',label,' W=',result%winding, &
        ' evals=',result%evaluations,' passes=',result%passes,' refine=',result%refinements, &
        ' max_dphi=',result%max_increment
  end subroutine
  real(nyq_dp) function factor_phase(a,radius,height) result(p)
    real(nyq_dp), intent(in) :: a,radius,height
    ! Phase of x+i(height-a), traversed left to right, without principal endpoint subtraction.
    if (height>a) then
      p=-2*atan(radius/(height-a))
    else
      p=2*atan(radius/(a-height))
    end if
  end function
  real(nyq_dp) function rational_phase(a,b,radius,height) result(p)
    real(nyq_dp), intent(in) :: a,b,radius,height
    p=factor_phase(a,radius,height)-factor_phase(b,radius,height)
  end function
end program
