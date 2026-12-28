! Optional safeguarded frequency refiner. Existing methods are independent.
module ALPS_secant3
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  integer, parameter, public :: s3_dp=kind(1.d0)
  type, public :: s3_options
    real(s3_dp) :: atol=1.d-12,rtol=1.d-10,scale_floor=1.d-4,bracket_fraction=1.d-2
    integer :: consecutive=2
  end type
  type, public :: s3_context
    logical :: targeted=.false.
    real(s3_dp) :: real_min=0,real_max=0,gamma_lower=0,gamma_upper=0,slack=0
  end type
  type, public :: s3_pair
    complex(s3_dp) :: z=0,f=0
    real(s3_dp) :: error=huge(1.d0)
    logical :: valid=.false.,reliable=.false.
  end type
  type, public :: s3_result
    type(s3_pair) :: current,minimum,best_frequency,accepted,returned
    character(32) :: status='not_started'
    integer :: iterations=0,evaluations=0,derivative_evaluations=0,derivative_rounds=0
    integer :: backtracks=0,consecutive=0
    logical :: frequency_converged=.false.,tolerance_unrepresentable=.false.
    real(s3_dp) :: tolerance=0,calculated_step=0,actual_step=0
  end type
  abstract interface
    function s3_function(z) result(f)
      import s3_dp
      complex(s3_dp),intent(in) :: z
      complex(s3_dp) :: f
    end function
    subroutine s3_observer(iter,z,f,step,error,reliable,kind,bestz,bestf)
      import s3_dp
      integer,intent(in) :: iter
      complex(s3_dp),intent(in) :: z,f,bestz,bestf
      real(s3_dp),intent(in) :: step,error
      logical,intent(in) :: reliable
      character(*),intent(in) :: kind
    end subroutine
  end interface
  public :: s3_refine,s3_valid_options,s3_legacy_pass,s3_finite
contains
  logical function s3_finite(z)
    complex(s3_dp),intent(in) :: z
    s3_finite=all(ieee_is_finite([real(z),aimag(z)]))
  end function
  logical function s3_valid_options(o)
    type(s3_options),intent(in) :: o
    s3_valid_options=all(ieee_is_finite([o%atol,o%rtol,o%scale_floor,o%bracket_fraction])).and. &
      o%atol>=0.and.o%rtol>=0.and.(o%atol>0.or.o%rtol>0).and.o%scale_floor>0.and. &
      o%bracket_fraction>0.and.o%bracket_fraction<=1.and.o%consecutive>=1
  end function
  logical function s3_legacy_pass(p,threshold,c)
    type(s3_pair),intent(in) :: p
    real(s3_dp),intent(in) :: threshold
    type(s3_context),intent(in) :: c
    real(s3_dp) :: rt
    s3_legacy_pass=.false.
    if(.not.p%valid) return
    if(abs(p%f)>threshold) return
    if(c%targeted) then
      rt=64*epsilon(1.d0)*max(1.d0,abs(c%real_min),abs(c%real_max))
      if(real(p%z)<c%real_min-rt.or.real(p%z)>c%real_max+rt.or.aimag(p%z)<=0) return
      if(aimag(p%z)<c%gamma_lower-c%slack.or.aimag(p%z)>c%gamma_upper+c%slack) return
    endif
    s3_legacy_pass=.true.
  end function
  subroutine s3_refine(func,seed,prec,threshold,limit,o,c,r,observe)
    procedure(s3_function) :: func
    complex(s3_dp),intent(in) :: seed
    real(s3_dp),intent(in) :: prec,threshold
    integer,intent(in) :: limit
    type(s3_options),intent(in) :: o
    type(s3_context),intent(in) :: c
    type(s3_result),intent(out) :: r
    procedure(s3_observer),optional :: observe
    type(s3_pair) :: previous,p,trial
    complex(s3_dp) :: step,slope,deriv,deriv_z,ztrial,history(4)
    real(s3_dp) :: scale,den_scale,alpha,full_step,history_distance
    integer :: it,b,j,nh,stalls
    logical :: slope_ok,deriv_ok,need_derivative,cycle,usable
    r=s3_result();deriv_ok=.false.;deriv=0;deriv_z=0;nh=0;stalls=0;history=seed
    if(.not.s3_valid_options(o).or.limit<1.or..not.s3_finite(seed)) then
      r%status='invalid_configuration';r%returned%z=seed;return
    endif
    if(c%targeted) then
      if(c%gamma_upper<=c%gamma_lower.or.c%real_max<=c%real_min) then
        r%status='invalid_context';r%returned%z=seed;return
      endif
    endif
    call evaluate(seed,p)
    if(.not.p%valid) then
      r%status='nonfinite';r%returned=p;return
    endif
    call tolerance(p%z)
    call emit(0,p,0.d0,'initial')
    if(r%accepted%valid) then
      r%status='legacy_residual';call finish();return
    endif
    ztrial=seed*(1.d0-prec)
    if(ztrial==seed) ztrial=seed+cmplx(max(abs(prec),sqrt(epsilon(1.d0)))* &
         max(abs(seed),o%scale_floor),0.d0,s3_dp)
    if(ztrial==seed) ztrial=cmplx(nearest(real(seed),1.d0),aimag(seed),s3_dp)
    call evaluate(ztrial,previous)
    if(.not.previous%valid) then
      r%status='nonfinite_initialization';call finish();return
    endif
    do it=1,limit
      r%iterations=it;call tolerance(p%z);scale=max(abs(p%z),o%scale_floor)
      slope_ok=.false.;step=0
      den_scale=max(abs(p%f),abs(previous%f),tiny(1.d0))
      if(p%z/=previous%z.and.abs(p%f-previous%f)>32*epsilon(1.d0)*den_scale) then
        slope=(p%f-previous%f)/(p%z-previous%z)
        slope_ok=s3_finite(slope).and.abs(slope)>tiny(1.d0)
        if(slope_ok) step=-p%f/slope
      endif
      if(.not.s3_finite(step)) slope_ok=.false.
      need_derivative=.not.slope_ok.or.abs(step)<=16*r%tolerance.or.stalls>0
      if(deriv_ok) then
        if(abs(p%z-deriv_z)>1.d-4*scale) deriv_ok=.false.
      endif
      if(need_derivative.and..not.deriv_ok.and.r%derivative_rounds<3) then
        call derivative(p,deriv,deriv_ok)
        deriv_z=p%z
      endif
      call assess(p)
      if(r%accepted%valid) then
        r%status='legacy_residual';exit
      endif
      if(.not.slope_ok) then
        if(.not.deriv_ok) then
          r%status='derivative_unresolved';exit
        endif
        step=-p%f/deriv
      endif
      if(.not.s3_finite(step)) then
        r%status='nonfinite_update';exit
      endif
      full_step=abs(step);r%calculated_step=full_step
      if(full_step>0.25d0*scale) step=step*((0.25d0*scale)/full_step)
      alpha=1.d0;usable=.false.
      do b=0,3
        ztrial=p%z+alpha*step
        usable=s3_finite(ztrial)
        if(c%targeted) usable=usable.and.real(ztrial)>=c%real_min.and. &
             real(ztrial)<=c%real_max.and.aimag(ztrial)>0
        if(usable) then
          if(ztrial==p%z) then
            trial=p
          else
            call evaluate(ztrial,trial)
          endif
          if(trial%valid) then
            call assess(trial)
            call emit(it,trial,abs(trial%z-p%z),'trial')
            if(abs(trial%f)<=4.d0*abs(p%f).or.r%accepted%valid) exit
          endif
        endif
        usable=.false.
        if(b<3) then
          alpha=alpha*0.5d0;r%backtracks=r%backtracks+1
        endif
      enddo
      if(.not.usable.or..not.trial%valid) then
        r%status='safeguard_exhausted';exit
      endif
      r%actual_step=abs(trial%z-p%z)
      cycle=.false.
      do j=1,nh
        history_distance=abs(trial%z-history(j))
        if(history_distance<=4*epsilon(1.d0)*scale.and.abs(trial%f)>=abs(p%f)) cycle=.true.
      enddo
      if(r%actual_step==0.or.cycle) then
        stalls=stalls+1
      else
        stalls=0
      endif
      if(r%actual_step<=r%tolerance.and.full_step<=r%tolerance.and. &
           trial%reliable.and.trial%error<=r%tolerance.and..not.r%tolerance_unrepresentable) then
        r%consecutive=r%consecutive+1
      else
        r%consecutive=0
      endif
      previous=p;p=trial;r%current=p
      nh=min(4,nh+1);history(2:4)=history(1:3);history(1)=p%z
      if(r%consecutive>=o%consecutive) r%frequency_converged=.true.
      if(r%accepted%valid) then
        r%status='legacy_residual';exit
      else if(r%frequency_converged) then
        r%status='frequency_converged';exit
      else if(stalls>=max(2,o%consecutive)) then
        r%status='stagnated_or_cycling';exit
      endif
      if(it==limit) r%status='iteration_limit'
    enddo
    call finish()
  contains
    subroutine tolerance(z)
      complex(s3_dp),intent(in) :: z
      r%tolerance=o%atol+o%rtol*max(abs(z),o%scale_floor)
      if(c%targeted) r%tolerance=min(r%tolerance,o%bracket_fraction*(c%gamma_upper-c%gamma_lower))
      r%tolerance_unrepresentable=r%tolerance<64*epsilon(1.d0)*max(abs(z),o%scale_floor)
    end subroutine
    subroutine evaluate(z,q)
      complex(s3_dp),intent(in) :: z
      type(s3_pair),intent(out) :: q
      q=s3_pair();q%z=z;q%f=func(z);r%evaluations=r%evaluations+1
      q%valid=s3_finite(z).and.s3_finite(q%f)
      if(.not.q%valid) return
      if(.not.r%minimum%valid) then
        r%minimum=q
      else if(abs(q%f)<abs(r%minimum%f)) then
        r%minimum=q
      endif
      if(s3_legacy_pass(q,threshold,c)) then
        if(.not.r%accepted%valid) then
          r%accepted=q
        else if(abs(q%f)<abs(r%accepted%f)) then
          r%accepted=q
        endif
      endif
    end subroutine
    subroutine assess(q)
      type(s3_pair),intent(inout) :: q
      if(.not.q%valid.or..not.deriv_ok) return
      if(abs(q%z-deriv_z)>1.d-4*max(abs(q%z),o%scale_floor)) return
      q%error=abs(q%f/deriv);q%reliable=ieee_is_finite(q%error)
      if(q%reliable) then
        if(.not.r%best_frequency%valid) then
          r%best_frequency=q
        else if(q%error<r%best_frequency%error) then
          r%best_frequency=q
        endif
      endif
    end subroutine
    subroutine derivative(q,d,ok)
      type(s3_pair),intent(in) :: q
      complex(s3_dp),intent(out) :: d
      logical,intent(out) :: ok
      type(s3_pair) :: probe
      complex(s3_dp) :: dr(3),di(3),values(4),locations(4)
      real(s3_dp) :: h,base_scale,agreement(3),change,weight
      integer :: k,l
      logical :: good(3)
      r%derivative_rounds=r%derivative_rounds+1;ok=.false.;d=0
      base_scale=max(abs(q%z),o%scale_floor);good=.false.
      do k=1,3
        h=base_scale*10.d0**(-3-k)
        if(c%targeted) h=min(h,0.25d0*aimag(q%z))
        if(h<=32*epsilon(1.d0)*base_scale) cycle
        locations=[q%z+h,q%z-h,q%z+cmplx(0.d0,h,s3_dp),q%z-cmplx(0.d0,h,s3_dp)]
        if(locations(1)==locations(2).or.locations(3)==locations(4)) cycle
        do l=1,4
          call evaluate(locations(l),probe);values(l)=probe%f
          call emit(r%iterations,probe,abs(locations(l)-q%z),'derivative')
          r%derivative_evaluations=r%derivative_evaluations+1
        enddo
        if(.not.all(ieee_is_finite([real(values),aimag(values)]))) cycle
        dr(k)=(values(1)-values(2))/(real(locations(1))-real(locations(2)))
        di(k)=(values(3)-values(4))/cmplx(0.d0,aimag(locations(3))-aimag(locations(4)),s3_dp)
        weight=max(abs(dr(k)),abs(di(k)),tiny(1.d0))
        agreement(k)=abs(dr(k)-di(k))/weight
        good(k)=s3_finite(dr(k)).and.s3_finite(di(k)).and.agreement(k)<1.d-3
      enddo
      do k=1,2
        if(.not.(good(k).and.good(k+1))) cycle
        change=abs(dr(k)-dr(k+1))/max(abs(dr(k)),abs(dr(k+1)),tiny(1.d0))
        if(change>1.d-2) cycle
        d=0.5d0*(dr(k+1)+di(k+1));ok=s3_finite(d).and.abs(d)>tiny(1.d0)
        if(ok) return
      enddo
    end subroutine
    subroutine emit(iter,q,actual,kind)
      integer,intent(in) :: iter
      type(s3_pair),intent(in) :: q
      real(s3_dp),intent(in) :: actual
      character(*),intent(in) :: kind
      if(present(observe)) call observe(iter,q%z,q%f,actual,q%error,q%reliable,kind,r%minimum%z,r%minimum%f)
    end subroutine
    subroutine finish()
      r%current=p
      if(r%accepted%valid) then
        r%returned=r%accepted
      else if(r%frequency_converged.and.r%best_frequency%valid) then
        r%returned=r%best_frequency
      else
        r%returned=r%minimum
      endif
      call assess(r%returned)
      call tolerance(r%returned%z)
      call emit(r%iterations,r%returned,r%actual_step,'returned')
    end subroutine
  end subroutine
end module ALPS_secant3
