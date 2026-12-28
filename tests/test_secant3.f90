program test_secant3
 use ALPS_secant3
 use,intrinsic :: ieee_arithmetic
 implicit none
 type(s3_options) :: o,bad
 type(s3_context) :: c
 type(s3_result) :: r
 complex(s3_dp) :: root,z,probe_root
 integer :: mode,checks,failures
 root=cmplx(.2d0,.1d0,s3_dp);mode=1;checks=0;failures=0
 call check(s3_valid_options(o),'defaults_valid')
 bad=o;bad%scale_floor=0;call check(.not.s3_valid_options(bad),'reject_zero_scale')
 bad=o;bad%atol=-1;call check(.not.s3_valid_options(bad),'reject_negative_tolerance')
 bad=o;bad%atol=ieee_value(1.d0,ieee_quiet_nan);call check(.not.s3_valid_options(bad),'reject_nan')
 bad=o;bad%consecutive=0;call check(.not.s3_valid_options(bad),'reject_zero_consecutive')
 bad=o;bad%bracket_fraction=2;call check(.not.s3_valid_options(bad),'reject_bad_fraction')
 c=s3_context();z=cmplx(.4d0,.3d0,s3_dp)
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(r%accepted%valid.and.abs(r%returned%z-root)<1.d-13,'generic_known_simple_root')
 call check(abs(f(r%returned%z)-r%returned%f)==0,'coherent_return')
 call check(abs(r%returned%f)<=abs(r%minimum%f),'retain_acceptable_best')
 call s3_refine(f,root+1.d-3,1.d-5,1.d-14,1,o,c,r)
 call check(r%accepted%valid.and.r%iterations==1,'accept_final_iteration')
 call s3_refine(f,cmplx(0.d0,0.d0,s3_dp),0.d0,1.d-14,50,o,c,r)
 call check(r%accepted%valid,'distinct_initialization_at_zero')
 mode=2
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(.not.r%accepted%valid.and.r%status=='derivative_unresolved','identical_determinants_no_reset')
 call check(r%derivative_evaluations<=36,'bounded_derivative_cost')
 mode=3
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(r%accepted%valid.and.abs(r%returned%z-root)<2.d-7,'multiple_root_residual_accuracy')
 call check(abs(f(r%minimum%z)-r%minimum%f)==0,'multiple_root_coherent_minimum')
 mode=4
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(r%status=='nonfinite'.and..not.r%accepted%valid,'nonfinite_callback')
 mode=1;bad=o;bad%atol=1.d-30;bad%rtol=0
 call s3_refine(f,root,1.d-5,1.d-14,50,bad,c,r)
 call check(r%tolerance_unrepresentable,'flag_subrepresentable_tolerance')
 c=s3_context(.true.,-1.d0,1.d0,.09d0,.11d0,1.d-8)
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(r%accepted%valid,'target_context_acceptance')
 c%gamma_lower=.2d0;c%gamma_upper=.3d0
 call check(.not.s3_legacy_pass(r%returned,1.d-14,c),'reject_out_of_bracket')
 c%gamma_lower=-.2d0;c%gamma_upper=0;root=cmplx(.2d0,-.1d0,s3_dp)
 r%returned%z=root;r%returned%f=0;r%returned%valid=.true.
 call check(.not.s3_legacy_pass(r%returned,1.d-14,c),'reject_damped_root')
 c%gamma_lower=.09d0;c%gamma_upper=.11d0;c%real_min=1;c%real_max=2
 root=cmplx(.2d0,.1d0,s3_dp);r%returned%z=root
 call check(.not.s3_legacy_pass(r%returned,1.d-14,c),'reject_wrong_domain')
 c=s3_context();mode=5
 call s3_refine(f,root+cmplx(1.d-8,1.d-8,s3_dp),1.d-5,1.d-14,50,o,c,r)
 call check(.not.r%accepted%valid,'noisy_floor_not_accepted')
 call check(r%derivative_evaluations<=36,'noisy_derivative_cost_bound')
 call check(r%frequency_converged.or.r%status=='stagnated_or_cycling'.or. &
      r%status=='safeguard_exhausted'.or.r%status=='derivative_unresolved','noisy_honest_status')
 mode=6
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(.not.r%accepted%valid.and..not.r%frequency_converged,'flat_nonroot_not_converged')
 mode=7
 call s3_refine(f,cmplx(.2d0,0.d0,s3_dp),1.d-5,1.d-14,50,o,c,r)
 call check(.not.r%frequency_converged.and..not.r%accepted%valid,'directionally_inconsistent_derivative_rejected')
 call check(r%derivative_evaluations>0.and.r%derivative_evaluations<=36,'failed_directional_probe_bounded')
 mode=8;bad=o;bad%atol=1.d-30;bad%rtol=0
 call s3_refine(f,cmplx(1.4d0,0.d0,s3_dp),1.d-5,1.d-30,50,bad,c,r)
 call check(.not.r%accepted%valid.and..not.r%frequency_converged,'rounded_stagnation_not_convergence')
 call check(r%status=='stagnated_or_cycling','explicit_stagnation_status')
 mode=9;z=root;probe_root=z+abs(z)*1.d-4
 call s3_refine(f,z,1.d-5,1.d-14,50,o,c,r)
 call check(r%accepted%valid.and.r%returned%z==probe_root,'acceptable_probe_retained_after_later_evaluations')
 call check(r%returned%f==f(r%returned%z),'retained_probe_pair_coherent')
 write(*,'(a,i0,a,i0)') 'SUMMARY checks=',checks,' failures=',failures
 if(failures/=0) stop 1
contains
 function f(z) result(value)
  complex(s3_dp),intent(in) :: z
  complex(s3_dp) :: value
  select case(mode)
  case(1);value=z-root
  case(2);value=1
  case(3);value=(z-root)**2
  case(4);value=cmplx(ieee_value(1.d0,ieee_quiet_nan),0.d0,s3_dp)
  case(5);value=z-root+cmplx(1.d-12*sign(1.d0,sin(1.d16*real(z))),1.d-12,s3_dp)
  case(6);value=1.d0+z*1.d-300
  case(7);value=cmplx(1.d0,aimag(z),s3_dp)
  case(8);value=z*z-2.d0
  case(9)
   value=1
   if(z==probe_root) value=0
  end select
 end function
 subroutine check(condition,label)
  logical,intent(in) :: condition
  character(*),intent(in) :: label
  checks=checks+1
  if(.not.condition) failures=failures+1
  write(*,'(a,1x,l1)') trim(label),condition
 end subroutine
end program
