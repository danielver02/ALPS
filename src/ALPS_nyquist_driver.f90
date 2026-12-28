! MPI/ALPS adapter for the independent scalar winding kernel.
module alps_nyquist_driver
  use ALPS_nyquist
  use alps_nyquist_growth
  use alps_var, only: proc0, kperp,kpar,vA,nspec,ns,qs,ms,usebM,relativistic, &
       bMbetas,bMalphas,bMpdrifts,runname,foldername,unit_error,nproc,n_scan,scan,scan_option
  use alps_var, only: nperp,npar,arrayName,pp,f0,ACmethod,poly_kind,poly_order,poly_derivative_type,logfit, &
       positions_principal,n_resonance_interval,Tlim,Bessel_zero,nmax,density_int,current_int
  use alps_var, only: iproc,sproc,nlim,writeOut
  use alps_var, only: omi,omf,gami,gamf,nr,ni,loggridw,loggridg,determine_minima, &
       nroots,nroots_max,wroots,numroots,D_threshold
  use alps_fns, only: disp,scan_wavevector,update_scan_wavevector,map_search,refine_guess,calc_eigen, &
       count_targeted_disp,targeted_disp_calls,targeted_refinement_iterations,method3_context
  use alps_io, only: canonicalize_nyquist_grid
  use mpi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
  implicit none
  private
  public :: read_nyquist, run_nyquist, run_nyquist_scan
  public :: nyq_scan_coordinates
  public :: validate_nyquist_vdf
  type :: nyq_point_result
    real(nyq_dp) :: omega_bounds(2)=0
    type(nyq_result) :: initial
    type(nyq_growth_result) :: growth
    integer :: logical_requests=0,disp_calls=0,cache_hits=0,min_calls=0,max_calls=0
    real(nyq_dp) :: wall_seconds=0,determinant_seconds=0
  end type
  character(16) :: nyq_geometry='rectangle'
  real(nyq_dp) :: nyq_omega_min=0,nyq_omega_max=0,nyq_gamma_min=1.d-4,nyq_gamma_max=0
  character(16) :: nyq_omega_range_mode='fixed'
  real(nyq_dp) :: nyq_omega_linear=0.5d0,nyq_omega_quadratic=2.d0
  real(nyq_dp) :: nyq_omega_floor=5.44662309368d-3,nyq_omega_cap=2.d0
  real(nyq_dp) :: effective_omega_min,effective_omega_max
  type(nyq_options) :: nyq_sampling
  logical :: nyq_save_samples=.false.,nyq_normalize_rectangle=.false.
  logical :: nyq_find_max_growth=.false.,nyq_find_fastest_root=.false.,nyq_find_all_unstable_roots=.false.
  real(nyq_dp) :: nyq_growth_tolerance=1.d-4
  ! Zero preserves the two-map default; positive enables one final map.
  integer :: nyq_fastest_map_fallback_nr=0
  integer :: nyq_growth_max_iterations=32
  character(16) :: nyq_growth_spacing='linear'
  type(nyq_path) :: path
  integer, parameter :: command_stop=0,command_evaluate=1
  namelist /nyquist/ nyq_geometry,nyq_omega_min,nyq_omega_max,nyq_gamma_min,nyq_gamma_max, &
       nyq_omega_range_mode,nyq_omega_linear,nyq_omega_quadratic,nyq_omega_floor,nyq_omega_cap, &
       nyq_sampling,nyq_save_samples,nyq_normalize_rectangle,nyq_find_max_growth,nyq_find_fastest_root, &
       nyq_find_all_unstable_roots,nyq_fastest_map_fallback_nr, &
       nyq_growth_tolerance,nyq_growth_max_iterations,nyq_growth_spacing
contains
  subroutine read_nyquist
    ! Rank 0 only, after ordinary species input. No per-frequency initialization.
    integer :: u,ios,s
    logical :: exists
    character(1024) :: source
    character(512) :: message
    nyq_fastest_map_fallback_nr=0
    nyq_omega_range_mode='fixed'
    nyq_omega_linear=0.5d0; nyq_omega_quadratic=2.d0
    nyq_omega_floor=5.44662309368d-3; nyq_omega_cap=2.d0
    ! Fixed real bounds and the upper imaginary bound must be explicit; zero is a valid real bound.
    nyq_omega_min=ieee_value(0._nyq_dp,ieee_quiet_nan)
    nyq_omega_max=ieee_value(0._nyq_dp,ieee_quiet_nan)
    nyq_gamma_max=ieee_value(0._nyq_dp,ieee_quiet_nan)
    open(newunit=u,file=trim(foldername)//trim(runname)//'.in',status='old',action='read',iostat=ios)
    if (ios/=0) call input_error('Cannot open input for &nyquist.')
    read(u,nml=nyquist,iostat=ios,iomsg=message)
    close(u)
    if (ios/=0) call input_error('Cannot read required &nyquist: '//trim(message))
    if (.not.ieee_is_finite(nyq_growth_tolerance)) call input_error('nyq_growth_tolerance must be finite.')
    if (nyq_growth_tolerance<=0) call input_error('nyq_growth_tolerance must be strictly positive.')
    if (nyq_growth_max_iterations<1) call input_error('nyq_growth_max_iterations must be positive.')
    if (nyq_fastest_map_fallback_nr<0.or. &
        (nyq_fastest_map_fallback_nr>0.and.nyq_fastest_map_fallback_nr<=256).or. &
        nyq_fastest_map_fallback_nr>(huge(0)-32768)/96) &
        call input_error('nyq_fastest_map_fallback_nr must be 0 or >256, with map counts fitting an integer.')
    if (nyq_find_max_growth.and.trim(nyq_geometry)/='rectangle') &
        call input_error('Maximum-growth estimation requires nyq_geometry=rectangle.')
    if((nyq_find_fastest_root.or.nyq_find_all_unstable_roots).and..not.nyq_find_max_growth) &
        call input_error('Nyquist root identification requires nyq_find_max_growth=T.')
    if((nyq_find_fastest_root.or.nyq_find_all_unstable_roots).and.scan_option/=4.and.scan_option/=5) &
        call input_error('Nyquist root identification requires scan_option=4 or 5.')
    if (nyq_find_max_growth.and.nyq_growth_spacing/='linear'.and.nyq_growth_spacing/='log') &
        call input_error('nyq_growth_spacing must be linear or log.')
    if (.not.ieee_is_finite(nyq_gamma_min)) call input_error('nyq_gamma_min must be finite.')
    if (nyq_gamma_min<=0) call input_error('nyq_gamma_min must be strictly positive.')
    call prepare_frequency_window
    if ((scan_option==4.or.scan_option==5).and..not.path%closed) &
        call input_error('Nyquist line/plane scans require rectangle geometry.')
    if (.not.all(ieee_is_finite([kperp,kpar,vA]))) call input_error('Wavevector and vA must be finite.')
    if (kpar==0.or.vA<=0) call input_error('A2 requires kpar /= 0 and vA > 0.')
    if(any(relativistic)) call input_error('Nyquist requires relat=F for all species.')
    if (.not.all(ieee_is_finite(ns)).or..not.all(ieee_is_finite(qs)).or. &
        .not.all(ieee_is_finite(ms))) &
        call input_error('Species parameters must be finite.')
    if(any(ns<=0).or.any(ms<=0).or.any(qs==0)) &
        call input_error('Nyquist requires positive densities/masses and nonzero charges.')
    do s=1,nspec
      if(usebM(s)) then
        if(.not.all(ieee_is_finite([bMbetas(s),bMalphas(s),bMpdrifts(s)]))) &
            call input_error('Analytic species parameters must be finite.')
        if(bMbetas(s)<=0.or.bMalphas(s)<=0) call input_error('Nyquist requires warm analytic beta/anisotropy > 0.')
      else
        if(nyq_find_max_growth) call input_error('C1 numerical-VDF validation requires nyq_find_max_growth=F.')
        if(nperp<4.or.npar<4) call input_error('Numerical Nyquist requires nperp,npar >= 4.')
        if(ACmethod(s)<0.or.ACmethod(s)>2) call input_error('Unsupported numerical continuation method.')
        if(ACmethod(s)==2) then
          if(poly_kind(s)/=1.or.poly_order(s)<1) call input_error('Numerical method 2 requires valid Chebyshev input.')
        endif
        if(.not.all(ieee_is_finite([Tlim,Bessel_zero]))) call input_error('Numerical integration controls must be finite.')
        if(Tlim<0.or.Bessel_zero<=0.or.Bessel_zero>=1.or.positions_principal<1.or.n_resonance_interval<1) &
            call input_error('Invalid numerical resonance/Bessel controls.')
        write(source,'(3a,i0,a)') 'distribution/',trim(arrayName),'.',s,'.array'
        inquire(file=trim(source),exist=exists)
        if(.not.exists) call input_error('Missing numerical VDF: '//trim(source))
      endif
    enddo
  end subroutine

  subroutine prepare_frequency_window
    ! Rank zero owns contour construction. Freeze this state for one operation.
    integer :: code
    character(256) :: message
    call nyq_frequency_bounds(trim(nyq_omega_range_mode),trim(nyq_geometry),nyq_omega_min,nyq_omega_max, &
         kpar,kperp,nyq_omega_linear,nyq_omega_quadratic,nyq_omega_floor,nyq_omega_cap, &
         effective_omega_min,effective_omega_max,code,message)
    if(code/=nyq_ok) call input_error(trim(message))
    select case(trim(nyq_geometry))
    case('rectangle')
      call nyq_rectangle(effective_omega_min,effective_omega_max,nyq_gamma_min,nyq_gamma_max,path,code)
    case('horizontal')
      if (.not.ieee_is_finite(nyq_gamma_max)) nyq_gamma_max=0 ! unused; preserve horizontal default output
      call nyq_horizontal(effective_omega_min,effective_omega_max,nyq_gamma_min,path,code)
      if (nyq_normalize_rectangle) call input_error('nyq_normalize_rectangle applies only to rectangles.')
    case default
      call input_error('nyq_geometry must be rectangle or horizontal.')
    end select
    if (code/=nyq_ok) call input_error('Nyquist bounds must be finite and correctly ordered.')
  end subroutine prepare_frequency_window

  subroutine validate_nyquist_vdf
    ! Rank 0, immediately after the existing reader and before differentiation.
    ! Validate the uniform rectangular grids assumed by the existing integrator.
    integer :: s
    if(scan_option<3.or.scan_option>5) return
    do s=1,nspec
      if(usebM(s)) cycle
      if(.not.all(ieee_is_finite(f0(s,:,:))).or..not.all(ieee_is_finite(pp(s,:,:,:)))) &
          call input_error('Numerical VDF samples and coordinates must be finite.')
      if(any(f0(s,:,:)<0)) call input_error('Numerical VDF samples must be nonnegative.')
      if(.not.any(f0(s,:,:)>0)) call input_error('Numerical VDF must contain positive samples.')
      if(ACmethod(s)/=0.and.logfit(s).and.any(f0(s,:,:)<=0)) &
          call input_error('Log continuation requires strictly positive VDF samples.')
      call canonicalize_nyquist_grid(s)
    enddo
  end subroutine

  subroutine input_error(message)
    character(*), intent(in) :: message
    integer :: ierr
    write(*,'(a)') 'ERROR: '//message
    write(unit_error,'(a)') 'ERROR: '//message
    call mpi_abort(MPI_COMM_WORLD,31,ierr)
    error stop 'Invalid Nyquist input'
  end subroutine

  subroutine run_nyquist(operation_status,point,point_basename)
    integer, intent(out) :: operation_status
    type(nyq_point_result), intent(out), optional :: point
    character(*), intent(in), optional :: point_basename
    type(nyq_result) :: result
    type(nyq_growth_result) :: growth
    type(nyq_raw_cache) :: cache
    integer :: command, ierr, local_calls, min_calls, max_calls, u, ios, sample_ios, j, close_ios
    real(nyq_dp) :: started,elapsed,wall_seconds,sample_seconds,bottom_phase,other_phase,sample_started,driver_seconds
    real(nyq_dp) :: determinant_seconds,miss_started
    complex(nyq_dp) :: frequency,determinant
    logical :: normalized,have_closure,cache_active
    integer :: logical_requests,cache_hits,history_ios
    character(:), allocatable :: basename
    local_calls=0; operation_status=0; sample_ios=0; sample_seconds=0
    have_closure=.false.; bottom_phase=0; other_phase=0
    logical_requests=0; cache_hits=0; determinant_seconds=0; history_ios=0
    cache=nyq_raw_cache() ! Never carry values into a later operation/wavevector.
    cache_active=nyq_find_max_growth
    normalized=trim(nyq_geometry)=='horizontal'.or.nyq_normalize_rectangle
    if(writeOut.and..not.all(usebM)) then
      if(proc0) then
        write(*,'(a)') 'NYQUIST_WORKER rank=0 coordinator'
      else
        write(*,'(a,i0,a,i0,a,2(i0,1x),a,i0)') 'NYQUIST_WORKER rank=',iproc, &
          ' species=',sproc,' harmonics=',nlim,' nmax=',nmax(sproc)
      endif
    endif
    call mpi_barrier(MPI_COMM_WORLD,ierr)
    started=MPI_Wtime()
    if (proc0) then
      call prepare_frequency_window
      if (nyq_find_max_growth) then
        call nyq_growth_search(collective_evaluator,effective_omega_min,effective_omega_max,nyq_gamma_min,nyq_gamma_max, &
             nyq_sampling,nyq_growth_tolerance,nyq_growth_max_iterations,result,growth, &
             nyq_save_samples.or.nyq_normalize_rectangle,nyq_growth_spacing)
      else
        call nyq_evaluate(collective_evaluator,path,nyq_sampling,result, &
             nyq_save_samples.or.nyq_normalize_rectangle)
      endif
      ! Always release workers, including invalid values/options and exhausted budgets.
      command=command_stop
      call mpi_bcast(command,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    else
      do
        call mpi_bcast(command,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
        if (command==command_stop) exit
        call mpi_bcast(frequency,1,MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
        determinant=disp(frequency)
        local_calls=local_calls+1
      end do
    endif
    elapsed=MPI_Wtime()-started
    call mpi_allreduce(local_calls,min_calls,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,ierr)
    call mpi_allreduce(local_calls,max_calls,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,ierr)
    if(writeOut.and..not.all(usebM)) &
      write(*,'(a,i0,a,i0)') 'NYQUIST_CALLS rank=',iproc,' physical=',local_calls
    call mpi_allreduce(elapsed,wall_seconds,1,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
    if (proc0) then
      basename='solution/'//trim(runname)//'.nyquist'
      if(present(point_basename)) basename=point_basename
      open(newunit=u,file=basename//'.bounds',status='replace',action='write',iostat=ios)
      if(ios==0) then
        write(u,'(a)',iostat=ios) '# kperp kpar omega_min omega_max; k*d_ref, omega/|Omega_ref|'
        if(ios==0) write(u,'(4(es25.16e3,1x))',iostat=ios) &
             kperp,kpar,effective_omega_min,effective_omega_max
        close(u,iostat=close_ios)
        if(close_ios/=0) ios=close_ios
      endif
      if(ios/=0) operation_status=1
      if (allocated(result%z).and.path%closed.and.result%converged) then
        do j=1,size(result%z)
          if (result%z(j)==path%vertices(2)) then
            bottom_phase=result%cumulative_phase(j)
            other_phase=result%phase-bottom_phase
            have_closure=.true.
            exit
          endif
        end do
      endif
      if (nyq_save_samples) then
        sample_started=MPI_Wtime()
        call nyq_write_ascii(basename//'.samples',result,sample_ios)
        sample_seconds=MPI_Wtime()-sample_started
      endif
      if (nyq_find_max_growth.and..not.present(point)) call nyq_growth_history(basename//'.growth',growth,history_ios)
      driver_seconds=MPI_Wtime()-started
      if (min_calls/=max_calls.or.max_calls+cache_hits/=logical_requests.or.sample_ios/=0.or.history_ios/=0) &
          operation_status=1
      if (.not.result%converged) operation_status=1
      if (nyq_find_max_growth) then
        if (growth%logical_requests/=logical_requests) operation_status=1
        if (growth%status/=growth_ok.and.growth%status/=growth_no_roots) operation_status=1
      endif
      if(present(point)) then
        point%omega_bounds=[effective_omega_min,effective_omega_max]
        point%initial=result; point%growth=growth
        point%logical_requests=logical_requests; point%disp_calls=local_calls; point%cache_hits=cache_hits
        point%min_calls=min_calls; point%max_calls=max_calls
        point%wall_seconds=wall_seconds; point%determinant_seconds=determinant_seconds
      else
      call summary(6,ios)
      if (ios/=0) operation_status=1
      open(newunit=u,file=basename//'.summary',status='replace',action='write',iostat=ios)
      if (ios==0) then
        call summary(u,ios)
        close(u,iostat=close_ios)
        if (ios==0) ios=close_ios
      endif
      if (ios/=0) then
        write(*,'(a,i0)') 'ERROR: cannot write Nyquist summary; iostat=',ios
        operation_status=1
      endif
      endif
    endif
    call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  contains
    subroutine collective_evaluator(z,value,status)
      complex(nyq_dp), intent(in) :: z
      complex(nyq_dp), intent(out) :: value
      integer, intent(out) :: status
      integer :: request
      logical :: found
      logical_requests=logical_requests+1
      status=0; found=.false.
      if (cache_active) call nyq_cache_get(cache,z,value,found)
      if (found) then
        cache_hits=cache_hits+1
        if (normalized) call normalize(z,value,status)
        return ! Workers stay in the request loop; no communication on cache hits.
      endif
      miss_started=MPI_Wtime()
      request=command_evaluate
      call mpi_bcast(request,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      frequency=z
      call mpi_bcast(frequency,1,MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
      value=disp(z)
      local_calls=local_calls+1
      determinant_seconds=determinant_seconds+MPI_Wtime()-miss_started
      ! Pass invalid raw values unchanged to A1: do not conceal determinant failures.
      if (.not.all(ieee_is_finite([real(value,nyq_dp),aimag(value)]))) return
      if (max(abs(real(value,nyq_dp)),abs(aimag(value)))==0) return
      if (cache_active) call nyq_cache_put(cache,z,value,status)
      if (status/=0) return
      if (normalized) call normalize(z,value,status)
    end subroutine

    subroutine summary(out,output_status)
      integer, intent(in) :: out
      integer, intent(out) :: output_status
      integer :: s
      output_status=0
      write(unit=out,iostat=output_status,err=990,fmt='(a)') &
          'NYQUIST single-wavevector result (frequencies in reference gyrofrequency units)'
      write(unit=out,iostat=output_status,err=990,fmt='(a,a)') 'equilibrium_input=',trim(foldername)//trim(runname)//'.in'
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'kperp=',kperp
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'kpar=',kpar
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'vA_over_c=',vA
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'mpi_ranks=',nproc
      do s=1,nspec
        if(usebM(s)) then
          write(unit=out,iostat=output_status,err=990,fmt='(a,i0,a,6(es24.16,1x))') &
               'species_',s,'_n_q_m_beta_alpha_drift=',ns(s),qs(s),ms(s),bMbetas(s),bMalphas(s),bMpdrifts(s)
          write(out,'(a,i0,a)',iostat=output_status,err=990) 'species_',s,'_response=analytic_bimaxwellian'
        else
          write(out,'(a,i0,a,3(es24.16,1x))',iostat=output_status,err=990) &
              'species_',s,'_n_q_m=',ns(s),qs(s),ms(s)
          write(out,'(a,i0,a)',iostat=output_status,err=990) 'species_',s,'_response=numerical_VDF_validation'
          write(out,'(a,i0,3a,i0,a)',iostat=output_status,err=990) 'species_',s,'_vdf_source=distribution/', &
              trim(arrayName),'.',s,'.array'
          write(out,'(a,i0,a,2(i0,1x))',iostat=output_status,err=990) 'species_',s,'_grid_intervals=',nperp,npar
          write(out,'(a,i0,a,4(es24.16,1x))',iostat=output_status,err=990) 'species_',s,'_momentum_bounds=', &
              minval(pp(s,:,:,1)),maxval(pp(s,:,:,1)),minval(pp(s,:,:,2)),maxval(pp(s,:,:,2))
          write(out,'(a,i0,a,4(i0,1x),l1)',iostat=output_status,err=990) &
              'species_',s,'_AC_kind_order_derivative_log=',ACmethod(s),poly_kind(s),poly_order(s),poly_derivative_type(s),logfit(s)
          write(out,'(a,i0,a,i0,2(1x,es24.16),2(1x,i0))',iostat=output_status,err=990) &
              'species_',s,'_harmonic_limit_Tlim_Bessel_window_subintervals=',nmax(s),Tlim,Bessel_zero, &
              positions_principal,n_resonance_interval
          write(out,'(a,i0,a,2(es24.16,1x))',iostat=output_status,err=990) &
              'species_',s,'_density_integral_current=',density_int(s),current_int(s)
        endif
        write(out,'(a,i0,a,l1)',iostat=output_status,err=990) 'species_',s,'_relativistic=',relativistic(s)
      enddo
      write(unit=out,iostat=output_status,err=990,fmt='(a,a)') 'geometry=',trim(nyq_geometry)
      write(unit=out,iostat=output_status,err=990,fmt='(a,4(es24.16,1x))') 'omega_min_max_gamma_min_max=', &
           effective_omega_min,effective_omega_max,nyq_gamma_min,nyq_gamma_max
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'normalized_determinant=',normalized
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'status=',result%status
      select case(result%status)
      case(nyq_ok)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'status_description=sampling converged on prescribed finite path'
      case(nyq_bad_input)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'status_description=invalid path or sampling controls'
      case(nyq_bad_value)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'status_description=zero or nonfinite determinant value'
      case(nyq_evaluator_failed)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'status_description=evaluator failure; code 101: normalization range; code 102: cache allocation'
      case(nyq_budget)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'status_description=total evaluation budget exhausted'
      case(nyq_depth)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'status_description=refinement depth or coordinate resolution exhausted'
      case(nyq_no_agreement)
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'status_description=global sampling passes or integer consistency did not agree'
      end select
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'evaluator_status=',result%evaluator_status
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'sampling_converged=',result%converged
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'integer_accepted=',result%integer_accepted
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'total_phase=',result%phase
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'phase_over_2pi=',result%raw_winding
      if (result%converged) then
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'phase_scope=complete prescribed finite path'
      else
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'phase_scope=unaccepted latest path or partial prefix; endpoints may not reach requested bounds'
      endif
      if (result%integer_accepted) then
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'accepted_winding=',result%winding
        if(all(usebM)) then
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'interpretation=roots within stated finite rectangle (warm analytic response, no upper poles)'
        else
          write(out,'(a)',iostat=output_status,err=990) &
              'interpretation=accepted numerical boundary winding; physical root count requires VDF/continuity convergence'
        endif
      else
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'accepted_winding=NONE'
      endif
      if (.not.path%closed) then
        write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'asymptotic_closure=UNVERIFIED; finite-interval phase is not an instability count'
      endif
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'disp_calls=',local_calls
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'logical_requests=',logical_requests
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'initial_logical_requests=',result%evaluations
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'cache_enabled=',cache_active
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'cache_hits=',cache_hits
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'cache_misses=',local_calls
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') &
          'cache_hit_fraction=',real(cache_hits,nyq_dp)/real(max(1,logical_requests),nyq_dp)
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'determinant_seconds=',determinant_seconds
      write(unit=out,iostat=output_status,err=990,fmt='(a,2(i0,1x))') 'rank_calls_min_max=',min_calls,max_calls
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'wall_seconds=',wall_seconds
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'driver_seconds_before_summary=',driver_seconds
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'sample_output_seconds=',sample_seconds
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'sample_output_enabled=',nyq_save_samples
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'sample_output_iostat=',sample_ios
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'passes=',result%passes
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'refinements=',result%refinements
      write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'deepest_level=',result%deepest_level
      write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'max_increment=',result%max_increment
      write(unit=out,iostat=output_status,err=990,fmt='(a,2(es24.16,1x))') 'endpoint_first=',result%endpoints(1)
      write(unit=out,iostat=output_status,err=990,fmt='(a,2(es24.16,1x))') 'endpoint_last=',result%endpoints(2)
      if (allocated(result%pass_phases)) &
          write(unit=out,iostat=output_status,err=990,fmt='(a,*(es24.16,1x))') 'pass_phases=',result%pass_phases(:result%passes)
      if (have_closure) then
        write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'bottom_phase=',bottom_phase
        write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'other_three_phase=',other_phase
      endif
      write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'growth_requested=',nyq_find_max_growth
      if (nyq_find_max_growth) then
        write(unit=out,iostat=output_status,err=990,fmt='(a)') 'status_scope=initial contour; growth_status is overall search'
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_status=',growth%status
        write(unit=out,iostat=output_status,err=990,fmt='(a,a)') 'growth_spacing=',trim(nyq_growth_spacing)
        write(unit=out,iostat=output_status,err=990,fmt='(a,2(es24.16,1x))') &
            'growth_original_gamma_bounds=',nyq_gamma_min,nyq_gamma_max
        write(unit=out,iostat=output_status,err=990,fmt='(a,a)') &
            'growth_status_description=',trim(nyq_growth_status_text(growth%status))
        if (result%integer_accepted) then
          write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_initial_winding=',result%winding
        else
          write(unit=out,iostat=output_status,err=990,fmt='(a)') 'growth_initial_winding=NONE'
        endif
        write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'growth_tolerance=',nyq_growth_tolerance
        if (nyq_growth_spacing=='log') then
          write(unit=out,iostat=output_status,err=990,fmt='(a)') 'growth_tolerance_type=relative'
        else
          write(unit=out,iostat=output_status,err=990,fmt='(a)') 'growth_tolerance_type=absolute'
        endif
        write(unit=out,iostat=output_status,err=990,fmt='(a,a)') 'growth_history_file=',basename//'.growth'
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_failure_A1_status=',growth%failure_status
        write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'growth_converged=',growth%converged
        write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'growth_no_roots=',growth%no_roots
        write(unit=out,iostat=output_status,err=990,fmt='(a,l1)') 'growth_bracket_valid=',growth%bracket_valid
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_iterations=',growth%iterations
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_attempts=',growth%attempts
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_total_passes=',growth%passes
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_total_refinements=',growth%refinements
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_max_depth=',growth%depth
        write(unit=out,iostat=output_status,err=990,fmt='(a,i0)') 'growth_history_iostat=',history_ios
        if (growth%no_roots) write(unit=out,iostat=output_status,err=990,fmt='(a)') &
            'growth_interpretation=no roots above selected lower boundary within stated frequency domain'
        if (growth%bracket_valid) then
          write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'growth_lower=',growth%lower
          write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'growth_upper=',growth%upper
          write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') 'growth_width=',growth%upper-growth%lower
          write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') &
              'growth_relative_width=',nyq_growth_relative_width(growth%lower,growth%upper)
        endif
        if (growth%converged) then
          write(unit=out,iostat=output_status,err=990,fmt='(a,es24.16)') &
              'growth_midpoint_estimate=',0.5_nyq_dp*growth%lower+0.5_nyq_dp*growth%upper
          write(unit=out,iostat=output_status,err=990,fmt='(a)') &
              'growth_interpretation=maximum growth bracket within input real-frequency and upper-growth bounds; not a root'
        else
          write(unit=out,iostat=output_status,err=990,fmt='(a)') 'growth_midpoint_estimate=NONE'
        endif
      endif
      write(unit=out,nml=nyquist,iostat=output_status,err=990)
990   continue
    end subroutine
  end subroutine

  subroutine nyq_scan_coordinates(plane,coordinates,segments,indices)
    ! Rank-0 coordinate preflight only. No determinant calls or MPI scheduling.
    logical, intent(in) :: plane
    real(nyq_dp), allocatable, intent(out) :: coordinates(:,:)
    integer, allocatable, intent(out) :: segments(:),indices(:,:)
    real(nyq_dp) :: original(2),base(2),theta,magnitude,theta_inner,magnitude_inner,delta
    integer :: count,s,q,r,j,nouter,ninner,ios
    original=[kperp,kpar]
    if(plane) then
      if(n_scan/=2) call input_error('scan_option=5 requires n_scan=2.')
      if(any(scan%type_s<1).or.any(scan%type_s>4).or.scan(1)%type_s==scan(2)%type_s) &
          call input_error('Nyquist plane requires two different scan types in 1..4.')
      if(any(scan%n_out==huge(count))) call input_error('Too many Nyquist grid points.')
      nouter=scan(1)%n_out+1; ninner=scan(2)%n_out+1
      if(nouter>huge(count)/ninner) call input_error('Too many Nyquist grid points.')
      count=nouter*ninner
    else
      count=1
      do s=1,n_scan
        if(scan(s)%n_out>huge(count)-count) call input_error('Too many Nyquist scan points.')
        count=count+scan(s)%n_out
      enddo
    endif
    allocate(coordinates(2,count),segments(count),indices(2,count),stat=ios)
    if(ios/=0) call input_error('Cannot allocate Nyquist wavevector path.')
    indices=0
    if(plane) then
      theta=atan(original(1)/original(2)); magnitude=sqrt(original(1)**2+original(2)**2)
      j=0
      do q=0,scan(1)%n_out
        kperp=original(1); kpar=original(2)
        call scan_wavevector(1,q*scan(1)%n_res,original(1),original(2),theta,magnitude,delta)
        call validate_coordinate
        base=[kperp,kpar]
        theta_inner=atan(base(1)/base(2)); magnitude_inner=sqrt(base(1)**2+base(2)**2)
        do r=0,scan(2)%n_out
          kperp=base(1); kpar=base(2)
          call scan_wavevector(2,r*scan(2)%n_res,base(1),base(2),theta_inner,magnitude_inner,delta)
          call validate_coordinate
          j=j+1; coordinates(:,j)=[kperp,kpar]
          segments(j)=q+1; indices(:,j)=[q+1,r+1]
        enddo
      enddo
    else
      coordinates(:,1)=original; segments(1)=1; j=1
      do s=1,n_scan
        base=[kperp,kpar]
        theta=atan(base(1)/base(2)); magnitude=sqrt(base(1)**2+base(2)**2)
        do q=1,scan(s)%n_out
          call scan_wavevector(s,q*scan(s)%n_res,base(1),base(2),theta,magnitude,delta)
          call validate_coordinate
          j=j+1; coordinates(:,j)=[kperp,kpar]; segments(j)=s
        enddo
      enddo
    endif
    kperp=original(1); kpar=original(2)
  contains
    subroutine validate_coordinate
      if(.not.all(ieee_is_finite([kperp,kpar]))) call input_error('Nonfinite scan wavevector.')
      if(kperp<0.or.kpar==0) call input_error('Nyquist scan requires kperp >= 0 and kpar /= 0.')
    end subroutine
  end subroutine nyq_scan_coordinates

  subroutine run_nyquist_scan(operation_status,shared_initialization_seconds)
    use, intrinsic :: iso_fortran_env, only: output_unit
    integer, intent(out) :: operation_status
    real(nyq_dp), intent(in) :: shared_initialization_seconds
    type(nyq_point_result) :: point
    real(nyq_dp), allocatable :: coordinates(:,:)
    integer, allocatable :: segments(:),indices(:,:)
    real(nyq_dp) :: pair(2),update_started,update_seconds
    real(nyq_dp) :: started,nan,lo,hi,mid,width,relative_width,initialization_seconds
    integer :: count,j,u,v,w,ios,close_ios,ierr,point_status,gstatus
    integer :: positive,zero,unresolved,growth_success,growth_failed,total_calls,rebuilds,passes,refinements,depth,iterations
    integer :: negative,growth_search_failed
    integer :: best_index,ambiguous_points,unqualified_points
    real(nyq_dp) :: best_mid,tie_tolerance
    real(nyq_dp), allocatable :: qualified_mid(:)
    type(nyq_point_result) :: best_point
    real(nyq_dp) :: best_pair(2)
    logical :: find_root,all_roots,write_fastest,scan_was_complete
    character(32) :: winding,tag
    character(:), allocatable :: basename
    character(:), allocatable :: index_header
    character(3) :: row_advance
    logical :: rebuild,scan_open,data_open,plane
    operation_status=0; count=0
    positive=0; zero=0; unresolved=0; growth_success=0; growth_failed=0; total_calls=0; rebuilds=0
    negative=0; growth_search_failed=0; scan_open=.false.; data_open=.false.
    plane=scan_option==5; index_header=''; row_advance='yes'
    find_root=.false.; all_roots=.false.; write_fastest=.false.; best_index=0; best_mid=-huge(1._nyq_dp)
    best_pair=0; ambiguous_points=0; unqualified_points=0
    if(proc0) find_root=nyq_find_fastest_root.or.nyq_find_all_unstable_roots
    if(plane) then
      index_header=' outer_index inner_index'; row_advance='no'
    endif
    nan=ieee_value(0._nyq_dp,ieee_quiet_nan)
    started=MPI_Wtime()
    if(proc0) then
      call nyq_scan_coordinates(plane,coordinates,segments,indices)
      count=size(segments)
      if(find_root) then
        allocate(qualified_mid(count))
        qualified_mid=nan
      endif
      basename='solution/'//trim(runname)//'.nyquist'
      open(newunit=u,file=basename//'.scan',status='replace',action='write',iostat=ios)
      scan_open=ios==0
      if(ios==0) then
        open(newunit=v,file=basename//'.dat',status='replace',action='write',iostat=ios)
        data_open=ios==0
      endif
      if(ios==0) then
        call scan_headers(u,v,ios)
      endif
      if(ios/=0) then
        if(scan_open) close(u,iostat=close_ios)
        if(data_open) close(v,iostat=close_ios)
        write(*,'(a)') 'ERROR: cannot initialize Nyquist scan output files.'
        operation_status=1
      endif
    endif
    ! Reuse the existing scan-start broadcast; the default path sends exactly zero.
    if(proc0.and.operation_status==0.and.find_root) then
      operation_status=10
      if(nyq_find_all_unstable_roots) operation_status=11
      if(nyq_find_all_unstable_roots.and.nyq_find_fastest_root) operation_status=12
    endif
    call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    find_root=operation_status==10.or.operation_status==11.or.operation_status==12
    all_roots=operation_status==11.or.operation_status==12
    write_fastest=operation_status==10.or.operation_status==12
    if(find_root) operation_status=0
    if(operation_status/=0) return
    call mpi_bcast(count,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    initialization_seconds=MPI_Wtime()-started
    do j=1,count
      if(proc0) pair=coordinates(:,j)
      if(proc0.and.plane.and.writeOut) then
        if(indices(2,j)==1) then
          write(output_unit,'(a,i0,a,i0,a,es14.6,a,es14.6,a,i0)') &
              'NYQUIST outer index ',indices(1,j),'/',scan(1)%n_out+1, &
              ': starting kperp=',pair(1),' kpar=',pair(2),'; inner points=',scan(2)%n_out+1
          flush(output_unit)
        endif
      endif
      call mpi_bcast(pair,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      rebuild=pair(1)/=kperp
      update_started=MPI_Wtime()
      kperp=pair(1); kpar=pair(2)
      call update_scan_wavevector(rebuild)
      call mpi_barrier(MPI_COMM_WORLD,ierr)
      update_seconds=MPI_Wtime()-update_started
      if(rebuild) rebuilds=rebuilds+1
      ! A fresh local cache and counters are constructed on every invocation.
      ! All workers return to this outer loop at the point-end command, not MPI_Finalize.
      write(tag,'(a,i6.6)') '.point_',j
      if(proc0) then
        call run_nyquist(point_status,point,basename//trim(tag))
      else
        call run_nyquist(point_status,point)
      endif
      if(proc0) then
        winding='NaN'; lo=nan; hi=nan; mid=nan; width=nan; relative_width=nan
        gstatus=-1; iterations=0
        passes=point%initial%passes; refinements=point%initial%refinements; depth=point%initial%deepest_level
        if(point%initial%integer_accepted.and.point%initial%converged) then
          write(winding,'(i0)') point%initial%winding
          if(point%initial%winding>0) positive=positive+1
          if(point%initial%winding==0) zero=zero+1
          if(point%initial%winding<0) then
            point_status=1; negative=negative+1
          endif
        else
          unresolved=unresolved+1
        endif
        if(nyq_find_max_growth) then
          gstatus=point%growth%status; iterations=point%growth%iterations
          passes=point%growth%passes; refinements=point%growth%refinements; depth=point%growth%depth
          if(point%growth%bracket_valid) then
            lo=point%growth%lower; hi=point%growth%upper
            width=hi-lo; relative_width=nyq_growth_relative_width(lo,hi)
          endif
          if(point%growth%converged) then
            mid=0.5_nyq_dp*lo+0.5_nyq_dp*hi; growth_success=growth_success+1
          else if(point%growth%status/=growth_no_roots) then
            growth_failed=growth_failed+1
            if(point%initial%integer_accepted.and.point%initial%winding>0) growth_search_failed=growth_search_failed+1
          endif
        endif
        if(find_root) then
          if(point%initial%integer_accepted.and.point%initial%converged.and. &
              point%initial%winding>0.and.point%growth%status==growth_ok.and. &
              point%growth%converged.and.point%growth%bracket_valid.and.point_status==0) then
            qualified_mid(j)=mid
            if(mid>best_mid) then
              best_mid=mid; best_index=j; best_point=point; best_pair=pair
            endif
          else if(.not.point%initial%integer_accepted.or..not.point%initial%converged.or. &
              (point%initial%winding>0.and.point%growth%status/=growth_ok)) then
            unqualified_points=unqualified_points+1
          endif
        endif
        total_calls=total_calls+point%disp_calls
        if(point_status/=0) operation_status=1
        write(u,'(2(i0,1x),2(es25.16e3,1x),a,1x,2(i0,1x),5(es25.16e3,1x),3(i0,1x),'// &
            '3(es25.16e3,1x),8(i0,1x))',iostat=ios,advance=row_advance) j,segments(j),kperp,kpar,trim(winding), &
            point%initial%status,gstatus,lo,hi,mid,width,relative_width,point%logical_requests, &
            point%disp_calls,point%cache_hits,point%wall_seconds,update_seconds,point%determinant_seconds, &
            passes,refinements,depth,iterations,point%min_calls,point%max_calls,point_status,point%initial%evaluator_status
        if(plane.and.ios==0) write(u,'(2(1x,i0))',iostat=ios) indices(:,j)
        if(ios==0) write(v,'(2(es25.16e3,1x),a,1x,es25.16e3)',iostat=ios) kperp,kpar,trim(winding),mid
        if(ios/=0) then
          write(*,'(a)') 'ERROR: cannot write Nyquist scan row; stopping scan.'
          operation_status=2
        endif
      endif
      call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      if(operation_status==2) exit ! Output failure is global; numerical point failures continue.
    enddo
    if(proc0) then
      close(u,iostat=close_ios)
      if(close_ios/=0) operation_status=1
      close(v,iostat=close_ios)
      if(close_ios/=0) operation_status=1
      open(newunit=w,file=basename//'.summary',status='replace',action='write',iostat=ios)
      if(ios==0) then
        call scan_totals(w,ios)
        close(w,iostat=close_ios)
        if(close_ios/=0) ios=close_ios
      endif
      if(ios/=0) operation_status=1
      call scan_totals(6,ios)
      if(find_root.and.best_index>0) then
        tie_tolerance=max(nyq_growth_tolerance,best_point%growth%upper-best_point%growth%lower)
        if(nyq_growth_spacing=='log') tie_tolerance=max(best_point%growth%upper*nyq_growth_tolerance, &
             best_point%growth%upper-best_point%growth%lower)
        ambiguous_points=-1
        do j=1,count
          if(.not.ieee_is_finite(qualified_mid(j))) cycle
          if(abs(qualified_mid(j)-best_mid)<=tie_tolerance) ambiguous_points=ambiguous_points+1
        enddo
      endif
    endif
    call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    if(operation_status==2) best_index=0
    scan_was_complete=operation_status==0
    if(all_roots) then
      if(write_fastest) call run_fastest_mode(best_index,best_pair,best_point,unqualified_points,ambiguous_points, &
           scan_was_complete,operation_status)
      call run_all_unstable_modes(best_index,best_pair,best_point,unqualified_points,ambiguous_points, &
           scan_was_complete,operation_status)
    else if(find_root) then
      call run_fastest_mode(best_index,best_pair,best_point,unqualified_points,ambiguous_points, &
           scan_was_complete,operation_status)
    endif
  contains
    subroutine scan_headers(out,data,code)
      integer, intent(in) :: out,data
      integer, intent(out) :: code
      integer :: species
      if(plane) then
        write(out,'(a)',iostat=code) '# Nyquist plane scan; wavevectors k*d_ref, frequencies omega/Omega_ref; bounded domain only'
      else
        write(out,'(a)',iostat=code) '# Nyquist line scan; wavevectors k*d_ref, frequencies omega/Omega_ref; bounded domain only'
      endif
      if(code/=0) return
      write(out,'(a,a)',iostat=code) '# equilibrium_input=',trim(foldername)//trim(runname)//'.in'
      if(code/=0) return
      if(nyq_omega_range_mode=='k_scaled') then
        write(out,'(a)',iostat=code) '# k_scaled: effective bounds in .point_NNNNNN.bounds files'
        if(code/=0) return
      endif
      if(nyq_omega_range_mode=='fixed') then
        write(out,'(a,4(es25.16e3,1x))',iostat=code) '# frequency_bounds=', &
            nyq_omega_min,nyq_omega_max,nyq_gamma_min,nyq_gamma_max
      else
        write(out,'(a,2(es25.16e3,1x))',iostat=code) '# gamma_bounds=',nyq_gamma_min,nyq_gamma_max
      endif
      if(code/=0) return
      write(out,'(a,l1,a,a,a,es25.16e3)',iostat=code) '# growth_requested=',nyq_find_max_growth, &
          ' spacing=',trim(nyq_growth_spacing),' tolerance=',nyq_growth_tolerance
      if(code/=0) return
      if(nyq_growth_spacing=='log') then
        write(out,'(a)',iostat=code) '# growth_tolerance_type=relative'
      else
        write(out,'(a)',iostat=code) '# growth_tolerance_type=absolute'
      endif
      if(code/=0) return
      write(out,'(a,4(i0,1x),a,i0)',iostat=code) '# sampling intervals depth evaluations passes=', &
          nyq_sampling%initial_intervals,nyq_sampling%max_depth,nyq_sampling%max_evaluations,nyq_sampling%max_passes, &
          ' growth_max_iterations=',nyq_growth_max_iterations
      if(code/=0) return
      write(out,'(a,3(es25.16e3,1x))',iostat=code) '# sampling phase curvature agreement=', &
          nyq_sampling%phase_limit,nyq_sampling%curvature_limit,nyq_sampling%phase_tolerance
      if(code/=0) return
      write(out,'(a,l1,a,es25.16e3)',iostat=code) '# normalized_determinant=',nyq_normalize_rectangle,' vA/c=',vA
      if(code/=0) return
      do species=1,nspec
        if(.not.usebM(species)) then
          write(out,'(a,i0,a,3(es25.16e3,1x))',iostat=code) &
              '# species_',species,' numerical_VDF n q m=',ns(species),qs(species),ms(species)
          if(code/=0) return
          cycle
        endif
        write(out,'(a,i0,a,6(es25.16e3,1x))',iostat=code) '# species_',species,' n q m beta alpha drift=', &
            ns(species),qs(species),ms(species),bMbetas(species),bMalphas(species),bMpdrifts(species)
        if(code/=0) return
      enddo
      write(out,'(a)',iostat=code) '# point segment kperp kpar initial_winding A1_status growth_status '// &
          'gamma_lower gamma_upper gamma_midpoint gamma_absolute_width gamma_relative_width '// &
          'logical_requests disp_calls cache_hits wall_seconds update_seconds determinant_seconds '// &
          'passes refinements max_depth growth_iterations rank_calls_min rank_calls_max point_status evaluator_status'//index_header
      if(code/=0) return
      if(plane) then
        write(out,'(a,2(i0,1x),a,2(i0,1x))',iostat=code) '# grid_dimensions=',scan%n_out+1, &
            'scan_types=',scan%type_s
        if(code/=0) return
        write(out,'(a)',iostat=code) '# indices one-based; segment=outer_index; outer-major, inner varies fastest'
        if(code/=0) return
      endif
      write(data,'(a)',iostat=code) '# kperp kpar Wn gamma_max'
      if(code/=0) return
      write(data,'(a)',iostat=code) '# k*d_ref, gamma/Omega_ref; Wn=original rectangle winding; NaN=unavailable'
      if(code/=0) return
      if(nyq_omega_range_mode=='fixed') then
        write(data,'(a,4(es25.16e3,1x))',iostat=code) '# original_frequency_bounds=', &
            nyq_omega_min,nyq_omega_max,nyq_gamma_min,nyq_gamma_max
      else
        write(data,'(a)',iostat=code) '# k_scaled: effective bounds in .point_NNNNNN.bounds files'
      endif
      if(code/=0) return
      if(plane) write(data,'(a,2(i0,1x),a)',iostat=code) '# grid_dimensions=',scan%n_out+1, &
          'outer-major, scan 2 varies fastest; no blank rows'
    end subroutine
    subroutine scan_totals(out,code)
      integer, intent(in) :: out
      integer, intent(out) :: code
      code=0
      if(plane) then
        write(out,'(a)',iostat=code,err=991) 'NYQUIST wavevector-plane scan (bounded frequency domain)'
        write(out,'(a,2(i0,1x))',iostat=code,err=991) 'grid_dimensions=',scan%n_out+1
        write(out,'(a,2(i0,1x))',iostat=code,err=991) 'scan_types=',scan%type_s
        write(out,'(a)',iostat=code,err=991) 'grid_order=outer-major; scan 2 varies fastest; indices one-based'
      else
        write(out,'(a)',iostat=code,err=991) 'NYQUIST wavevector-line scan (bounded frequency domain)'
      endif
      write(out,'(a,i0)',iostat=code,err=991) 'scan_status=',operation_status
      write(out,'(a,i0)',iostat=code,err=991) 'requested_points=',count
      write(out,'(a,i0)',iostat=code,err=991) 'evaluated_points=',min(j,count)
      write(out,'(a,i0)',iostat=code,err=991) 'positive_initial_windings=',positive
      write(out,'(a,i0)',iostat=code,err=991) 'zero_initial_windings=',zero
      write(out,'(a,i0)',iostat=code,err=991) 'negative_initial_windings=',negative
      write(out,'(a,i0)',iostat=code,err=991) 'unresolved_initial_contours=',unresolved
      write(out,'(a,i0)',iostat=code,err=991) 'successful_growth_searches=',growth_success
      write(out,'(a,i0)',iostat=code,err=991) 'failed_growth_calculations=',growth_failed
      write(out,'(a,i0)',iostat=code,err=991) 'failed_growth_searches=',growth_search_failed
      write(out,'(a,i0)',iostat=code,err=991) 'disp_calls=',total_calls
      write(out,'(a,i0)',iostat=code,err=991) 'harmonic_rebuilds=',rebuilds
      write(out,'(a,es25.16e3)',iostat=code,err=991) 'scan_preparation_seconds=',initialization_seconds
      write(out,'(a,es25.16e3)',iostat=code,err=991) 'shared_initialization_seconds=',shared_initialization_seconds
      write(out,'(a,es25.16e3)',iostat=code,err=991) 'wall_seconds=',MPI_Wtime()-started
991   continue
    end subroutine
  end subroutine run_nyquist_scan

  subroutine run_fastest_mode(selected_index,selected_pair,reference,unqualified,ties,scan_complete,operation_status)
    ! All ranks enter the existing map/refinement/diagnostic collectives together.
    integer, intent(in) :: selected_index,unqualified,ties
    real(nyq_dp), intent(in) :: selected_pair(2)
    type(nyq_point_result), intent(in) :: reference
    logical, intent(in) :: scan_complete
    integer, intent(inout) :: operation_status
    integer :: target,ierr,attempt,iw,candidates,valid_candidates,root_ties,u,ios,s,jv,top_count,step_index
    integer :: residual_failures,domain_failures,bracket_failures
    integer :: old_nr,old_ni,old_nroots,map_grid_calls,search_calls
    integer :: fallback_nr,max_attempts,attempts_completed,duplicate_candidates
    integer :: fallback_counts(6),before_counts(6),fallback_disp_calls,fallback_iterations
    integer :: before_disp_calls,before_iterations
    real(nyq_dp) :: old_omi,old_omf,old_gami,old_gamf,old_kperp,pair(2),center,pad,window(2),real_bounds(2)
    real(nyq_dp) :: gamma_tolerance,bracket_tolerance,real_tolerance,best_gamma,started,wall_seconds
    real(nyq_dp) :: old_threshold,target_threshold,fallback_started,fallback_seconds
    complex(nyq_dp) :: z,residual,best_root,best_residual,root_residual
    complex(nyq_dp), allocatable :: distinct_roots(:)
    complex(nyq_dp) :: electric(3),magnetic(3),velocity(3,nspec),density(nspec)
    real(nyq_dp) :: energy,transfer(nspec),mechanism(4,nspec)
    logical :: old_logw,old_logg,old_minima,found,diagnostics_ok,boundary_limited,continue_search,duplicate,heat_available
    character(32) :: status,consistency

    target=0; pair=0; real_bounds=0; candidates=0; valid_candidates=0; root_ties=0
    map_grid_calls=0; search_calls=0
    attempts_completed=0; duplicate_candidates=0; fallback_counts=0
    fallback_disp_calls=0; fallback_iterations=0; fallback_seconds=0
    fallback_nr=0
    if(proc0) fallback_nr=nyq_fastest_map_fallback_nr
    call mpi_bcast(fallback_nr,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    max_attempts=2
    if(fallback_nr>0) max_attempts=3
    residual_failures=0; domain_failures=0; bracket_failures=0
    found=.false.; diagnostics_ok=.false.; heat_available=.false.
    best_gamma=-huge(1._nyq_dp); top_count=0
    best_root=cmplx(0,0,nyq_dp); best_residual=best_root
    if(proc0) then
      target=selected_index; pair=selected_pair
      real_bounds=[effective_omega_min,effective_omega_max]
      if(target>0) real_bounds=reference%omega_bounds
      effective_omega_min=real_bounds(1); effective_omega_max=real_bounds(2)
    endif
    call mpi_bcast(target,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(pair,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(real_bounds,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    if(target==0) then
      if(proc0) then
        if(operation_status==2) then
          status='scan_incomplete'
        else if(unqualified>0) then
          status='no_valid_nyquist_maximum'
        else
          status='no_unstable_mode'
        endif
        call write_fastest_record(status)
      endif
      call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      return
    endif

    ! The bracket comes from the completed Nyquist calculation; it is never changed.
    center=0; window=0; gamma_tolerance=0; bracket_tolerance=0; boundary_limited=.false.
    if(proc0) then
      center=0.5_nyq_dp*(reference%growth%lower+reference%growth%upper)
      gamma_tolerance=reference%growth%upper-reference%growth%lower
      if(nyq_growth_spacing=='log') then
        gamma_tolerance=max(gamma_tolerance,reference%growth%upper*nyq_growth_tolerance)
      else
        gamma_tolerance=max(gamma_tolerance,nyq_growth_tolerance)
      endif
      bracket_tolerance=min(0.05_nyq_dp*(reference%growth%upper-reference%growth%lower), &
           1.d-8*max(1.d0,abs(center)))
      ! The coarse minimum finder needs several gamma cells around a root. Eight
      ! bracket widths plus 10% of the estimate avoid an arbitrarily thin map.
      pad=max(8._nyq_dp*(reference%growth%upper-reference%growth%lower),0.1_nyq_dp*center)
      window=[max(nyq_gamma_min,reference%growth%lower-pad), &
              min(nyq_gamma_max,reference%growth%upper+pad)]
      boundary_limited=reference%growth%upper>=nyq_gamma_max-gamma_tolerance
      top_count=reference%initial%winding
      if(allocated(reference%growth%history)) then
        do step_index=1,reference%growth%attempts
          if(.not.reference%growth%history(step_index)%accepted) exit
          if(reference%growth%history(step_index)%above>0) &
              top_count=reference%growth%history(step_index)%above
        enddo
      endif
    endif
    if(proc0) then
      method3_context%gamma_lower=reference%growth%lower
      method3_context%gamma_upper=reference%growth%upper
    endif
    call mpi_bcast(method3_context%gamma_lower,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(method3_context%gamma_upper,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    method3_context%targeted=.true.
    method3_context%real_min=real_bounds(1);method3_context%real_max=real_bounds(2)
    method3_context%slack=bracket_tolerance
    call mpi_bcast(window,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(gamma_tolerance,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(bracket_tolerance,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    method3_context%slack=bracket_tolerance
    if(proc0) allocate(distinct_roots(max_attempts*numroots))
    started=MPI_Wtime()
    targeted_disp_calls=0; targeted_refinement_iterations=0; count_targeted_disp=.true.
    old_omi=omi; old_omf=omf; old_gami=gami; old_gamf=gamf
    old_threshold=D_threshold
    target_threshold=min(D_threshold,1.d-14)
    D_threshold=target_threshold
    old_nr=nr; old_ni=ni; old_nroots=nroots
    old_logw=loggridw; old_logg=loggridg; old_minima=determine_minima
    omi=real_bounds(1); omf=real_bounds(2); gami=window(1); gamf=window(2)
    loggridw=.false.; loggridg=.false.; determine_minima=.true.
    old_kperp=kperp
    kperp=pair(1); kpar=pair(2)
    call update_scan_wavevector(kperp/=old_kperp)
    real_tolerance=64._nyq_dp*epsilon(omi)*max(1._nyq_dp,abs(omi),abs(omf))
    do attempt=1,max_attempts
      attempts_completed=attempt
      if(attempt<=2) then
        nr=128*attempt; ni=64+32*(attempt-1)
      else
        ! Only reached if neither ordinary map accepted a target-bracket root.
        ! Reuse the frozen frequency window and the same candidate processing.
        nr=fallback_nr; ni=96
        fallback_started=MPI_Wtime()
        before_counts=[candidates,residual_failures,domain_failures,bracket_failures, &
             duplicate_candidates,valid_candidates]
        before_disp_calls=targeted_disp_calls
        before_iterations=targeted_refinement_iterations
      endif
      nroots=numroots
      map_grid_calls=map_grid_calls+nr*ni
      call map_search(.true.)
      candidates=candidates+nroots
      do iw=1,nroots
        z=wroots(iw)
        residual=disp(z)
        if(.not.proc0) cycle
        if(.not.all(ieee_is_finite([real(z),aimag(z),real(residual),aimag(residual)]))) then
          residual_failures=residual_failures+1
          cycle
        endif
        if(abs(residual)>target_threshold) then
          residual_failures=residual_failures+1
          cycle
        endif
        if(real(z)<real_bounds(1)-real_tolerance.or.real(z)>real_bounds(2)+real_tolerance.or.aimag(z)<=0) then
          domain_failures=domain_failures+1
          cycle
        endif
        if(aimag(z)<reference%growth%lower-bracket_tolerance.or. &
            aimag(z)>reference%growth%upper+bracket_tolerance) then
          bracket_failures=bracket_failures+1
          cycle
        endif
        duplicate=.false.
        do s=1,valid_candidates
          if(abs(z-distinct_roots(s))<=max(64._nyq_dp*epsilon(1._nyq_dp), &
               0.01_nyq_dp*gamma_tolerance)) duplicate=.true.
        enddo
        if(duplicate) then
          duplicate_candidates=duplicate_candidates+1
          cycle
        endif
        valid_candidates=valid_candidates+1
        distinct_roots(valid_candidates)=z
        if(aimag(z)>best_gamma+gamma_tolerance) then
          best_gamma=aimag(z); best_root=z; best_residual=residual; found=.true.; root_ties=0
        else if(abs(aimag(z)-best_gamma)<=gamma_tolerance) then
          root_ties=root_ties+1
          if(aimag(z)>best_gamma) then
            best_gamma=aimag(z); best_root=z; best_residual=residual
          endif
        endif
      enddo
      if(attempt==3) then
        fallback_counts=[candidates,residual_failures,domain_failures,bracket_failures, &
             duplicate_candidates,valid_candidates]-before_counts
        fallback_disp_calls=targeted_disp_calls-before_disp_calls
        fallback_iterations=targeted_refinement_iterations-before_iterations
        fallback_seconds=MPI_Wtime()-fallback_started
      endif
      continue_search=.false.
      if(proc0) continue_search=.not.found.or.(attempt==1.and.top_count>1)
      call mpi_bcast(continue_search,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      if(.not.continue_search) exit
    enddo
    call mpi_bcast(found,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
    search_calls=targeted_disp_calls
    method3_context%targeted=.false.
    omi=old_omi; omf=old_omf; gami=old_gami; gamf=old_gamf
    D_threshold=old_threshold
    nr=old_nr; ni=old_ni; nroots=old_nroots
    loggridw=old_logw; loggridg=old_logg; determine_minima=old_minima
    if(proc0) then
      if(found) then
        status='success'
      else if(candidates==0) then
        status='map_search_failure'
      else if(residual_failures==candidates) then
        status='root_refinement_failure'
      else
        status='nyquist_mismatch'
      endif
    endif
    call mpi_bcast(best_root,1,MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
    if(found) then
      if(proc0) heat_available=abs(real(best_root))>1.d-8*max(1.d0,abs(best_root))
      call mpi_bcast(heat_available,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
      root_residual=disp(best_root)
      if(proc0) best_residual=root_residual
      energy=ieee_value(0._nyq_dp,ieee_quiet_nan)
      transfer=energy; mechanism=energy
      call calc_eigen(best_root,electric,magnetic,velocity,density,transfer,mechanism,energy,.true.,heat_available)
      if(proc0) diagnostics_ok=all(ieee_is_finite([real(electric),aimag(electric), &
           real(magnetic),aimag(magnetic),real(density),aimag(density), &
           reshape(real(velocity),[3*nspec]),reshape(aimag(velocity),[3*nspec])]))
      if(proc0.and.heat_available) diagnostics_ok=diagnostics_ok.and. &
           all(ieee_is_finite([energy,transfer,reshape(mechanism,[4*nspec])]))
      if(proc0.and..not.diagnostics_ok) status='diagnostic_failure'
    endif
    count_targeted_disp=.false.
    wall_seconds=MPI_Wtime()-started
    if(proc0) then
      call write_fastest_record(status)
      if(status/='success') operation_status=1
    endif
    call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  contains
    subroutine write_fastest_record(state)
      character(*), intent(in) :: state
      open(newunit=u,file='solution/'//trim(runname)//'.nyquist.fastest_mode', &
           status='replace',action='write',iostat=ios)
      if(ios/=0) then
        operation_status=1
        return
      endif
      write(u,'(a)') '# ALPS Nyquist fastest-mode record v1; key=value; frequencies omega/Omega_ref; k*d_ref'
      write(u,'(a)') 'input='//trim(foldername)//trim(runname)//'.in'
      write(u,'(a,i0)') 'scan_option=',scan_option
      write(u,'(a,i0)') 'selected_index=',target
      write(u,'(a,i0)') 'unqualified_points=',unqualified
      write(u,'(a,i0)') 'growth_ties=',ties
      write(u,'(a,l1)') 'scan_complete=',scan_complete
      write(u,'(a,i0)') 'fastest_map_fallback_nr=',nyq_fastest_map_fallback_nr
      write(u,'(a,l1)') 'fastest_map_fallback_invoked=',attempts_completed==3
      write(u,'(a,i0)') 'map_attempts_completed=',attempts_completed
      write(u,'(a,i0)') 'duplicate_candidates=',duplicate_candidates
      write(u,'(a,i0)') 'fallback_map_grid_evaluations=',merge(fallback_nr*96,0,attempts_completed==3)
      write(u,'(a,i0)') 'fallback_disp_calls=',fallback_disp_calls
      write(u,'(a,i0)') 'fallback_refinement_iterations=',fallback_iterations
      write(u,'(a,i0)') 'fallback_candidates_examined=',fallback_counts(1)
      write(u,'(a,i0)') 'fallback_residual_failures=',fallback_counts(2)
      write(u,'(a,i0)') 'fallback_domain_failures=',fallback_counts(3)
      write(u,'(a,i0)') 'fallback_bracket_failures=',fallback_counts(4)
      write(u,'(a,i0)') 'fallback_duplicate_candidates=',fallback_counts(5)
      write(u,'(a,i0)') 'fallback_validated_candidates=',fallback_counts(6)
      write(u,'(a,es25.16e3)') 'fallback_wall_seconds=',fallback_seconds
      write(u,'(a,4(es25.16e3,1x))') 'nyquist_domain=', &
           effective_omega_min,effective_omega_max,nyq_gamma_min,nyq_gamma_max
      if(target>0) then
        write(u,'(a,2(es25.16e3,1x))') 'wavevector=',pair
        write(u,'(a,es25.16e3)') 'kperp=',pair(1)
        write(u,'(a,es25.16e3)') 'kpar=',pair(2)
        write(u,'(a,i0)') 'winding=',reference%initial%winding
        write(u,'(a,3(es25.16e3,1x))') 'growth_reference=',center, &
             reference%growth%lower,reference%growth%upper
        write(u,'(a,es25.16e3)') 'gamma_nyquist=',center
        write(u,'(a,es25.16e3)') 'gamma_lower=',reference%growth%lower
        write(u,'(a,es25.16e3)') 'gamma_upper=',reference%growth%upper
        write(u,'(a,es25.16e3)') 'bracket_validation_tolerance=',bracket_tolerance
        write(u,'(a,i0)') 'growth_status=',reference%growth%status
        write(u,'(a,i0)') 'contour_status=',reference%initial%status
        write(u,'(a,l1)') 'boundary_limited=',boundary_limited
        write(u,'(a,2(es25.16e3,1x))') 'map_growth_window=',window
        write(u,'(a,i0)') 'map_candidates_examined=',candidates
        write(u,'(a,i0)') 'map_grid_evaluations=',map_grid_calls
        write(u,'(a,i0)') 'root_refinement_disp_calls=',search_calls-map_grid_calls-candidates
        write(u,'(a,i0)') 'root_refinement_iterations=',targeted_refinement_iterations
        write(u,'(a,i0)') 'additional_disp_calls=',targeted_disp_calls
        write(u,'(a,i0)') 'validated_candidates=',valid_candidates
        write(u,'(a,i0)') 'residual_failures=',residual_failures
        write(u,'(a,i0)') 'domain_failures=',domain_failures
        write(u,'(a,i0)') 'bracket_failures=',bracket_failures
        write(u,'(a,i0)') 'nyquist_top_region_roots=',top_count
        write(u,'(a,i0)') 'root_ties=',root_ties
        write(u,'(a,es25.16e3)') 'map_wall_seconds=',wall_seconds
        if(found) then
          write(u,'(a,l1)') 'root_converged=',abs(best_residual)<=target_threshold
          write(u,'(a,es25.16e3)') 'root_residual_threshold=',target_threshold
          write(u,'(a)') 'nyquist_consistency=within_growth_bracket'
          write(u,'(a,2(es25.16e3,1x))') 'omega_root=',real(best_root),aimag(best_root)
          write(u,'(a,es25.16e3)') 'omega_real=',real(best_root)
          write(u,'(a,es25.16e3)') 'gamma_root=',aimag(best_root)
          write(u,'(a,2(es25.16e3,1x))') 'determinant_residual=',real(best_residual),aimag(best_residual)
          write(u,'(a,es25.16e3)') 'determinant_residual_real=',real(best_residual)
          write(u,'(a,es25.16e3)') 'determinant_residual_imag=',aimag(best_residual)
          if(diagnostics_ok) then
            write(u,'(a)') 'field_convention=Ex_real_1_Ex_imag_0'
            write(u,'(a)') 'magnetic_convention=deltaB_over_B0_relative_to_Ex'
            do s=1,3
              write(u,'(a,i0,a,2(es25.16e3,1x))') 'electric_',s,'=',real(electric(s)),aimag(electric(s))
              write(u,'(a,i0,a,2(es25.16e3,1x))') 'magnetic_',s,'=',real(magnetic(s)),aimag(magnetic(s))
            enddo
            write(u,'(a,es25.16e3)') 'wave_energy=',energy
            write(u,'(a)') 'wave_energy_convention=existing_calc_eigen'
            write(u,'(a)') 'species_transfer_convention=existing_calc_eigen_Ps_over_wave_energy'
            if(heat_available) then
              write(u,'(a)') 'energy_transfer_status=available'
            else
              write(u,'(a)') 'energy_transfer_status=unavailable_near_zero_real_frequency'
            endif
            write(u,'(a)') 'ellipticity=unavailable'
            write(u,'(a)') 'species_columns=index charge mass transfer TTD LD CD_plus CD_minus'
            do s=1,nspec
              write(u,'(a,i0,7(1x,es25.16e3))') 'species=',s,qs(s),ms(s),transfer(s),mechanism(:,s)
              write(u,'(a,i0,a,2(es25.16e3,1x))') 'density_',s,'=',real(density(s)),aimag(density(s))
              do jv=1,3
                write(u,'(a,i0,a,i0,a,2(es25.16e3,1x))') 'velocity_',s,'_',jv,'=', &
                     real(velocity(jv,s)),aimag(velocity(jv,s))
              enddo
            enddo
          endif
        endif
      endif
      if(state=='success'.and.(unqualified>0.or..not.scan_complete.or.boundary_limited)) then
        consistency='qualified_only'
      else if(state=='success'.and.(ties>0.or.root_ties>0)) then
        consistency='ambiguous_tie'
      else if(state=='success') then
        consistency='certified_on_scan'
      else
        consistency='unavailable'
      endif
      write(u,'(a)') 'certification='//trim(consistency)
      write(u,'(a)') 'status='//trim(state)
      close(u,iostat=ios)
      if(ios/=0) operation_status=1
    end subroutine
  end subroutine run_fastest_mode

  subroutine run_all_unstable_modes(selected_index,selected_pair,reference,unqualified,ties,scan_complete,operation_status)
    ! The accepted original rectangle is exactly [gamma_min,gamma_max]. Its
    ! winding counts roots above gamma_min in the requested real domain.
    integer, intent(in) :: selected_index,unqualified,ties
    real(nyq_dp), intent(in) :: selected_pair(2)
    type(nyq_point_result), intent(in) :: reference
    logical, intent(in) :: scan_complete
    integer, intent(inout) :: operation_status
    integer :: target,ierr,expected,nfound,stage,nstage,iw,nmap,ios,u,s,c,j,grid_calls,candidates,map_passes
    integer :: retries,near_misses,residual_rejects,domain_rejects,boundary_near,duplicate_candidates,old_nr,old_ni,old_nroots
    integer :: search_calls,diagnostic_failures
    real(nyq_dp) :: domain(4),pair(2),old_kperp,old_omi,old_omf,old_gami,old_gamf,old_threshold
    real(nyq_dp) :: threshold,real_slack,growth_slack,split_gamma,search_upper,started,elapsed
    complex(nyq_dp) :: z,residual,tmp_root,tmp_residual,electric(3),magnetic(3)
    complex(nyq_dp) :: velocity(3,nspec),density(nspec)
    complex(nyq_dp), allocatable :: roots(:),residuals(:),seeds(:)
    real(nyq_dp) :: energy,transfer(nspec),mechanism(4,nspec)
    logical :: old_logw,old_logg,old_minima,retry,duplicate,heat_available,diagnostics_ok,fastest_ok
    character(48) :: overall,completeness,diagnostic_status,prefix

    target=0; domain=0; pair=0; expected=0; nfound=0; grid_calls=0; candidates=0; ios=0
    retries=0; near_misses=0; residual_rejects=0; domain_rejects=0; boundary_near=0; duplicate_candidates=0
    diagnostic_failures=0; map_passes=0
    if(proc0) then
      target=selected_index; pair=selected_pair
      domain=[effective_omega_min,effective_omega_max,nyq_gamma_min,nyq_gamma_max]
      if(target>0) domain(1:2)=reference%omega_bounds
      if(target>0) expected=reference%initial%winding
    endif
    call mpi_bcast(target,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(pair,2,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(domain,4,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    if(target==0) then
      if(proc0) then
        overall='no_unstable_mode'
        if(unqualified>0) overall='no_valid_nyquist_maximum'
        if(operation_status==2) overall='scan_incomplete'
        open(newunit=u,file='solution/'//trim(runname)//'.nyquist.unstable_modes', &
             status='replace',action='write',iostat=ios)
        if(ios==0) then
          write(u,'(a)') '# ALPS Nyquist unstable modes v1; key=value; omega/Omega_ref; k*d_ref'
          write(u,'(a,i0)') 'selected_index=',target
          write(u,'(a,es25.16e3)') 'nyq_gamma_min=',domain(3)
          write(u,'(a,i0)') 'expected_nyquist_root_count=0'
          write(u,'(a,i0)') 'recovered_root_count=0'
          write(u,'(a)') 'root_count_complete=unavailable'
          write(u,'(a)') 'overall_search_status='//trim(overall)
          close(u,iostat=ios)
        endif
        if(ios/=0) operation_status=1
      endif
      call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      return
    endif
    call mpi_bcast(expected,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    search_upper=0
    if(proc0) search_upper=min(domain(4),reference%growth%upper+ &
         max(8._nyq_dp*(reference%growth%upper-reference%growth%lower), &
         0.05_nyq_dp*reference%growth%upper))
    call mpi_bcast(search_upper,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    allocate(roots(3*numroots),residuals(3*numroots),seeds(numroots))
    roots=cmplx(0,0,nyq_dp); residuals=roots
    old_omi=omi; old_omf=omf; old_gami=gami; old_gamf=gamf
    old_nr=nr; old_ni=ni; old_nroots=nroots
    old_logw=loggridw; old_logg=loggridg; old_minima=determine_minima
    old_threshold=D_threshold; threshold=min(D_threshold,1.d-14)
    D_threshold=threshold
    omi=domain(1); omf=domain(2); loggridw=.false.; loggridg=.false.; determine_minima=.true.
    old_kperp=kperp; kperp=pair(1); kpar=pair(2)
    call update_scan_wavevector(kperp/=old_kperp)
    real_slack=64._nyq_dp*epsilon(1._nyq_dp)*max(1._nyq_dp,abs(omi),abs(omf))
    growth_slack=64._nyq_dp*epsilon(1._nyq_dp)*max(1._nyq_dp,abs(domain(3)))
    ! Resolve weak roots close to the lower contour independently of the much
    ! larger maximum growth. The low strip is 0.5% of the original height or
    ! 5% of the maximum-growth distance, whichever is wider.
    split_gamma=0
    if(proc0) then
      split_gamma=domain(3)+max(0.005_nyq_dp*(domain(4)-domain(3)), &
           0.05_nyq_dp*max(0._nyq_dp,reference%growth%upper-domain(3)))
      split_gamma=min(split_gamma,search_upper-0.01_nyq_dp*(search_upper-domain(3)))
    endif
    call mpi_bcast(split_gamma,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
    started=MPI_Wtime(); targeted_disp_calls=0; targeted_refinement_iterations=0
    count_targeted_disp=.true.
    nstage=1
    do stage=1,3
      if(stage>nstage) exit
      select case(stage)
      case(1)
        gami=domain(3); gamf=search_upper; nr=128; ni=96
      case(2)
        gami=domain(3); gamf=split_gamma; nr=256; ni=128
      case(3)
        gami=split_gamma; gamf=search_upper; nr=256; ni=128
      end select
      nroots=numroots
      map_passes=map_passes+1
      grid_calls=grid_calls+nr*ni
      call map_search(.true.)
      nmap=nroots; candidates=candidates+nmap
      seeds(1:nmap)=wroots(1:nmap)
      do iw=1,nmap
        z=seeds(iw)
        residual=disp(z)
        retry=.false.
        if(proc0) retry=all(ieee_is_finite([real(z),aimag(z),real(residual),aimag(residual)]))
        if(proc0.and.retry) retry=abs(residual)>threshold.and.abs(residual)<1.d-6.and. &
             aimag(z)>domain(3).and.real(z)>=domain(1).and.real(z)<=domain(2).and.retries<8
        call mpi_bcast(retry,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ierr)
        if(retry) then
          ! Restart only a near-converged positive candidate, with the normal
          ! per-call iteration cap. The global limit and root solver are unchanged.
          nroots=1; wroots(1)=z
          call refine_guess(.true.)
          z=wroots(1); residual=disp(z); retries=retries+1
        endif
        if(.not.proc0) cycle
        if(.not.all(ieee_is_finite([real(z),aimag(z),real(residual),aimag(residual)]))) then
          residual_rejects=residual_rejects+1
          cycle
        endif
        if(abs(residual)>threshold) then
          residual_rejects=residual_rejects+1
          if(aimag(z)>domain(3)) near_misses=near_misses+1
          cycle
        endif
        if(aimag(z)>domain(3).and.aimag(z)<=domain(3)+growth_slack) boundary_near=boundary_near+1
        if(real(z)<domain(1)-real_slack.or.real(z)>domain(2)+real_slack.or. &
             aimag(z)<=domain(3)+growth_slack.or.aimag(z)>search_upper+growth_slack) then
          domain_rejects=domain_rejects+1
          cycle
        endif
        duplicate=.false.
        do c=1,nfound
          if(abs(z-roots(c))<=max(64._nyq_dp*epsilon(1._nyq_dp), &
               1.d-10*max(1._nyq_dp,abs(z),abs(roots(c))))) duplicate=.true.
        enddo
        if(duplicate) then
          duplicate_candidates=duplicate_candidates+1
          cycle
        endif
        nfound=nfound+1; roots(nfound)=z; residuals(nfound)=residual
      enddo
      if(stage==1) then
        if(proc0.and.nfound<expected) nstage=3
        call mpi_bcast(nstage,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
      endif
    enddo
    ! The accepted set is preserved even if its size disagrees with Nyquist.
    if(proc0) then
      do c=1,nfound
        do j=c+1,nfound
          if(aimag(roots(j))>aimag(roots(c))) then
            tmp_root=roots(c); roots(c)=roots(j); roots(j)=tmp_root
            tmp_residual=residuals(c); residuals(c)=residuals(j); residuals(j)=tmp_residual
          endif
        enddo
      enddo
      fastest_ok=.false.
      if(nfound>0) fastest_ok=aimag(roots(1))>=reference%growth%lower-1.d-8.and. &
           aimag(roots(1))<=reference%growth%upper+1.d-8
      completeness='incomplete'
      if(nfound==expected) completeness='agreement'
      if(nfound>expected) completeness='nyquist_map_inconsistency'
      overall='success'
      if(.not.scan_complete.or.unqualified>0) overall='qualified_wavevectors_only'
      if(completeness/='agreement') overall='root_count_mismatch'
      if(nfound>0.and..not.fastest_ok) overall='fastest_nyquist_mismatch'
    endif
    call mpi_bcast(nfound,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(roots,3*numroots,MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(residuals,3*numroots,MPI_DOUBLE_COMPLEX,0,MPI_COMM_WORLD,ierr)
    search_calls=targeted_disp_calls
    omi=old_omi; omf=old_omf; gami=old_gami; gamf=old_gamf
    nr=old_nr; ni=old_ni; nroots=old_nroots; D_threshold=old_threshold
    loggridw=old_logw; loggridg=old_logg; determine_minima=old_minima
    if(proc0) open(newunit=u,file='solution/'//trim(runname)//'.nyquist.unstable_modes', &
         status='replace',action='write',iostat=ios)
    if(proc0.and.ios==0) then
      write(u,'(a)') '# ALPS Nyquist unstable modes v1; key=value; omega/Omega_ref; k*d_ref'
      write(u,'(a)') 'input='//trim(foldername)//trim(runname)//'.in'
      write(u,'(a,i0)') 'scan_option=',scan_option
      write(u,'(a,i0)') 'selected_index=',target
      write(u,'(a,2(es25.16e3,1x))') 'wavevector=',pair
      write(u,'(a,4(es25.16e3,1x))') 'nyquist_domain=',domain
      write(u,'(a,es25.16e3)') 'nyq_gamma_min=',domain(3)
      write(u,'(a,es25.16e3)') 'gamma_upper=',search_upper
      write(u,'(a,2(es25.16e3,1x))') 'fastest_nyquist_bracket=', &
           reference%growth%lower,reference%growth%upper
      write(u,'(a,i0)') 'expected_nyquist_root_count=',expected
      write(u,'(a,i0)') 'nyquist_contour_status=',reference%initial%status
      write(u,'(a)') 'nyquist_count_source=accepted_original_rectangle_above_gamma_min'
      write(u,'(a,l1)') 'nyquist_growth_boundary_limited=', &
           reference%growth%upper>=domain(4)-max(reference%growth%upper-reference%growth%lower,nyq_growth_tolerance)
      write(u,'(a,l1)') 'scan_complete=',scan_complete
      write(u,'(a,i0)') 'recovered_root_count=',nfound
      write(u,'(a,a)') 'root_count_complete=',trim(completeness)
      write(u,'(a,l1)') 'fastest_bracket_consistent=',fastest_ok
      write(u,'(a,i0)') 'unqualified_wavevectors=',unqualified
      write(u,'(a,i0)') 'wavevector_growth_ties=',ties
      write(u,'(a,i0)') 'map_passes=',map_passes
      write(u,'(a,i0)') 'map_grid_evaluations=',grid_calls
      write(u,'(a,i0)') 'map_candidates_examined=',candidates
      write(u,'(a,i0)') 'near_converged_retries=',retries
      write(u,'(a,i0)') 'positive_gamma_near_misses=',near_misses
      write(u,'(a,i0)') 'residual_rejects=',residual_rejects
      write(u,'(a,i0)') 'domain_rejects=',domain_rejects
      write(u,'(a,i0)') 'duplicate_candidates=',duplicate_candidates
      write(u,'(a,i0)') 'near_gamma_min_boundary_candidates=',boundary_near
      write(u,'(a,i0)') 'root_refinement_iterations=',targeted_refinement_iterations
      write(u,'(a,i0)') 'root_refinement_disp_calls=',search_calls-grid_calls-candidates-retries
      write(u,'(a,es25.16e3)') 'root_residual_threshold=',threshold
      write(u,'(a)') 'magnetic_convention=deltaB_over_B0_relative_to_Ex'
      write(u,'(a)') 'species_columns=charge mass transfer TTD LD CD_plus CD_minus'
    endif
    do c=1,nfound
      z=roots(c)
      heat_available=abs(real(z))>1.d-8*max(1.d0,abs(z))
      residual=disp(z) ! refresh the wave tensor for calc_eigen on every rank
      energy=ieee_value(0._nyq_dp,ieee_quiet_nan)
      transfer=energy; mechanism=energy
      call calc_eigen(z,electric,magnetic,velocity,density,transfer,mechanism,energy,.true.,heat_available)
      if(.not.proc0) cycle
      diagnostics_ok=all(ieee_is_finite([real(electric),aimag(electric),real(magnetic),aimag(magnetic), &
           real(density),aimag(density),reshape(real(velocity),[3*nspec]),reshape(aimag(velocity),[3*nspec])]))
      if(heat_available) diagnostics_ok=diagnostics_ok.and. &
           all(ieee_is_finite([energy,transfer,reshape(mechanism,[4*nspec])]))
      diagnostic_status='available'
      if(.not.diagnostics_ok) then
        diagnostic_status='failed'; diagnostic_failures=diagnostic_failures+1
      endif
      if(ios/=0) cycle
      write(prefix,'(a,i0,a)') 'root_',c,'_'
      write(u,'(a,i0)') trim(prefix)//'index=',c
      write(u,'(a,es25.16e3)') trim(prefix)//'omega_real=',real(z)
      write(u,'(a,es25.16e3)') trim(prefix)//'gamma=',aimag(z)
      write(u,'(a,2(es25.16e3,1x))') trim(prefix)//'determinant_residual=',real(residual),aimag(residual)
      write(u,'(a)') trim(prefix)//'root_status=converged'
      write(u,'(a)') trim(prefix)//'diagnostic_status='//trim(diagnostic_status)
      if(.not.diagnostics_ok) cycle
      write(u,'(a)') trim(prefix)//'field_convention=Ex_real_1_Ex_imag_0'
      do s=1,3
        write(u,'(a,i0,a,2(es25.16e3,1x))') trim(prefix)//'electric_',s,'=',real(electric(s)),aimag(electric(s))
        write(u,'(a,i0,a,2(es25.16e3,1x))') trim(prefix)//'magnetic_',s,'=',real(magnetic(s)),aimag(magnetic(s))
      enddo
      write(u,'(a,es25.16e3)') trim(prefix)//'wave_energy=',energy
      write(u,'(a)') trim(prefix)//'ellipticity=unavailable'
      if(heat_available) then
        write(u,'(a)') trim(prefix)//'energy_transfer_status=available'
      else
        write(u,'(a)') trim(prefix)//'energy_transfer_status=unavailable_near_zero_real_frequency'
      endif
      do s=1,nspec
        write(u,'(a,i0,a,7(es25.16e3,1x))') trim(prefix)//'species_',s,'=', &
             qs(s),ms(s),transfer(s),mechanism(:,s)
        write(u,'(a,i0,a,2(es25.16e3,1x))') trim(prefix)//'density_',s,'=',real(density(s)),aimag(density(s))
        do j=1,3
          write(u,'(a,i0,a,i0,a,2(es25.16e3,1x))') trim(prefix)//'velocity_',s,'_',j,'=', &
               real(velocity(j,s)),aimag(velocity(j,s))
        enddo
      enddo
    enddo
    count_targeted_disp=.false.; elapsed=MPI_Wtime()-started
    if(proc0) then
      if(ios==0) then
        write(u,'(a,i0)') 'diagnostic_failures=',diagnostic_failures
        write(u,'(a,i0)') 'additional_disp_calls=',targeted_disp_calls
        write(u,'(a,es25.16e3)') 'additional_wall_seconds=',elapsed
        if(diagnostic_failures>0.and.overall=='success') overall='diagnostic_partial_failure'
        write(u,'(a)') 'overall_search_status='//trim(overall)
        close(u,iostat=ios)
      endif
      if(ios/=0.or.overall/='success') operation_status=1
    endif
    call mpi_bcast(operation_status,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
  end subroutine run_all_unstable_modes

  subroutine normalize(z,value,status)
    ! Log-polar division by (z*vA)**6 avoids forming a tiny/huge sixth power.
    ! Preserve magnitude as well as phase; report unrepresentable results rather than clipping.
    complex(nyq_dp), intent(in) :: z
    complex(nyq_dp), intent(inout) :: value
    integer, intent(out) :: status
    real(nyq_dp) :: sf,sz,lf,lz,amplitude_log
    complex(nyq_dp) :: uf,uz
    status=0
    sf=max(abs(real(value,nyq_dp)),abs(aimag(value)))
    sz=max(abs(real(z,nyq_dp)),abs(aimag(z)))
    uf=value/sf; uz=z/sz
    lf=log(sf)+log(abs(uf)); lz=log(sz)+log(abs(uz))+log(vA)
    amplitude_log=lf-6*lz
    if (amplitude_log>log(huge(1._nyq_dp)).or. &
        amplitude_log<log(tiny(1._nyq_dp))+log(epsilon(1._nyq_dp))) then
      status=101
      return
    endif
    uf=uf/abs(uf); uz=uz/abs(uz)
    value=exp(amplitude_log)*uf*conjg(uz)**6
  end subroutine
end module
