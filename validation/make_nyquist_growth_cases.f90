program make_growth_cases
  use, intrinsic :: ieee_arithmetic
  implicit none
  character(1024) :: repo
  call get_command_argument(1,repo)
  call make('growth')
  call make('stable',stable=.true.)
  call make('threshold',lower=.1d0)
  call make('default_lower',omit_lower=.true.)
  call make('normalized',normalized=.true.)
  call make('samples',samples=.true.)
  call make('initial_only',tolerance=.3d0)
  call make('iteration_limit',iterations=1)
  call make('budget',budget=10)
  call make('strip_budget',budget=650)
  call make('near_root',depth=8,tolerance=1.d-14,iterations=48)
  call make('invalid_tolerance',tolerance=0.d0)
  call make('negative_tolerance',tolerance=-1.d-4)
  call make('nan_tolerance',tolerance=ieee_value(0.d0,ieee_quiet_nan))
  call make('invalid_iterations',iterations=0)
  call make('horizontal',geometry='horizontal')
  call make('missing_upper',omit_upper=.true.)
contains
  subroutine make(name,lower,tolerance,iterations,budget,depth,geometry,stable,normalized,samples,omit_lower,omit_upper)
    character(*), intent(in) :: name
    character(*), intent(in), optional :: geometry
    real(8), intent(in), optional :: lower,tolerance
    integer, intent(in), optional :: iterations,budget,depth
    logical, intent(in), optional :: stable,normalized,samples,omit_lower,omit_upper
    integer :: input,output,ios
    logical :: is_stable,skip_lower,skip_upper
    character(1024) :: line,base
    is_stable=.false.; skip_lower=.false.; skip_upper=.false.
    if (present(stable)) is_stable=stable
    if (present(omit_lower)) skip_lower=omit_lower
    if (present(omit_upper)) skip_upper=omit_upper
    base='unstable_rectangle.in'
    if (is_stable) base='stable_rectangle.in'
    open(newunit=input,file=trim(repo)//'/tests/data/nyquist/'//trim(base),status='old')
    open(newunit=output,file=name//'.in',status='replace')
    do
      read(input,'(a)',iostat=ios) line
      if (ios/=0) error stop 'missing template nyquist group'
      if (index(adjustl(line),'&nyquist')==1) exit
      write(output,'(a)') trim(line)
    enddo
    close(input)
    write(output,'(a)') '&nyquist nyq_find_max_growth=T,nyq_omega_min=-1,nyq_omega_max=1,'
    if (.not.skip_upper) write(output,'(a)') ' nyq_gamma_max=.2,'
    if (.not.skip_lower) then
      if (present(lower)) then
        write(output,'(a,es25.16)') ' nyq_gamma_min=',lower
      else
        write(output,'(a)') ' nyq_gamma_min=.01,'
      endif
    endif
    write(output,'(a)') ' nyq_sampling%max_depth=32,'
    if (present(tolerance)) write(output,'(a,es25.16)') ' nyq_growth_tolerance=',tolerance
    if (present(iterations)) write(output,'(a,i0)') ' nyq_growth_max_iterations=',iterations
    if (present(budget)) write(output,'(a,i0)') ' nyq_sampling%max_evaluations=',budget
    if (present(depth)) write(output,'(a,i0)') ' nyq_sampling%max_depth=',depth
    if (present(geometry)) write(output,'(a)') ' nyq_geometry="'//geometry//'",'
    if (present(normalized)) write(output,'(a,l1)') ' nyq_normalize_rectangle=',normalized
    if (present(samples)) write(output,'(a,l1)') ' nyq_save_samples=',samples
    write(output,'(a)') '/'
    close(output)
  end subroutine
end program
