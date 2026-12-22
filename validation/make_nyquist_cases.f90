! Analytic bi-Maxwellian integration/physics fixtures; no distribution arrays required.
program make_nyquist_cases
  implicit none
  integer :: u,j
  real(8) :: r
  character(32) :: tag
  call legacy('legacy_root',1,.false.,0,2.d0)
  call legacy('legacy_stable',1,.false.,0,1.d0)
  call legacy('legacy_scan',1,.false.,1,2.d0)
  call legacy('legacy_plane',2,.false.,2,2.d0)
  call legacy('legacy_map',1,.true.,0,2.d0)
  call rect('unstable',-1.d0,1.d0,.01d0,.2d0)
  call rect('stable',-1.d0,1.d0,.01d0,.2d0,alpha=1.d0)
  call rect('positive',.3d0,.5d0,.04d0,.13d0)
  call rect('negative',-.5d0,-.3d0,.04d0,.13d0)
  call rect('positive_excluded',.52d0,.7d0,.04d0,.13d0)
  call rect('negative_excluded',-.7d0,-.52d0,.04d0,.13d0)
  call rect('strict',-1.d0,1.d0,.01d0,.2d0,strict=.true.)
  call rect('expanded',-2.d0,2.d0,.005d0,.4d0,strict=.true.)
  call rect('threshold',-1.d0,1.d0,.1d0,.3d0)
  call rect('reverse_k',-1.d0,1.d0,.01d0,.2d0,kp=-.3d0)
  call rect('reverse_k_positive',.3d0,.5d0,.04d0,.13d0,kp=-.3d0)
  call rect('normalized',-1.d0,1.d0,.01d0,.2d0,norm=.true.)
  call rect('normalized_expanded',-2.d0,2.d0,.005d0,.4d0,norm=.true.,strict=.true.)
  call rect('samples_on',-1.d0,1.d0,.01d0,.2d0,samples=.true.)
  call rect('budget',-1.d0,1.d0,.01d0,.2d0,budget=10)
  call rect('invalid_controls',-1.d0,1.d0,.01d0,.2d0,budget=2)
  call rect('invalid_bounds',-1.d0,1.d0,0.d0,.2d0)
  do j=0,7
    r=10.d0**j
    write(tag,'(a,i0)') 'horizontal_',j
    call horizontal(trim(tag),r)
    if (mod(j,2)==1) then
      write(tag,'(a,i0)') 'closure_',j
      call rect(trim(tag),-r,r,.01d0,r,norm=.true.,strict=.true.)
    endif
  enddo
  open(newunit=u,file='far_tail.in',status='replace')
  call system(3,.false.,0,2.d0,.3d0)
  write(u,'(a)') '&nyquist nyq_geometry="horizontal",nyq_gamma_min=.01,'
  write(u,'(a)') ' nyq_omega_min=1.d6,nyq_omega_max=1.d8 /'
  close(u)
  do j=4,5
    write(tag,'(a,i0)') 'reserved_',j
    open(newunit=u,file=trim(tag)//'.in',status='replace')
    write(u,'(a,i0,a)') '&system scan_option=',j,' /'
    close(u)
  enddo
contains
  subroutine system(operation,mapped,nscan,aniso,kp)
    integer, intent(in) :: operation,nscan
    logical, intent(in) :: mapped
    real(8), intent(in) :: aniso,kp
    write(u,'(a)') '&system'
    write(u,'(a,es24.16)') ' kperp=1.d-3, kpar=',kp
    write(u,'(a)') ' nspec=2,writeOut=F,nperp=4,npar=4,vA=1.d-4,arrayName="nyquist_bimax",'
    if (operation<3) then
      write(u,'(a,l1)') ' nroots=2,use_map=',mapped
    else
      ! Deliberately conflicting old selectors, with no maps/guesses/scans: option 3 must override.
      write(u,'(a)') ' use_map=T,'
    endif
    write(u,'(a)') ' Bessel_zero=1.d-45,secant_method=0,numiter=100,D_threshold=1.d-13,'
    write(u,'(a)') ' D_prec=1.d-5,D_gap=1.d-5,D_tol=1.d-10,positions_principal=3,'
    write(u,'(a)') ' n_resonance_interval=100,Tlim=.01d0,determine_minima=F,'
    write(u,'(a,i0,a,i0,a)') ' scan_option=',operation,',n_scan=',nscan,' /'
    write(u,'(a)') '&spec_1'//new_line('a')//' nn=1,qq=1,mm=1,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T /'
    write(u,'(a)') '&bM_spec_1'//new_line('a')//' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=3,'
    write(u,'(a,es24.16,a)') ' bM_alphas=',aniso,',bM_pdrifts=0 /'
    write(u,'(a)') '&spec_2'//new_line('a')// &
        ' nn=1,qq=-1,mm=5.44617021487d-4,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T /'
    write(u,'(a)') '&bM_spec_2'//new_line('a')// &
        ' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=3,bM_alphas=1,bM_pdrifts=0 /'
  end subroutine
  subroutine rect(name,a,b,c,d,alpha,kp,norm,strict,samples,budget)
    character(*), intent(in) :: name
    real(8), intent(in) :: a,b,c,d
    real(8), intent(in), optional :: alpha,kp
    logical, intent(in), optional :: norm,strict,samples
    integer, intent(in), optional :: budget
    real(8) :: aniso,kparallel
    aniso=2; kparallel=.3d0
    if (present(alpha)) aniso=alpha
    if (present(kp)) kparallel=kp
    open(newunit=u,file=name//'.in',status='replace')
    call system(3,.false.,2,aniso,kparallel)
    write(u,'(a)') '&nyquist nyq_geometry="rectangle",'
    write(u,'(a,es24.16,a,es24.16)') ' nyq_omega_min=',a,',nyq_omega_max=',b
    write(u,'(a,es24.16,a,es24.16)') ' nyq_gamma_min=',c,',nyq_gamma_max=',d
    write(u,'(a)') ' nyq_sampling%max_depth=32,'
    if (present(norm)) write(u,'(a,l1)') ' nyq_normalize_rectangle=',norm
    if (present(samples)) write(u,'(a,l1)') ' nyq_save_samples=',samples
    if (present(budget)) write(u,'(a,i0)') ' nyq_sampling%max_evaluations=',budget
    if (present(strict)) then
      if (strict) write(u,'(a)') ' nyq_sampling%initial_intervals=16,nyq_sampling%phase_limit=.35,'// &
          'nyq_sampling%curvature_limit=.075,nyq_sampling%phase_tolerance=1.d-10,'// &
          'nyq_sampling%integer_tolerance=1.d-10,'
    endif
    write(u,'(a)') '/'
    close(u)
  end subroutine
  subroutine horizontal(name,radius)
    character(*), intent(in) :: name
    real(8), intent(in) :: radius
    open(newunit=u,file=name//'.in',status='replace')
    call system(3,.false.,0,2.d0,.3d0)
    write(u,'(a)') '&nyquist nyq_geometry="horizontal",nyq_gamma_min=.01,'
    write(u,'(a,es24.16,a,es24.16)') ' nyq_omega_min=',-radius,',nyq_omega_max=',radius
    write(u,'(a)') ' nyq_sampling%max_depth=32 /' ! no gamma_max is required
    close(u)
  end subroutine
  subroutine legacy(name,option,mapped,nscan,alpha)
    character(*), intent(in) :: name
    integer, intent(in) :: option,nscan
    logical, intent(in) :: mapped
    real(8), intent(in) :: alpha
    open(newunit=u,file=name//'.in',status='replace')
    call system(option,mapped,nscan,alpha,.3d0)
    write(u,'(a)') '&guess_1'//new_line('a')//' g_om=.5,g_gam=.08 /'
    write(u,'(a)') '&guess_2'//new_line('a')//' g_om=-.5,g_gam=.08 /'
    write(u,'(a)') '&maps_1'//new_line('a')// &
        ' loggridw=F,loggridg=F,omi=-1,omf=1,gami=.01,gamf=.2,ni=5,nr=9 /'
    if (nscan>=1) write(u,'(a)') '&scan_input_1'//new_line('a')// &
        ' scan_type=4,swi=.3,swf=.31,swlog=F,ns=2,nres=1,heating=F,eigen=F /'
    if (nscan==2) write(u,'(a)') '&scan_input_2'//new_line('a')// &
        ' scan_type=3,swi=.001,swf=.002,swlog=F,ns=2,nres=1,heating=F,eigen=F /'
    close(u)
  end subroutine
end program
