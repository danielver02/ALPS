program make_plane_cases
  implicit none
  integer :: u,l
  character(64) :: name
  call plane('mirror_plane',3,4,.4d0,.06d0,.false.,.false.,1,1,2.d0,.true.)
  call plane('reverse_plane',4,3,.06d0,.4d0,.false.,.false.,1,1,2.d0,.true.)
  call plane('stable_plane',3,4,.4d0,.06d0,.false.,.false.,1,1,1.d0,.true.)
  call plane('coordinates_linear',3,4,.4d0,.06d0,.false.,.false.,3,2,2.d0,.false.)
  call plane('coordinates_log',3,4,.8d0,.16d0,.true.,.true.,3,2,2.d0,.false.)
  call plane('coordinates_reverse_log',4,3,.16d0,.8d0,.true.,.true.,2,3,2.d0,.false.)
  call plane('coordinates_mixed',3,4,.4d0,.16d0,.false.,.true.,3,2,2.d0,.false.)
  call plane('coordinates_polar',1,2,60.d0,.4d0,.false.,.false.,3,2,2.d0,.false.)
  call plane('coordinates_polar_log',1,2,60.d0,.4d0,.true.,.true.,3,2,2.d0,.false.)
  call plane('coordinates_magnitude',2,1,.4d0,60.d0,.false.,.false.,2,3,2.d0,.false.)
  call plane('coordinates_skew',3,1,.4d0,70.d0,.false.,.false.,3,2,2.d0,.false.)
  call plane('magnitude_component',2,3,.4d0,.45d0,.false.,.false.,2,3,2.d0,.false.)
contains
  subroutine plane(name,outer,inner,end_outer,end_inner,log_outer,log_inner,res_outer,res_inner,alpha,growth)
    character(*), intent(in) :: name
    integer, intent(in) :: outer,inner,res_outer,res_inner
    real(8), intent(in) :: end_outer,end_inner,alpha
    logical, intent(in) :: log_outer,log_inner,growth
    open(newunit=u,file=name//'.in',status='replace')
    write(u,'(a)') '&system'
    write(u,'(a)') ' kperp=.2,kpar=.04,nspec=2,nperp=4,npar=4,vA=1.d-4,'
    write(u,'(a)') ' use_map=T,nroots=2,writeOut=F,Bessel_zero=1.d-45,'
    write(u,'(a)') ' positions_principal=3,n_resonance_interval=100,Tlim=.01,scan_option=5,n_scan=2'
    write(u,'(a)') '/'
    write(u,'(a)') '&spec_1'
    write(u,'(a)') ' nn=1,qq=1,mm=1,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T'
    write(u,'(a)') '/'
    write(u,'(a)') '&bM_spec_1'
    write(u,'(a,es25.16,a)') ' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=10,bM_alphas=',alpha,',bM_pdrifts=0'
    write(u,'(a)') '/'
    write(u,'(a)') '&spec_2'
    write(u,'(a)') ' nn=1,qq=-1,mm=5.44617021487d-4,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T'
    write(u,'(a)') '/'
    write(u,'(a)') '&bM_spec_2'
    write(u,'(a)') ' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=10,bM_alphas=1,bM_pdrifts=0'
    write(u,'(a)') '/'
    write(u,'(a)') '&nyquist'
    write(u,'(a)') ' nyq_omega_min=-.05,nyq_omega_max=.05,nyq_gamma_max=.08,'
    write(u,'(a,l1,a)') ' nyq_find_max_growth=',growth,',nyq_growth_spacing="log",nyq_growth_tolerance=1.d-4,'
    write(u,'(a)') ' nyq_sampling%max_depth=32'
    write(u,'(a)') '/'
    call segment(1,outer,end_outer,log_outer,res_outer)
    call segment(2,inner,end_inner,log_inner,res_inner)
    close(u)
  end subroutine
  subroutine segment(index,type_s,swf,logarithmic,nres)
    integer, intent(in) :: index,type_s,nres
    real(8), intent(in) :: swf
    logical, intent(in) :: logarithmic
    write(u,'(a,i0)') '&scan_input_',index
    write(u,'(a,i0,a,es25.16,a,l1,a,i0,a)') &
        ' scan_type=',type_s,',swi=0,swf=',swf,',swlog=',logarithmic,',ns=2,nres=',nres,',heating=F,eigen=F'
    write(u,'(a)') '/'
  end subroutine
end program
