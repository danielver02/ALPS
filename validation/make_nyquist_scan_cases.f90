! Fixed-wavevector paths; no new plasma backend or root tracking.
program make_scan_cases
  implicit none
  integer :: u,t,l
  character(64) :: name
  do t=0,4
    do l=0,1
      write(name,'(a,i0,a,i0)') 'coordinates_',t,'_',l
      call plasma(trim(name),.2d0,.1d0,2.d0,1,.false.)
      call controls(.false.)
      call segment(1,t,.4d0,.3d0,l==1,4,3)
      close(u)
    enddo
  enddo
  call plasma('segments',.2d0,.05d0,2.d0,3,.false.)
  call controls(.false.)
  call segment(1,3,0.d0,.4d0,.false.,2,4)
  call segment(2,4,0.d0,.1d0,.true.,2,2)
  call segment(3,0,.3d0,.05d0,.false.,2,1)
  close(u)
  call plasma('magnitude_transition',.2d0,.1d0,2.d0,2,.false.)
  call controls(.false.)
  call segment(1,2,0.d0,.4d0,.false.,2,3)
  call segment(2,3,0.d0,.5d0,.false.,2,2)
  close(u)
  call plasma('mirror_perp',.2d0,.05d0,2.d0,2,.false.)
  call controls(.true.)
  call segment(1,3,0.d0,.3d0,.false.,1,1)
  call segment(2,3,0.d0,.4d0,.false.,1,3)
  close(u)
  call plasma('mirror_parallel',.3d0,.04d0,2.d0,1,.false.)
  call controls(.true.)
  call segment(1,4,0.d0,.06d0,.false.,2,2)
  close(u)
  call plasma('stable',.2d0,.05d0,1.d0,1,.false.)
  call controls(.true.)
  call segment(1,3,0.d0,.4d0,.false.,2,1)
  close(u)
  call plasma('reference',.001d0,.3d0,2.d0,1,.true.)
  write(u,'(a)') '&nyquist nyq_omega_min=-1,nyq_omega_max=1,nyq_gamma_min=.01,nyq_gamma_max=.2,'
  write(u,'(a)') ' nyq_find_max_growth=T,nyq_sampling%max_depth=32 /'
  call segment(1,4,0.d0,.31d0,.false.,1,5)
  close(u)
contains
  subroutine plasma(name,kp,ka,alpha,nsegments,reference)
    character(*), intent(in) :: name
    real(8), intent(in) :: kp,ka,alpha
    integer, intent(in) :: nsegments
    logical, intent(in) :: reference
    real(8) :: beta
    beta=10
    if(reference) beta=3
    open(newunit=u,file=name//'.in',status='replace')
    write(u,'(a)') '&system'
    write(u,'(a,es25.16,a,es25.16,a)') ' kperp=',kp,',kpar=',ka,','
    write(u,'(a)') ' nspec=2,nperp=4,npar=4,vA=1.d-4,use_map=T,nroots=2,writeOut=F,'
    write(u,'(a)') ' Bessel_zero=1.d-45,positions_principal=3,n_resonance_interval=100,Tlim=.01,'
    write(u,'(a,i0,a)') ' scan_option=4,n_scan=',nsegments,' /'
    write(u,'(a)') '&spec_1'
    write(u,'(a)') ' nn=1,qq=1,mm=1,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T'
    write(u,'(a)') '/'
    write(u,'(a)') '&bM_spec_1'
    write(u,'(a,es25.16,a,es25.16,a)') &
        ' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=',beta,',bM_alphas=',alpha,',bM_pdrifts=0'
    write(u,'(a)') '/'
    write(u,'(a)') '&spec_2'
    write(u,'(a)') ' nn=1,qq=-1,mm=5.44617021487d-4,AC_method=1,ff=1,relat=F,log_fit=T,use_bM=T'
    write(u,'(a)') '/'
    write(u,'(a)') '&bM_spec_2'
    write(u,'(a,es25.16,a)') &
        ' bM_nmaxs=500,bM_Bessel_zeros=1.d-50,bM_betas=',beta,',bM_alphas=1,bM_pdrifts=0'
    write(u,'(a)') '/'
  end subroutine
  subroutine controls(growth)
    logical, intent(in) :: growth
    write(u,'(a)') '&nyquist nyq_omega_min=-.05,nyq_omega_max=.05,nyq_gamma_max=.08,'
    write(u,'(a,l1,a)') ' nyq_find_max_growth=',growth,',nyq_growth_spacing="log",nyq_sampling%max_depth=32 /'
  end subroutine
  subroutine segment(index,type_s,swi,swf,logarithmic,ns,nres)
    integer, intent(in) :: index,type_s,ns,nres
    real(8), intent(in) :: swi,swf
    logical, intent(in) :: logarithmic
    write(u,'(a,i0)') '&scan_input_',index
    write(u,'(a,i0,a,es25.16,a,es25.16,a,l1,a,i0,a,i0)') &
        ' scan_type=',type_s,',swi=',swi,',swf=',swf,',swlog=',logarithmic, &
        ',ns=',ns,',nres=',nres
    write(u,'(a)') '/'
  end subroutine
end program
