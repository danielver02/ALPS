program GPR_to_ALPS 
  implicit none
  character(500) :: file_in, file_out
  integer :: unit_in=11
  integer :: unit_out=12
  integer :: interval

  integer :: ivperp, ivpar
  integer :: nvperp, nvpar
  integer :: tmp_in

  double precision :: valfven
  double precision :: dvperp, dvpar
  double precision :: euler
  
  double precision, dimension(:), allocatable :: vperp_in
  double precision, dimension(:), allocatable :: vpar_in
  double precision, dimension (:,:), allocatable :: ff_in

  double precision, dimension(:), allocatable :: vpar_out
  double precision, dimension(:), allocatable :: vperp_out
  double precision, dimension (:,:), allocatable :: ff_out
  double precision :: tmp_std
  
  call set_parameters
  
  call allocate_arrays
    
  call read_in_arrays

  call normalize_arrays
  
  call deallocate_arrays
  
contains

  subroutine set_parameters
    implicit none

    write(*,'(a)')'SET PARAMETERS'

    interval=825
    nvperp=50
    nvpar=50
    write(file_in,'(a,i0,a)')'Interpolated_',interval,'.csv'
    write(file_out,'(a,i0,a)')'GRP_ALPS_int',interval,'.1.array'
    valfven=54.d0
    
  end subroutine set_parameters
  
  subroutine allocate_arrays
    implicit none

    write(*,'(a)')'ALLOCATE ARRAYS'

    allocate(vperp_in(0:nvperp));vperp_in=0.d0
    allocate(vpar_in(-nvpar:nvpar));vpar_in=0.d0
    allocate(ff_in(0:nvperp,-nvpar:nvpar));ff_in=0.d0

    allocate(vperp_out(0:nvperp));vperp_out=0.d0
    allocate(vpar_out(-nvpar:nvpar));vpar_out=0.d0
    allocate(ff_out(0:nvperp,-nvpar:nvpar));ff_out=0.d0

    euler=exp(1.d0)
    write(*,*)euler
    
  end subroutine allocate_arrays

  subroutine read_in_arrays
    implicit none
    write(*,'(a)')'READ IN ARRAYS'
    open (unit=unit_in,file=trim(file_in),status='old',action='read')
    read(unit_in,*)
    do ivperp=0,nvperp
       do ivpar=-nvpar,nvpar
          read(unit_in,*)tmp_in,ff_in(ivperp,ivpar),tmp_std,vperp_in(ivperp),vpar_in(ivpar)
          write(*,*)vperp_in(ivperp),vpar_in(ivpar),ff_in(ivperp,ivpar)          
       enddo
    enddo
    close(unit_in)

  end subroutine read_in_arrays

  subroutine normalize_arrays
    implicit none
    write(*,'(a)')'NORMALIZE ARRAYS'

    vperp_out(:)=vperp_in(:)/valfven
    vpar_out(:)=vpar_in(:)/valfven
    
    dvperp=vperp_out(1)-vperp_out(0)
    dvpar=vpar_out(1)-vpar_out(0)

    open (unit=unit_out,file=trim(file_out),status='replace')
    do ivperp=0,nvperp
       do ivpar=-nvpar,nvpar
          ff_out(ivperp,ivpar)=euler**(ff_in(ivperp,ivpar))
          write(unit_out,'(3es14.4)')vperp_out(ivperp),vpar_out(ivpar),ff_out(ivperp,ivpar)
       enddo
    enddo
    close(unit_out)
    
  end subroutine normalize_arrays
    
  subroutine deallocate_arrays
    implicit none
    write(*,'(a)')'DEALLOCATE ARRAYS'

    deallocate(vperp_in,vpar_in,ff_in)
    deallocate(vperp_out,vpar_out,ff_out)
    
  end subroutine deallocate_arrays
   
  
end program GPR_to_ALPS
