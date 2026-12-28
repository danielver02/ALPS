program GPR_to_ALPS 
  implicit none
  character(500) :: file_in, file_out_1, file_out_2
  integer :: unit_in=11
  integer :: unit_out=12
  integer :: interval

  integer :: ivperp, ivpar
  integer :: nvperp, nvpar
  integer :: tmp_in

  integer :: nvpar_max, nvperp_max
  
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

    !interval=825    
    !interval=1940
    interval=1930
       
       select case (interval)
       case(825)
          nvperp=50
          nvpar=50
          valfven=54.d0
          nvpar_max=nvpar-1          
       case(1940)
          nvperp=40
          nvpar=40
          valfven=54.d0
          nvpar_max=nvpar-1
       case(1930)
          nvperp=38
          nvpar=38
          valfven=378.d0
          nvpar_max=nvpar
          nvperp_max=nvperp
       case default
          write(*,'(a)')'Unknown Interval Selected... Halting...'
       end select
    write(file_in,'(a,i0,a)')'Interpolated_',interval,'.csv'
    write(file_out_1,'(a,i0,a)')'GPR_ALPS_int',interval,'_v00m.1.array'
    write(file_out_2,'(a,i0,a)')'GPR_ALPS_int',interval,'_v00p.1.array'

    
  end subroutine set_parameters
  
  subroutine allocate_arrays
    implicit none

    write(*,'(a)')'ALLOCATE ARRAYS'

    allocate(vperp_in(-nvperp:nvperp_max));vperp_in=0.d0
    allocate(vpar_in(-nvpar:nvpar_max));vpar_in=0.d0
    allocate(ff_in(-nvperp:nvperp_max,-nvpar:nvpar_max));ff_in=0.d0

    allocate(vperp_out(-nvperp:nvperp-1));vperp_out=0.d0
    allocate(vpar_out(-nvpar:nvpar_max));vpar_out=0.d0
    allocate(ff_out(-nvperp:nvperp_max,-nvpar:nvpar_max));ff_out=0.d0

    !euler=exp(1.d0)
    !write(*,*)euler
    
  end subroutine allocate_arrays

  subroutine read_in_arrays
    implicit none

    integer :: count
    write(*,'(a)')'READ IN ARRAYS'
    open (unit=unit_in,file=trim(file_in),status='old',action='read')
    count=0
    !read in header    
    read(unit_in,*)
    do ivperp=-nvperp,nvperp_max
       do ivpar=-nvpar,nvpar_max
          count=count+1
          read(unit_in,*)tmp_in,ff_in(ivperp,ivpar),tmp_std,vperp_in(ivperp),vpar_in(ivpar)
          !if (ivperp.eq.-nvperp) &
          write(*,*)vperp_in(ivperp),vpar_in(ivpar),ff_in(ivperp,ivpar),count,ivperp,ivpar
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

    open (unit=unit_out,file=trim(file_out_1),status='replace')
    do ivperp=-1,-nvperp,-1
       do ivpar=-nvpar,nvpar_max
          !ff_out(ivperp,ivpar)=euler**(ff_in(ivperp,ivpar))
          ff_out(ivperp,ivpar)=1.d1**(ff_in(ivperp,ivpar))
          write(unit_out,'(3es14.4)')-vperp_out(ivperp),-vpar_out(ivpar),ff_out(ivperp,ivpar)
       enddo
       write(unit_out,*)
    enddo
    close(unit_out)

    open (unit=unit_out,file=trim(file_out_2),status='replace')
    do ivperp=0,nvperp_max
       do ivpar=-nvpar,nvpar_max
          !ff_out(ivperp,ivpar)=euler**(ff_in(ivperp,ivpar))
          ff_out(ivperp,ivpar)=1.d1**(ff_in(ivperp,ivpar))
          write(unit_out,'(3es14.4)')vperp_out(ivperp),-vpar_out(ivpar),ff_out(ivperp,ivpar)
       enddo
       write(unit_out,*)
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
