!PROGRAM FOR REFORMATTING WIND DATA 
!(originally from IDL *.sav files, output into csv files)
!into a normalized vdf that ALPS can recognize
program reformat_wind_delta
  implicit none

  character (20) :: name
  character (100) :: file_in, file_out
  integer :: unit_in, unit_out, unit_out_2, unit_out_3

  real :: vA !Alfven velocity, in km/s
  
  integer :: iperp, ipar !perp and parallel indicies
  integer :: nperp, npar !number of perp, par steps

  real, dimension(:,:), allocatable :: ff !the proton distribution
  real, dimension(:,:), allocatable :: ff_bimax !the proton distribution, 
  !modeled w/ beam & core bimax
  real, dimension(:,:,:), allocatable :: ff_delta !the proton distribution, between bimax and MC

  !the electron distribution, modeled w/ a single maxwellian
  real, dimension(:,:), allocatable :: ff_e
  real, dimension(:,:), allocatable :: ff_e_bimax
  real, dimension(:,:,:), allocatable :: ff_e_delta !the electron distribution, between bimax and MC

  integer :: ndelta, idelta
  real :: alpha
  real, dimension(:,:), allocatable :: delta
  
  real, dimension(:), allocatable :: vperp,vpar !the vperp, vpar grids; in km/s
  real :: dvperp, dvpar !the vperp and vpar spacing, in km/s

  real, dimension(:),allocatable :: pperp,ppar !momentum grid, proton
  real :: dpperp, dppar !momentum spacing

  real, dimension(:),allocatable :: pperp_e,ppar_e !momentum grid, electron
  real :: dpperp_e, dppar_e !momentum spacing, election

  real :: integrate !the value of the integral over ff
  real :: integrate_bimax !the value of the integral over ff_bimax
  real, dimension(:), allocatable :: integrate_delta !the value of the integral over ff
  
  real :: p_drift !the first moment using vpar
  real :: p_drift_bimax !the first moment using vpar from bimax model
  real, dimension(:), allocatable :: p_drift_delta !the first moment using vpar
  
  real :: p_drift_test !the first moment using vpar
  real :: p_drift_bimax_test !the first moment using vpar from bimax model
  real, dimension(:), allocatable :: p_drift_test_delta !the first moment using vpar

  real :: pi

  real :: den

  !ELECTRON PARAMETERS
  real :: beta
  real :: ms, tau, alph
  real :: p_drift_e,p_drift_bimax_e
  real :: p_drift_e_int,p_drift_bimax_e_int
  real, dimension(:), allocatable :: p_drift_e_delta
  real, dimension(:), allocatable :: p_drift_e_delta_int


  real :: max_ff, max_ff_bimax
  real, dimension(:), allocatable :: max_ff_delta

  !selects case
  !integer :: kind=6 !interval 1, using Jada's fits from 210912
  integer :: kind=8!simple, two component vanilla plasma
  !beta=Tperp/Tpar=Tp/Te=1, no beam, no drift

  unit_in=11
  unit_out=12
  unit_out_2=13
  unit_out_3=14

  pi = 4.*atan(1.)

  ndelta=10
  alpha=1./(ndelta-1.)
  allocate(max_ff_delta(ndelta))
  allocate(p_drift_delta(ndelta))
  allocate(integrate_delta(ndelta))
  allocate(p_drift_test_delta(ndelta))
  allocate(p_drift_e_delta(ndelta))
  allocate(p_drift_e_delta_int(ndelta))
  
  integrate=0.; integrate_bimax=0.
  p_drift=0.
  p_drift_bimax=0.
  
  !ELECTRON PARAMETERS

  select case(kind)
  case(0)
     write(name,'(a)')'testcase_0_v01'  
     npar=207
     nperp=190
     !in km/s. Calculated using total proton density from bi-max fit
     vA=64.57636386
     beta=1.0

     ms=5.44662E-4 !me/mi
     tau=3.033909776 !Te/Ti
     alph=1. !Tperp/Tpar|e
     p_drift=0. ; p_drift_bimax=0.

     
  case(1)
     write(name,'(a)')'testcase_1_v01'  
     npar=207
     nperp=190
     !in km/s. Calculated using total proton density from bi-max fit
     vA=64.57636386
     !beta=0.17
     beta=0.1452 !IS THIS THE RIGHT BETA?

     ms=5.44662E-4 !me/mi
     tau=3.0339 !Te/Ti
     alph=1. !Tperp/Tpar|e
     p_drift=0. ; p_drift_bimax=0.

     den=0.380954195
     !den=0.
     
  case(3)
     !write(*,'(a)')'Not Yet Ready. Go to Case 1'
     !stop
     write(name,'(a)')'testcase_3_v01'  
     npar=204
     nperp=179
     !in km/s. Calculated using total proton density from bi-max fit
     vA=66.10801159
     !beta=0.1452 !
     beta=0.127663932778576 !?

     ms=5.44662E-4 !me/mi
     tau=3.003652 !Te/Ti
     alph=1. !Tperp/Tpar|e
     p_drift=0. ; p_drift_bimax=0.

     den=0.4285714286
     !den=0.
  case(5)
     !write(*,'(a)')'Not Yet Ready. Go to Case 1'
     !stop
     write(name,'(a)')'testcase_5_v01'  
     npar=157
     nperp=148
     !in km/s. Calculated using total proton density from bi-max fit
     vA=54.8738314 !?
     !beta=0.1452 !?
     beta=0.116319603003392 !?

     ms=5.44662E-4 !me/mi
     tau=4.54379488 !Te/Ti
     alph=1. !Tperp/Tpar|e
     p_drift=0. ; p_drift_bimax=0.

     den=0.347826087
     !den=0.

   case(6)
     !write(*,'(a)')'Not Yet Ready. Go to Case 1'
     !stop
     write(name,'(a)')'testcase_1_Jada'
     npar=207
     nperp=190
     !in km/s. Calculated using total proton density from bi-max fit
     vA= 63.0939067928239 !?
     beta=0.0919150938597508 !?

     ms=5.44662E-4 !me/mi
     tau=4.55092067475142 !Te/Ti
     alph=1. !Tperp/Tpar|e
     p_drift=0. ; p_drift_bimax=0.

     den=0.495632943554636
     !den=0.
    case(7)
      !write(*,'(a)')'Not Yet Ready. Go to Case 1'
      !stop
      write(name,'(a)')'testcase_3_Jada'
      npar=204
      nperp=179
      !in km/s. Calculated using total proton density from bi-max fit
      vA= 66.4772985363953 !?
      beta=0.0823534529597655 !?

      ms=5.44662E-4 !me/mi
      tau=2.97289788606518 !Te/Ti
      alph=1. !Tperp/Tpar|e
      p_drift=0. ; p_drift_bimax=0.

      den=0.98313419352298
    case(8)
      !write(*,'(a)')'Not Yet Ready. Go to Case 1'
      !stop
      write(name,'(a)')'testcase_5_Wind'
      npar=157
      nperp=148
      !in km/s. Calculated using total proton density from bi-max fit
      vA= 76.398892199550000000000000000000 !?
      beta=0.133731076026593 !?

      ms=5.44662E-4 !me/mi
      tau=0.083179441972520 !Te/Ti
      alph=1. !Tperp/Tpar|e
      p_drift=0. ; p_drift_bimax=0.

      den=0.0764831543530396
      !den=0.
    end select

  vA=vA/sqrt(2.d0)

  write(*,'(a,2es14.4)')'vA norm:',vA
  
  !The Proton Distributions
  allocate(ff(1:nperp,1:npar));ff=0.
  allocate(ff_bimax(1:nperp,1:npar));ff_bimax=0.
  allocate(ff_delta(1:nperp,1:npar,ndelta));ff_delta=0.

  allocate(delta(1:nperp,1:npar));delta=0.
  
  !The electron distributions
  allocate(ff_e(1:nperp,1:npar));ff_e=0.
  allocate(ff_e_bimax(1:nperp,1:npar));ff_e_bimax=0.
  allocate(ff_e_delta(1:nperp,1:npar,ndelta));ff_e_delta=0.

  !The Velocity Grid
  allocate(vperp(1:nperp));vperp=0.
  allocate(vpar(1:npar));vpar=0.

  !The momentum grid, protons
  allocate(pperp(1:nperp));pperp=0.
  allocate(ppar(1:npar));ppar=0.

  !The momentum grid, electrons
  allocate(pperp_e(1:nperp));pperp_e=0.
  allocate(ppar_e(1:npar));ppar_e=0.

  !READ IN unnormalized vdf
  write(file_in,'(3a)')'data/model_vdf.',trim(name),'.csv'
  open(unit=unit_in,file=trim(file_in),status='old',action='read')
  do iperp=1, nperp
     read(unit_in,*)ff(iperp,:)
  enddo
  close(unit_in)

  !READ IN unnormalized vdf, bimax
  write(file_in,'(3a)')'data/bimax_vdf.',trim(name),'.csv'
  open(unit=unit_in,file=trim(file_in),status='old',action='read')
  do iperp=1, nperp
     read(unit_in,*)ff_bimax(iperp,:)
  enddo
  close(unit_in)

  !READ IN vperp grid
  write(file_in,'(3a)')'data/vperp.',trim(name),'.csv'
  open(unit=unit_in,file=trim(file_in),status='old',action='read')
  do iperp=1, nperp
     read(unit_in,*)vperp(iperp)
  enddo
  close(unit_in)
  dvperp=vperp(2)-vperp(1)
  write(*,'(a,2es14.4)')'min, max pperp:',vperp(1)/vA,vperp(nperp)/vA
  
  !READ IN vpar grid
  write(file_in,'(3a)')'data/vpar.',trim(name),'.csv'
  open(unit=unit_in,file=trim(file_in),status='old',action='read')
  read(unit_in,*)vpar(:)
  close(unit_in)
  dvpar=vpar(2)-vpar(1)
  write(*,'(a,2es14.4)')'min, max ppar:',vpar(1)/vA,vpar(npar)/vA
  
  !OUTPUT vperp,vpar,f
  write(file_out,'(3a)')'data/ff_',trim(name),'.dat'
  open(unit=unit_out,file=trim(file_out),status='replace')
  do iperp = 1, nperp
     do ipar =1, npar
        write(unit_out,'(4es14.4)')&
             vperp(iperp),vpar(ipar),ff(iperp,ipar),ff_bimax(iperp,ipar)
        delta(iperp,ipar)=ff(iperp,ipar)-ff_bimax(iperp,ipar)
        do idelta=1,ndelta
           ff_delta(iperp,ipar,idelta)=ff(iperp,ipar)-&
                delta(iperp,ipar)*alpha*(idelta-1.)
        enddo
     enddo
     write(unit_out,*)
  enddo
  close(unit_out)

  !Normalize to Maximum value
  max_ff=maxval(ff)
  max_ff_bimax=maxval(ff_bimax)
  do idelta=1,ndelta
     max_ff_delta(idelta)=maxval(ff_delta(:,:,idelta))
  enddo

  write(*,'(a,2es14.4)')'Max value of norm. f:',max_ff,max_ff_bimax

  !OUTPUT vperp,vpar, (re)normalized f
  write(file_out,'(3a)')'data/ff_norm_',trim(name),'.dat'
  open(unit=unit_out,file=trim(file_out),status='replace')
  write(*,'(2a)')' ==>',trim(file_out)
  do iperp = 1, nperp
     do ipar =1, npar
        write(unit_out,'(4es14.4)')&
             vperp(iperp),vpar(ipar),&
             ff(iperp,ipar)/max_ff,ff_bimax(iperp,ipar)/max_ff_bimax
     enddo
     write(unit_out,*)
  enddo
  close(unit_out)
  
  
  !INTEGRATE f(vperp,vpar)

  dppar=dvpar/vA
  dpperp=dvperp/vA

  write(*,'(a,2es14.4)')'spacing:',dppar,dpperp

  pperp(:)=vperp(:)/vA
  ppar(:)=vpar(:)/vA

  integrate=0.; integrate_bimax=0.
  do iperp=1,nperp
     do ipar=1,npar
        integrate=integrate+dpperp*dppar*2.*pi*ff(iperp,ipar)*pperp(iperp)        
        p_drift=p_drift+dpperp*dppar*2.*pi*ff(iperp,ipar)*pperp(iperp)*ppar(ipar)

        integrate_bimax=integrate_bimax+dpperp*dppar*2.*pi*ff_bimax(iperp,ipar)*pperp(iperp)
        p_drift_bimax=p_drift_bimax+dpperp*dppar*2.*pi*ff_bimax(iperp,ipar)*pperp(iperp)*ppar(ipar)
     enddo
  enddo

  write(*,'(a,2es12.4)')'Total Integrated Proton Values: ',integrate,integrate_bimax

  !NORMALIZE f to int dv f = 1
  ff=ff/integrate
  p_drift=p_drift/integrate
    
  !NORMALIZE f to int dv f = 1
  ff_bimax=ff_bimax/integrate_bimax
  p_drift_bimax=p_drift_bimax/integrate_bimax

  do idelta=1,ndelta
     integrate_delta(idelta)=0.
     p_drift_delta(idelta)=0.
     do iperp=1,nperp
        do ipar=1,npar
           integrate_delta(idelta)=integrate_delta(idelta)+&
                dpperp*dppar*2.*pi*&
                ff_delta(iperp,ipar,idelta)*pperp(iperp)        
           p_drift_delta(idelta)=p_drift_delta(idelta)+dpperp*dppar*2.*pi*&
                ff_delta(iperp,ipar,idelta)*pperp(iperp)*ppar(ipar)

        enddo
     enddo

     write(*,'(a,i3,es12.4)')'Total Integrated Proton Values: ',&
          idelta, integrate_delta(idelta)
     ff_delta(:,:,idelta)=ff_delta(:,:,idelta)/integrate_delta(idelta)
     p_drift_delta(idelta)=p_drift_delta(idelta)/integrate_delta(idelta)
  enddo
  
  integrate=0.; integrate_bimax=0.
  !INTEGRATE f(vperp,vpar)
  do iperp=1,nperp
     do ipar=1,npar
        integrate=integrate+dpperp*dppar*2.*pi*ff(iperp,ipar)*pperp(iperp)
        integrate_bimax=integrate_bimax+dpperp*dppar*2.*pi*ff_bimax(iperp,ipar)*pperp(iperp)
     enddo
  enddo
  write(*,'(a,2es12.4)')'Normalized Integrated Proton Values: ',integrate,integrate_bimax
  write(*,'(a,2es12.4)')'Drift of Protons: ',p_drift,p_drift_bimax

  max_ff_bimax=maxval(ff_bimax)
  max_ff=maxval(ff)

  !OUTPUT vperp, vpar, f in ALPS format
  !write(file_out,'(3a)')'array/',trim(name),'_b1.1.array'
  write(file_out,'(3a)')'array/',trim(name),'_delta0.1.out'
  write(*,'(2a)')' ==>',trim(file_out)
  open(unit=unit_out,file=trim(file_out),status='replace')

  !write(file_out,'(3a)')'array/',trim(name),'_b1_bimax.1.array'
  write(file_out,'(3a,i0,a)')'array/',trim(name),'_delta',ndelta+1,'.1.out'
  write(*,'(2a)')' ==>',trim(file_out)
  open(unit=unit_out_2,file=trim(file_out),status='replace')

  do iperp = 1, nperp
     do ipar =1, npar
        write(unit_out,'(3es14.4)')pperp(iperp),ppar(ipar)-p_drift,ff(iperp,ipar)!/max_ff
        write(unit_out_2,'(3es14.4)')pperp(iperp),ppar(ipar)-p_drift_bimax,ff_bimax(iperp,ipar)!/max_ff_bimax
     enddo
     write(unit_out,*)
     write(unit_out_2,*)
  enddo
  close(unit_out);close(unit_out_2)

  do idelta=1,ndelta
     write(file_out,'(3a,i0,a)')&
          'array/',trim(name),'_delta',idelta,'.1.out'
     write(*,'(2a)')' ==>',trim(file_out)
     open(unit=unit_out,file=trim(file_out),status='replace')
     do iperp = 1, nperp
        do ipar =1, npar
           write(unit_out,'(3es14.4)')&
                pperp(iperp),ppar(ipar)-p_drift_delta(idelta),&
                ff_delta(iperp,ipar,idelta)
        enddo
        write(unit_out,*)
     enddo
     close(unit_out)     
  enddo
  
  integrate=0.
  integrate_bimax=0.

  p_drift_test=0.
  p_drift_bimax_test=0.
  p_drift_test_delta=0.
  
  integrate=0.; integrate_bimax=0.
  integrate_delta=0.
  do iperp=1,nperp
     do ipar=1,npar
        integrate=integrate+dpperp*dppar*2.*pi*ff(iperp,ipar)*pperp(iperp)        
        p_drift_test=p_drift_test+dpperp*dppar*2.*pi*ff(iperp,ipar)*pperp(iperp)*(ppar(ipar)-p_drift)

        integrate_bimax=integrate_bimax+dpperp*dppar*2.*pi*ff_bimax(iperp,ipar)*pperp(iperp)
        p_drift_bimax_test=p_drift_bimax_test+dpperp*dppar*2.*pi*ff_bimax(iperp,ipar)*pperp(iperp)*(ppar(ipar)-p_drift_bimax)
        do idelta=1,ndelta
           integrate_delta(idelta)=integrate_delta(idelta)+&
                dpperp*dppar*2.*pi*ff_delta(iperp,ipar,idelta)*pperp(iperp)
           p_drift_test_delta(idelta)=p_drift_test_delta(idelta)+&
                dpperp*dppar*2.*pi*ff_delta(iperp,ipar,idelta)*pperp(iperp)*(ppar(ipar)-p_drift_delta(idelta))
        enddo
     enddo
  enddo

  p_drift_test=p_drift_test/integrate
  p_drift_bimax_test=p_drift_bimax_test/integrate_bimax
  do idelta=1,ndelta
     p_drift_test_delta(idelta)=p_drift_test_delta(idelta)/&
          integrate_delta(idelta)
  enddo

  write(*,'(a,2es14.4)')'Net Proton Current:',p_drift_test,p_drift_bimax_test
  do idelta=1,ndelta
     write(*,'(a,i3,es14.4)')'Net Proton Current :',&
          idelta,p_drift_test_delta(idelta)
  enddo
  
  !LET US OUTPUT THE ELECTRONS IN THIS SAME FILE FORMAT, ON THIS SAME GRID
  
  !p_drift_e=p_drift*(ms)
  !p_drift_bimax_e=p_drift_bimax*(ms)

  p_drift_e=0.d0
  p_drift_bimax_e=0.d0
  p_drift_e_delta=0.d0
  
  integrate=0.; integrate_bimax=0.; integrate_delta=0.
	  
  dpperp_e=dpperp*sqrt(ms*tau)
  dppar_e=dppar*sqrt(ms*tau)

  !consider widening?
  
  pperp_e(:)=pperp(:)*sqrt(ms*tau)
  ppar_e(:)=ppar(:)*sqrt(ms*tau)

  p_drift_e_int=0.
  p_drift_bimax_e_int=0.
  p_drift_e_delta_int=0.
  
  do iperp = 1, nperp
     do ipar = 1, npar
        ff_e(iperp,ipar)=exp( -(( (ppar_e(ipar)-p_drift_e)**2.d0)/&
             ( beta * ms * tau*(1.+den))&
             + (pperp_e(iperp)**2.d0)/( tau *beta * ms * alph*(1.+den)) ) )

        ff_e_bimax(iperp,ipar)=exp( -(( (ppar_e(ipar)-p_drift_bimax_e)**2.d0)/&
             ( beta * ms * tau*(1.+den))&
             + (pperp_e(iperp)**2.d0)/( tau *beta * ms * alph*(1.+den)) ) )

        do idelta=1,ndelta
           ff_e_delta(iperp,ipar,idelta)=&
                exp( -(( (ppar_e(ipar)-p_drift_e_delta(idelta))**2.d0)/&
             ( beta * ms * tau*(1.+den))&
             + (pperp_e(iperp)**2.d0)/( tau *beta * ms * alph*(1.+den)) ) )
        enddo
        
        integrate=integrate+dpperp_e*dppar_e*2.*pi*ff_e(iperp,ipar)*pperp_e(iperp)
        integrate_bimax=integrate_bimax+dpperp_e*dppar_e*2.*pi*ff_e_bimax(iperp,ipar)*pperp_e(iperp)


        p_drift_e_int = p_drift_e_int + dpperp_e*dppar_e*2.*pi*ff_e(iperp,ipar)*pperp_e(iperp)*ppar_e(ipar)
        p_drift_bimax_e_int = p_drift_bimax_e_int + dpperp_e*dppar_e*2.*pi*ff_e_bimax(iperp,ipar)*pperp_e(iperp)*ppar_e(ipar)

        do idelta=1,ndelta
           integrate_delta(idelta)=integrate_delta(idelta)+&
                dpperp_e*dppar_e*2.*pi*&
                ff_e_delta(iperp,ipar,idelta)*pperp_e(iperp)
           p_drift_e_delta_int(idelta) = p_drift_e_delta_int(idelta) + &
                dpperp_e*dppar_e*2.*pi*&
                ff_e_delta(iperp,ipar,idelta)*pperp_e(iperp)*ppar_e(ipar)
        enddo
        
     enddo
  enddo
  !NORMALIZE f to int dv f = 1
  ff_e=ff_e/integrate
  p_drift_e_int=p_drift_e_int/integrate

  ff_e_bimax=ff_e_bimax/integrate_bimax
  p_drift_bimax_e_int=p_drift_bimax_e_int/integrate

  do idelta=1,ndelta
     ff_e_delta(:,:,idelta)=ff_e_delta(:,:,idelta)/integrate_delta(idelta)
     p_drift_e_delta_int(idelta)=&
          p_drift_e_delta_int(idelta)/integrate_delta(idelta)
  enddo
  

  !INTEGRATE f(vperp,vpar)
  integrate=0.; integrate_bimax=0.;integrate_delta=0.
  do iperp=1,nperp
     do ipar=1,npar
        integrate=integrate+dpperp_e*dppar_e*2.*pi*ff_e(iperp,ipar)*pperp_e(iperp)
        integrate_bimax=integrate_bimax+dpperp_e*dppar_e*2.*pi*ff_e_bimax(iperp,ipar)*pperp_e(iperp)
        do idelta=1,ndelta
           integrate_delta(idelta)=integrate_delta(idelta)+&
                dpperp_e*dppar_e*2.*pi*&
                ff_e_delta(iperp,ipar,idelta)*pperp_e(iperp)
        enddo
     enddo
  enddo
  write(*,'(a,2es14.4)')'normalized electrons: ',integrate,integrate_bimax
  write(*,'(a,2es14.4)')'net electron current: ',p_drift_e_int,p_drift_bimax_e_int

  !write(*,'(a,2es14.4)')'actual drift speeds: ',p_drift_e_int/ms, p_drift
  !write(*,'(a,2es14.4)')'bi-max drift speeds: ',p_drift_bimax_e_int/ms, p_drift_bimax
  
  !OUTPUT vperp, vpar, f in ALPS format
  write(file_out,'(3a)')'array/',trim(name),'_b1.2.array'
  open(unit=unit_out,file=trim(file_out),status='replace')
  write(*,'(2a)')' ==>',trim(file_out)

  write(file_out,'(3a)')'array/',trim(name),'_b1_bimax.2.array'
  open(unit=unit_out_2,file=trim(file_out),status='replace')
  write(*,'(2a)')' ==>',trim(file_out)
  
  do iperp = 1, nperp
     do ipar =1, npar
        !write(unit_out,'(3es14.4)')vperp(iperp)/vA,(vpar(ipar)-upar_bimax)/vA,ff_bimax(iperp,ipar)
        write(unit_out,'(3es14.4)')pperp_e(iperp),ppar_e(ipar),ff_e(iperp,ipar)
        write(unit_out_2,'(3es14.4)')pperp_e(iperp),ppar_e(ipar),ff_e_bimax(iperp,ipar)
     enddo
     write(unit_out,*)
     write(unit_out_2,*)
  enddo
  close(unit_out);close(unit_out_2)

  do idelta=1,ndelta
     write(file_out,'(3a,i0,a)')&
          'array/',trim(name),'_delta',idelta,'.2.array'
     write(*,'(2a)')' ==>',trim(file_out)
     open(unit=unit_out,file=trim(file_out),status='replace')
     do iperp = 1, nperp
        do ipar =1, npar
           write(unit_out,'(3es14.4)')&
                pperp_e(iperp),ppar_e(ipar),ff_e_delta(iperp,ipar,idelta)
        enddo
        write(unit_out,*)
     enddo
     close(unit_out)     
  enddo

  !IS THE SYSTEM QUASINEUTRAL:
  !sum_s n_s q_s = 0
  !(it should be by our integration trick)
  !AND DOES IT HAVE ZERO NET CURRENT:
  !sum_s n_s v_s q_s

end program reformat_wind_delta
