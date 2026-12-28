!Copyright (c) 2023, Kristopher G. Klein and Daniel Verscharen
!All rights reserved.
!
!This source code is licensed under the BSD-style license found in the
!LICENSE file in the root directory of this source tree.
!
!===============================================================================
!I                                                                             I
!I                              A  L  P  S                                     I
!I                     Arbitrary Linear Plasma Solver                          I
!I                                                                             I
!I                              Version 1.0                                    I
!I                                                                             I
!I  Kristopher Klein   (kgklein@arizona.edu)                                   I
!I  Daniel Verscharen  (d.verscharen@ucl.ac.uk)                                I
!I                                                                             I
!===============================================================================

module alps_distribution_analyt
  !! This module evaluates a pre-defined function for f0. This is an alternative
  !! to the use of an f0 table or a bi-Maxwellian approximation.
  !! This function can be used to define f0 for the integration or for the analytic
  !! continuation (or both).
  implicit none

  public :: distribution_analyt

contains

double complex function distribution_analyt(is,pperp,ppar)
!! This function returns the pre-defined function as f0.
  implicit none

  integer, intent(in) :: is
  !! Index of species.

  double precision :: pperp
  !! Perpendicular momentum.

  double complex :: ppar
  !! Parallel momentum.

  double complex :: f0
  !! Value of the distribution function.

  double precision :: pi
  !! Pi.

  double precision :: beta
  !! Plasma beta.

  double precision :: ms
  !! Mass of species.

   double complex :: heaviside1, heaviside2, c1, c2
  double precision :: alpha, r1,delta,ppar_isec, Pparbulk, norm, wd

  pi=atan(1.d0)*4.d0


  ! This function defines the f0 table for the creation of distributions and for the analytic continuation.
  ! Ensure that the distribution is normalised. generate_distribution can do this automatically, but the fit
  ! routine of ALPS will not do this.
  ! Define the function for however many species you would like to do this.

  ! Remember that ppar is a complex variable. For most functions, this should not make a difference.
  ! In the following, define the complex f0 function of pperp and ppar for any number of species as needed.
  ! Only those species that are set to have either distributionS=0 in the generate_distribution input file or
  ! those species that have ff=0 in the ALPS input file will be treated in this way.
  ! Any other cases for species will be ignored.


  select case(is)

    case(1) ! Species 1

  beta=1.d0
  ms=1.d0
  alpha=0.6d0
  r1=5.d0
  delta=2.d0
  
  norm=1.d0
  Pparbulk=-1.7171d-002
  
  !wd00
  !wd=3d-1
  !norm=3.6310d0
  !Pparbulk=-1.7171d-002

  !wd01
  !wd=0.3776776235
  !norm=3.6080E+00
  !Pparbulk=-1.7171d-002

  !wd02
  !wd=0.4754679577
  !norm=3.5735E+00
  !Pparbulk=-1.7171d-002

  !wd03
  !wd=0.5985786945
  !norm=3.5242E+00
  !Pparbulk=-1.7171d-002

  !wd04
  !wd=0.7535659295
  !norm=3.4585E+00
  !Pparbulk=-1.7171d-002

  !wd05
  !wd=0.9486832981
  !norm=3.3781E+00
  !Pparbulk=-1.7171d-002

  !wd06
  !wd=1.1943215117
  !norm=3.2889E+00
  !Pparbulk=-1.7171d-002

  !wd07
  !wd=1.5035617009
  !norm=3.1991E+00
  !Pparbulk=-1.7171d-002

    !wd08
  !wd=1.8928720334
  !norm=3.1164E+00
  !Pparbulk=-1.7171d-002

    !wd09
  !wd=2.3829847042
  !norm=3.0456E+00
  !Pparbulk=-1.7171d-002
  
    !wd10
  !wd=3.0000000000
  !norm=2.9886E+00
  !Pparbulk=-1.7171d-002

    !wd11
  !wd=3.7767762354
  !norm=2.9446E+00
  !Pparbulk=-1.7171d-002

    !wd12
  !wd=4.7546795774
  !norm=2.9117E+00
  !Pparbulk=-1.7171d-002

    !wd13
  !wd=5.9857869449
  !norm=2.8875E+00
  !Pparbulk=-1.7171d-002

    !wd14
  !wd=7.5356592945
  !norm=2.8700E+00
  !Pparbulk=-1.7171d-002

    !wd15
  !wd=9.4868329805
  !norm=2.8574E+00
  !Pparbulk=-1.7171d-002

    !wd16
  !wd=11.9432151166
  !norm=2.8485E+00
  !Pparbulk=-1.7171d-002

    !wd17
  !wd=15.0356170088
  !norm=2.8425E+00
  !Pparbulk=-1.7171d-002

    !wd18
  !wd=18.9287203344
  !norm=2.8385E+00
  !Pparbulk=-1.7171d-002

    !wd19
  !wd=23.8298470417
  !norm=2.8362E+00
  !Pparbulk=-1.7171d-002

    !wd20
  !wd=30.0000000000
  !norm=2.8351E+00
  !Pparbulk=-1.7171d-002

  
  ! These values come from plot_initial_distributions
  !Pparbulk=-2.4617250292673067d-002*sqrt(ms*beta)
  !norm=4.9122368413132458d0*sqrt((beta*ms)**3)


  ppar_isec=sqrt(beta*ms)*sqrt((1.d0+2.d0/alpha)*(((1.d0/r1)**alpha)-((1.d0/r1)**delta)))


  ! c1 and c2 from the paper are normalised in units of
  ! the thermal speed w0e^2.


    c1=(1.d0+2.d0/alpha)*(1.d0-(1.d0/r1)**alpha)+&
      (pperp*pperp*(1.d0-r1**delta)+(ppar-Pparbulk)**2)/(ms*beta)

    c2=(1.d0+2.d0/alpha)*(1.d0/r1**alpha)-&
        (pperp**2+(ppar-Pparbulk)**2)/(ms*beta)


  if (real((-2.d0*c1/wd)).GT.50.d0) then
    heaviside1=0.d0
  else
    heaviside1=1.d0/(1.d0+exp(-2.d0*c1/wd))
  endif

  if (real((-2.d0*c2/wd)).GT.50.d0) then
    heaviside2=0.d0
  else
    heaviside2=1.d0/(1.d0+exp(-2.d0*c2/wd))
  endif


  if ((real(ppar)-Pparbulk).GE.ppar_isec) then
    f0=heaviside1+(1.d0-heaviside1)*heaviside2
  else
    f0=heaviside2
  endif


  f0 = f0* (1.d0/norm)*exp( -( (ppar-Pparbulk)**2/( beta * ms) + (pperp**2)/( beta * ms ) ) )


    case(2) ! Species 2

      f0=0.d0


    end select


distribution_analyt=f0

end function


end module
