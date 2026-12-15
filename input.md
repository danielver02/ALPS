# ALPS Input

This is a reference for the key input parameters used by ALPS.

## Namelists in execution input files.

The following namelists and associated input parameters are read in by ALPS from the input file.

### *&system*  
General system parameters.

**`profile_startup`**
Optional logical in `&system`, default `.false.`. 
When enabled, rank 0 reports elapsed wall time in seconds using `MPI_Wtime`.
This includes 

- VDF input, 
- original-grid processing, 
- relativistic preparation (if applicable), 
- spline matrix/solve/evaluation, 
- postprocessing,
- diagnostic output, 
- analytic-continuation fitting, and total 
- VDF startup before the first dispersion calculation. 

Species timings are summed. 
Detailed reporting is independent of `writeOut`.

**`kperp`**  
Initial perpendicular wavevector $k_{\perp} d_{ref}$.

**`kpar`**  
Initial parallel wavevector $k_{\parallel} d_{ref}$.

**`nspec`**   
Number of plasma species.

**`nroots`**   
Number of dispersion solutions to find and follow.

**`use_map`**   
Choice of:  

- True: Searching for roots over a map in complex frequency space (see &maps_1 namelist).  
- False: Input `nroots` guesses for solutions (see &guess_1 namelist).

**`writeOut`**  
Write or suppress output to screen.

**`nperp`**  
Perpendicular momentum space resolution, $N_{\perp}$.
The input file must have $N_{\perp}+1$ values spanning parallel momentum space.

**`npar`**  
Parallel momentum space resolution, $N_{\parallel}$.
The input file must have $N_{\parallel}+1$ values spanning parallel momentum space.

**`vA`**  
Alfven velocity using the mass density of the reference species, 
normalized to the speed of light, $v_{A,ref}/c$.

**`arrayName`**  
Name of input array, located in 'distribution' folder.

**`Bessel_zero`**  
Maximum amplitude of Bessel function to determine `nmax`.

**`secant_method`**  
Selection for root finding method.

- 0: *secant method from NHDS.* Uses full secant steps and declares convergence when the **magnitude of the dispersion determinant** falls below `D_threshold`.
- 1: *rtsec method from PLUME.* Applies half of each calculated secant step and stops when the calculated **step magnitude** falls below `D_tol`, or the determinant is exactly zero.
- 2: *Secant method with oscillation control (default):* Adds adaptive damping, caps steps at 10% of the current frequency magnitude, and switches to a regularized finite-difference Newton step after repeated detections of revisited frequencies; convergence uses `D_threshold`.

All three use `D_prec` to construct a second initial frequency and `numiter` to limit iterations.

**`numiter`**  
Maximum number of iterations in secant method.

**`D_threshold`**  
Minimum threshold for secant methods 0 and 2.

**`D_prec`**  
Size of bounding region for secant method.

**`D_gap`**  
Size of allowable difference between roots.

**`D_tol`**  
Tolerance for secant method = 1, rtsec.

**`positions_principal`**  
Number of parallel momentum steps distant from the resonant momentum
included in the numerical calculation of Verscharen et al 2018, Eqn 3.5, $M_{I}$.

**`n_resonance_interval`**  
How many steps should be used to integrate around the resonance,
$M_{P}$, used for integrating near poles (see section 3.1 of Verscharen et al 2018).

**`Tlim`**  
Threshold for analytical principal-value integration, $t_{\mathrm{lim}}$.

**`determine_minima`**  
If true, after map search, determine minima and refine solutions.

**`scan_option`**  
Select case for wavevector scans:

- 1: Consecutive scans along input paths in wavevector space,  
- 2: Double scan over wavevector plane.

**`n_scan`**  
Number of wavevector scans.  
0 turns off wavevector scans.  
Must be 1 or larger for `scan_option`=1.  
Must be set to 2 for `scan_option`=2.  


### *&fitting_params*

Optional global Levenberg–Marquardt (LM) settings shared by all numerical species using `AC_method=1`, 
for both nonrelativistic and relativistic cases. 
Omission of the full list or individual keys retains the defaults below.

```fortran
&fitting_params
    maxsteps_fit       = 500
    lambda_initial_fit = 1.d0
    lambdafac_fit      = 1.d1
    epsilon_fit        = 1.d-8
/
```

**`maxsteps_fit`** (integer): 
maximum LM fitting iterations.

**`lambda_initial_fit`** (double precision): 
initial LM damping parameter.

**`lambdafac_fit`** (double precision): 
damping multiplier when a trial increases the sum of squared residuals, and divisor otherwise.

**`epsilon_fit`** (double precision): 
convergence threshold for the absolute change in the sum of squared residuals, not the residual itself.

LM parameter files are written during fitting; fit-result diagnostics are
controlled by `writeOut`.

Methods 0 and 2 do not require this name list. 
Method 2 uses `&poly_spec_j`; mixed method-1
and method-2 species use their respective configurations independently.

### *&relativistic_params*

Settings shared by all relativistic species. 
ALPS reads this group when any `&spec_*` block sets `relat=T`, 
after reading all species and before sizing fit arrays. 

```fortran
&relativistic_params
  ngamma = 500
  npparbar = 500
  rel_cache = 'auto'
  rel_cache_dir = 'distribution/'
/
```

The cache is a reusable snapshot of the completed relativistic interpolation. 
ALPS still reads the original ASCII VDF, but with rel_cache='auto' it first checks whether it has already calculated the transformed grids, normalized distribution, and derivatives for those inputs. 
These arrays are saved in a binary file, which preserves every floating-point bit without rounding values into ASCII text. 
The long filename is an automatically generated fingerprint of the VDF contents, interpolation settings, and computational build. 
Matching inputs can reuse the same file across runs or species; changing relevant inputs produces a different fingerprint. 
Before loading, ALPS checks compatibility and a checksum to detect damage. 
If the cache is missing or invalid, ALPS simply calculates the interpolation again and saves a fresh copy. 
The original VDF files remain the authoritative inputs, and fitting and dispersion calculations continue normally.

An absent or empty group uses `ngamma=100`, `npparbar=200`, `rel_cache='off'`, and
`rel_cache_dir='distribution/'`. 
Partial groups retain defaults for omitted fields.
When no species is relativistic, the entire group is ignored, including validation.

**`ngamma`**
Relativistic momentum space resolution, $N_{\Gamma}$.
Requires `ngamma >= 2` when a relativistic species is present.

**`npparbar`**
Relativistic parallel momentum space resolution, $N_{\bar{p}_{\parallel}}$.
Requires `npparbar >= 4` to keep the existing three-point resonance stencil in the interior.

**`rel_cache`**
Optional `&relativistic_params` character parameter, default `'off'`. Modes are case-insensitive:

- `'off'`: construct the relativistic representation normally, without cache identity or file access.
- `'auto'`: load a fully validated entry, or construct and save one on a miss.
- `'refresh'`: construct every relativistic species and atomically replace its entry.

**`rel_cache_dir`**
Optional `&relativistic_params` character parameter, default `'distribution/'`.
The directory must already exist.
Only rank 0 accesses entries.
Missing/unwritable storage, incompatible entries, and integrity failures fall back to normal calculation. Invalid modes are input errors.
Existing relativistic diagnostic files are still written, including on cache hits and when `writeOut=.false.`.
Analytic-continuation fitting is always performed normally.

Entries are identified by numerical VDF contents, coordinates, construction settings, and strict executable/library compatibility, independently of filenames and species
indices.

### *&guess_m*  
Initial guess of complex frequency for $m$th solution.  
Only used when `use_map`=.false.  
Need to have number of name lists equal to `nroots`.

**`g_om`**  
Guess for real solution $\omega_{r}/\Omega_{ref} $.

**`g_gam`**  
Guess for imaginary solution $\gamma/\Omega_{ref} $.


### *&maps_1*  
Range of complex frequencies for map_scan subroutine.  
Only used when `use_map`=.true.

**`loggridw`**  
Linear (F) or Log (T) spacing for $\omega_{r}/\Omega_{ref}$ map search.
Spacing automatically calculated between `omi` and `omf`.  

**`loggridg`**  
Linear (F) or Log (T) spacing for $\gamma/\Omega_{ref}$ map search.
Spacing automatically calculated between `gami` and `gamf`  

**`omi`**  
Smallest $\omega_{r}/\Omega_{ref}$ value for complex map search.

**`omf`**  
Largest $\omega_{r}/\Omega_{ref}$ value for complex map search.

**`gami`**      
Smallest $\gamma/\Omega_{ref}$ value for complex map search.

**`gamf`**  
Largest $\gamma/\Omega_{ref}$ value for complex map search.

**`ni`**  
Number of $\gamma/\Omega_{p}$ points in frequency grid.

**`nr`**  
Number of $\omega_{r}/\Omega_{ref}$ points in frequency grid.


### *&spec_j*  
Species parameters list for distribution $f_{j}$.
The first species is set as the reference.

**`nn`**  
Relative density $n_{j}/n_{ref}$.

**`qq`**  
Relative charge $q_{j}/q_{ref}$.

**`mm`**  
Relative mass $m_{j}/m_{ref}$.

**`ff`**  
Number of fitted functions for analytical continuation calculation, 
when using `AC_method`=1.

**`relat`**  
Treat $f_{j}$ as non-relativistic or relativistic. 
Analytic bimaxwellian species (`use_bM=T`) require `relat=F`.

**`log_fit`**  
Use linear or $\log_{10}$ fitting routine. 
Relativistic numerical polynomial
continuation (`relat=T`, `AC_method=2`) supports only `log_fit=T`.

**`use_bM`**  
Use actual numerical integration (F) or 
bi-Maxwellian/cold-plasma proxy via NHDS routines (T),
with parameters read in from &bM_spec_j namelist.

**`AC_method`**  
Choose the method for the evaluation of the analytic continuation:

- 0: Use the function that is defined analytically in distribution/distribution_analyt.f90
- 1: Use the fit routine as defined in the &ffit_j_k namelist.
- 2: Use a polynomial basis representation as defined in the &poly_spec_j namelist. 
*The limits of this analytic continuation for 
$|\gamma|\gtsrim |\omega_{r}|$ are being investigated*.


Relativistic numerical method 2 uses native SVD/Clenshaw models at fixed Lorentz factor, with Chebyshev, Legendre or Hermite, positive requested `order`, and `log_fit=T`.
Original source samples must be finite and strictly positive on a finite, increasing
rectangular momentum grid.
Zeros are rejected before the log-TPS transformation,
including when caching is enabled. 
No positive floor is substituted.

These models represent the **completed transformed distribution** on the existing Gamma/parallel-momentum grid. Its global natural-log thin-plate spline extends
beyond the supplied source momentum rectangle at some cone-admissible nodes.
Those values are TPS extensions, not source observations. ALPS reports source and
completed bounds, interior/exterior counts, affected Gamma rows and fresh/cache
origin once per selected species. Counts are recomputed from the actual geometry;
cache hits verify identity against the current source arrays and coordinates.
Fit status, degree, rank and residual do not certify source support or accurate
complex continuation. Numerical range or unavailable-row failures remain explicit.
Original-grid fit files and fitted-moment totals omit these fixed-Gamma models;
original VDF moments are unchanged.


### *&ffit_j_k*
Initial Fit Values for species $j$, function $k$.

**`fit_type_in`**  
Kind of fit function:

- 1: Maxwellian,  

$$F_M(\hat{p}\_{\parallel})=u_{1}\mathrm{exp}[-y{\hat{p}}^2\_{\perp}-u_{2}(\hat{p}\_{\parallel}-u_{3})^2]$$

- 2: Kappa,  

$$F_{\kappa}(\hat{p}\_{\parallel})=u_{1}[1+u_2({\hat{p}}\_{\parallel}-u_{3})^2+yu_{5} {\hat{p}}^2\_{\perp}]^{u_{4}}.$$

- 3: Juettner with $p_{\perp},p_{\parallel}$,  

$$F_{J}(\hat{p}\_{\perp},\hat{p}\_{\parallel})=
u_{1}\mathrm{exp}\left[-u_{2}\sqrt{1+\frac{\hat{p}^2\_{\perp}+(\hat{p}^2\_{\parallel}-u_3)^2 v_A^2}{m_{j}^2 c^2}}\right].$$

- 4: Juettner with variable $\Gamma$, constant $\bar{p}_{\parallel}$,  

$$F_{J}(\Gamma)= u_{1} \mathrm{exp}[-y \Gamma].$$

- 5: Juettner with $p_{\perp},p_{\parallel}$; variable $\bar{p}_{\parallel}$,  

$$F_{\kappa}(\hat{p}\_{\perp},\hat{p}\_{\parallel})=u_{1}\mathrm{exp}[-y \hat{p}\_{\perp}]\mathrm{exp}[-u_{2}*(\hat{p}\_{\parallel}-u_{3})^2].$$

- 6: Bi-Moyal distribution

$$F_{bMo}(\hat{p}\_{\perp},\hat{p}\_{\parallel})= u_{1} \mathrm{exp}[0.5 (y u_4 \hat{p}^2\_{\perp} + u_{2} (\hat{p}\_{\parallel} -u_{3})^2 -\mathrm{exp}(y u_{4} \hat{p}^2\_{\perp} + u_{2} (\hat{p}\_{\parallel}-u_{3})^2) )].$$

**`fit_1`-`fit_5`**  
Fit parameters, $u_{1}$ - $u_{5}$, defined in the above equations for each of the types of fit functions.
Not all parameters will be used for all functions.  
Suggested values for parameters generated by generate_distribution.

**`perpcorr`**  
This parameter, $y$ in Eqn. B1, compensates for the strong
$p_{\perp}$ dependence of $u_1$, making the fit more reliable.


### *&bM_spec_j*
Bi-Maxwellian/cold-plasma parameters; for species j.
Only used if `use_bM=T`.

**`bM_nmaxs`**  
Maximum number of resonances to consider.

**`bM_Bessel`**  
Precision threshold for $I_n$.

**`bM_betas`**  
$\beta_{\parallel,j}$ of bi-Maxwellian distribution $f_{j}$. If this variable is set to 0.d0, then the code will treat the given species with the susceptibility from cold-plasma theory.

**`bM_alphas`**  
$T_{\perp,j}/T_{\parallel,j}$ of bi-Maxwellian distribution $f_{j}$.

**`bM_pdrifts`**  
Relative drift of bi-Maxwellian distribution $f_{j}$ or the cold plasma species in units of $m_{ref} v_{A,ref}$.


### *&poly_spec_j*
Supply one group for each numerical species with `AC_method=2` and `use_bM=F`.
Use the original species index even for relativistic species. Other species need no polynomial group.

**`poly_basis`** selects the basis independently for each species. Names are
case-insensitive and surrounding spaces are ignored. Omission selects
`'chebyshev'`. Select `'legendre'` for orthonormal Legendre polynomials.
Select `'hermite'` for normalized physicists' Hermite polynomials.
Select `'hermite_maxwellian'` for a Gaussian envelope with explicit physical coordinates (below).

The old polynomial parameter `kind` has been removed. Replace `kind=1` with
`poly_basis='chebyshev'` or delete the assignment. The following example mixes the three ordinary polynomial bases.

```fortran
&poly_spec_1
  poly_basis='chebyshev'
  order=30
  derivative_type=1
/
&poly_spec_2
  poly_basis='legendre'
  order=30
  derivative_type=1
/
&poly_spec_3
  poly_basis='hermite'
  order=16
  derivative_type=1
/
```

**`order`** is the requested maximum polynomial degree (up to `order+1` coefficients).

For the three ordinary bases each row maps its retained parallel coordinates to $x=(u-c)/s$, where $c$ is
the midpoint and $s$ the half-width of the retained interval. A coincident
interval uses $s=1$. The Chebyshev series uses $T_n$ with full constant weight.
Legendre uses $L_n=\sqrt{(2n+1)/2}\,P_n$, orthonormal on $[-1,1]$ with unit weight.

Hermite uses $h_n=H_n/\sqrt{2^n n!}$ with $H_1=2x$. For this family alone,
replace the retained half-width $s$ by $s_H=s/\alpha$ for noncoincident rows.
With $M$ retained samples and $d_0=\min(\mathrm{order},M-1)$, ALPS fixes
$\alpha=\min(6,0.6\sqrt{2d_0+1})$ before any rank retries. This numerical
scaling improves conditioning on many grids. It has no thermal meaning.
There is no Gaussian envelope or Gaussian residual weight.

The three ordinary fits minimize the unweighted sum of squared errors on the retained
samples. Nonrelativistic species can fit $f$ directly (`log_fit=F`) or
$\log_{10} f$ (`log_fit=T`). Relativistic species use the log fit at fixed
Lorentz factor. The shared LOG10 reconstruction returns $10^{Q(x)}$.

At equal degree with identical samples, targets and full rank, all three ordinary families
span the same polynomial space. Coefficients and conditioning differ. Sample
limits or numerical rank loss can reduce the effective degree, sometimes
differently across families. A basis change alone does not guarantee a more
accurate continuation, especially outside the fitted interval. Even a full-rank
high-degree Hermite fit can be ill-conditioned. Small errors on the real grid
can grow rapidly at complex resonances. Check effective degrees and repeat
with different requested orders when assessing convergence.

Overflow, underflow and invalid evaluations have explicit numerical statuses.
There is no adjustable logarithmic suppression threshold.
The former `log_max` namelist setting is unsupported and must be removed from inputs.

#### Maxwellian-weighted Hermite

Use `poly_basis='hermite_maxwellian'` only for a numerical species with
`AC_method=2`, `relat=F`, `use_bM=F` and an **explicit** `log_fit=F`.
Supply both of the following in that species' `&poly_spec_j`. Other
families reject these parameters.

* `p_center` is the finite drift momentum of the chosen Gaussian. Zero is valid.
* `p_scale` is the finite positive thermal momentum width, equal to
  $\sqrt{2}\sigma_\parallel$ for a matched Maxwellian.

Use the same normalized parallel momentum units as the distribution array.
Choose physically meaningful values for your distribution. ALPS keeps them
fixed across perpendicular rows and degree retries. No ordinary Hermite
extent factor or automatic moment estimate is applied.

For $x=(p_\parallel-p_{center})/p_{scale}$ the model is
$f=e^{-x^2}Q(x)$ with $Q=\sum_n a_n H_n(x)/\sqrt{2^n n!}$ using physicists'
Hermite polynomials. The Gaussian belongs to the basis. Least squares
minimizes the unweighted squared errors in $f$ on all retained samples,
including valid zeros. The analytical parallel derivative is
$e^{-x^2}(Q'-2xQ)/p_{scale}$. At `order=0` the fit is a Gaussian with a
separate amplitude on each row and a generally nonzero derivative.

The examples below replace the indicated groups in a complete input such
as [test_chebyshev.in](tests/test_chebyshev.in). Keep the remaining groups
and provide matching arrays. For generator distribution 1,
`p_center=ps` and `p_scale=sqrt(beta*ms_read*taus)`. Perpendicular
anisotropy affects the amplitude, leaving the parallel width unchanged.

**Stationary ion Maxwellian** from [test_bimax_dist.in](distribution/test_bimax_dist.in).

```fortran
&spec_1
  nn=1.d0, qq=1.d0, mm=1.d0, AC_method=2, ff=1
  relat=F, log_fit=F, use_bM=F
/
&poly_spec_1
  poly_basis='hermite_maxwellian', order=0, derivative_type=1
  p_center=0.d0, p_scale=1.d0
/
```

**Drifting ion Maxwellian** with generator `ps=0.7d0`, `beta=1.d0`,
`ms_read=1.d0` and `taus=0.0625d0`. Keep the preceding `&spec_1` and
regenerate the array with the changed drift and temperature.

```fortran
&poly_spec_1
  poly_basis='hermite_maxwellian', order=0, derivative_type=1
  p_center=0.7d0, p_scale=0.25d0
/
```

**Mixed species** with the stationary ion groups above and a Chebyshev
LOG10 electron control.

```fortran
&spec_2
  nn=1.d0, qq=-1.d0, mm=5.44662d-4, AC_method=2, ff=1
  relat=F, log_fit=T, use_bM=F
/
&poly_spec_2
  poly_basis='chebyshev', order=2, derivative_type=1
/
```

A finite unconstrained fit can become negative between or at samples.
ALPS preserves these values. Check the fitted residual and effective degree.
The envelope can grow rapidly at complex resonances, since its modulus is
$\exp[(\mathrm{Im}\,x)^2-(\mathrm{Re}\,x)^2]$. Matching real-axis tails
alone cannot guarantee accurate or representable continuation.

**`derivative_type`**  
Controls the **nonrelativistic** parallel derivative in the Landau integral
when using polynomial continuation. 
Relativistic AC method 2 always uses the shared
analytic derivative with respect to `u=P_parallel/(m_s*c)` at fixed Gamma; its
Gamma finite-difference stencil remains unchanged.

- 0: Finite Difference Derivative
- 1: Analytic Derivative of Polynomial Basis Function (default)

Omitting `derivative_type` in `&poly_spec_j` selects `1` for that species.
Set `derivative_type=0` explicitly to use the finite-difference derivative.

### *&scan_input_l*
Inputs for scanning parameter space for $l$th scan.  

**`scan_type`**  
Type of parameter scan:

- 0: Current value of $\textbf{k}$ to $k\_{\perp}$=`swi` and $k\_{\parallel}$ =`swf`.   
- 1: $\theta_0 \rightarrow \theta_1$ at fixed $|k|$ from current value of $\theta=\mathrm{atan}(k\_{\perp}/k\_{\parallel})$ to `swf`.  
- 2: Wavevector scan at fixed angle $\theta_{k,B}$ to $|k|$ =`swf`.  
- 3: $k\_{\perp}$ scan with constant $k\_{\parallel}$ to $k\_{\perp}$=`swf`.  
- 4: $k\_{\parallel}$ scan with constant $k\_{\perp}$ to $k\_{\parallel}$=`swf`.  

**`swi`**  
Scan variable to define end of scan through wavevector space (only for `scan_type=1`).

**`swf`**  
Scan variable to define end of scan through wavevector space.

**`swlog`**  
Use $\log_{10}$ (T) or linear (F) spacing.

**`ns`**  
Number of output scan values.

**`nres`**  
Resolution between output scan values.

**`heating`**  
Calculates heating rates if true.

**`eigen`**  
Calculates eigenfunctions if true.     

## Namelists in distribution input files.

The following namelists and associated input parameters are read in by the routine `generate_distribution` from input files. This generates `nspec` arrays of distributions that are read in by ALPS

### *&system*
General system parameters.

**`nspec`**

Number of plasma species.

**`beta`**

Reference plasma beta.

**`vA`**

Reference Alfven velocity, normalized to the speed of light, $v_{A,ref}/c$.

**`nperp`**  

Perpendicular momentum space resolution, $N_{\perp}$.
The input file will have $N_{\perp}+1$ values spanning parallel momentum space.
Set the same values of `nperp` in both the distribution input file and ALPS execution input file.

**`npar`**  

Parallel momentum space resolution, $N_{\parallel}$.
The input file will have $N_{\parallel}+1$ values spanning parallel momentum space.
Set the same values of `npar` in both the distribution input file and ALPS execution input file.

**`maxP`**

Maximum value of reference Alfven momentum, $m_{ref} v_{A,ref}$.

**`writeName`**

Name of output arrays.

### *&spec_j*

**`ms_read`**

Mass ratio $m_j/m_{ref}$.

**`taus`**

Temperature ratio $T_{\parallel,j}/T_{\parallel,ref}$.

**`alphs`**

Temperature anisotropy $T_{\perp,j}/T_{\parallel,j}$.

**`ps`**

Normalized drift momentum $m_j v_{drift}/m_{ref} v_{A,ref}$.

**`kappas`**

$\kappa$ index.
Only used if `distribution`=2.

**`distributions`**

Type of distribution:

- 0: Use distribution from distribution_analyt.
- 1: Bi-Maxwellian distribution.
- 2: Bi-Kappa distribution.
- 3: Anisotropic Juettner distribution.
- 4: Bi-Moyal distribution.

**`autoscaleS`**

If `autoscaleS`=.true., define maximum momentum for each array automatically using global value `maxP`.

**`maxPperpS`**

If `autoscaleS`=.false., force maximum perpendicular momentum for species array.

**`maxPparS`**

If `autoscaleS`=.false., force maximum parallel momentum for species array.




