#!/usr/bin/env python3
"""Six-rank regression tests for the optional fastest-mode map fallback.
Standalone embedded analytic fixtures; no remote data access is required.
--reference-exe optionally verifies the default against a pre-change build.
All inputs, commands, logs and result records are retained in --work-dir.
"""
import argparse,json,math,re,subprocess,tempfile,time,os
from pathlib import Path

# Mirror and two-root fixtures from the existing local validation population.
MIRROR = """&system
 kperp=0.3, kpar=0.05, nspec=2, writeOut=F
 nperp=8, npar=8, vA=1.d-4, arrayName='mirror'
 scan_option=4, n_scan=1
 D_threshold=1.d-10, numiter=100
/
&nyquist
 nyq_geometry='rectangle'
 nyq_omega_min=-0.05, nyq_omega_max=0.05
 nyq_gamma_min=0.005, nyq_gamma_max=0.08
 nyq_find_max_growth=T, nyq_find_fastest_root=T
 nyq_growth_spacing='linear', nyq_growth_tolerance=1.d-4
 nyq_sampling%max_passes=6
/
&spec_1
 nn=1.d0, qq=1.d0, mm=1.d0, ff=1, relat=F, use_bM=T
/
&bM_spec_1
 bM_nmaxs=30, bM_Bessel_zeros=1.d-30
 bM_betas=10.d0, bM_alphas=2.d0, bM_pdrifts=0.d0
/
&spec_2
 nn=1.d0, qq=-1.d0, mm=5.44617021487d-4, ff=1, relat=F, use_bM=T
/
&bM_spec_2
 bM_nmaxs=30, bM_Bessel_zeros=1.d-30
 bM_betas=10.d0, bM_alphas=1.d0, bM_pdrifts=0.d0
/
&scan_input_1
 scan_type=3, swf=0.31, swlog=F, ns=1, nres=1
/
"""
MULTIPLE = """&system
 kperp=0.001, kpar=0.3, nspec=2, writeOut=F
 nperp=8, npar=8, vA=1.d-4, arrayName='mirror'
 scan_option=4, n_scan=1
 D_threshold=1.d-10, numiter=100
/
&nyquist
 nyq_geometry='rectangle'
 nyq_omega_min=-1, nyq_omega_max=1
 nyq_gamma_min=0.01, nyq_gamma_max=0.2
 nyq_find_max_growth=T, nyq_find_fastest_root=T
 nyq_growth_spacing='linear', nyq_growth_tolerance=1.d-4
 nyq_sampling%max_passes=6
/
&spec_1
 nn=1.d0, qq=1.d0, mm=1.d0, ff=1, relat=F, use_bM=T
/
&bM_spec_1
 bM_nmaxs=30, bM_Bessel_zeros=1.d-30
 bM_betas=3.d0, bM_alphas=2.d0, bM_pdrifts=0.d0
/
&spec_2
 nn=1.d0, qq=-1.d0, mm=5.44617021487d-4, ff=1, relat=F, use_bM=T
/
&bM_spec_2
 bM_nmaxs=30, bM_Bessel_zeros=1.d-30
 bM_betas=3.d0, bM_alphas=1.d0, bM_pdrifts=0.d0
/
&scan_input_1
 scan_type=3, swf=0.0011, swlog=F, ns=1, nres=1
/
"""
# Selected-k reduction of provided v10b 075719 proton-only, unchanged physics.
LOCALIZATION = """! ALPS Nyquist wavevector plane: 250320-075719
! Created: 2026-12-14 14:46:53
! 9 x 200 output points, including endpoints
&system
  profile_startup=T
 kperp=4.04941167600100013e-03
 kpar=9.99119441226503868e-01
  nspec=3
  writeOut=T
  nperp=200
  npar=401
  vA=1.d-4
  arrayName='SPANi-250320-075719-gde-c1-20250320-proton-only'
  Bessel_zero=1.d-40
  positions_principal=3
  n_resonance_interval=100
  Tlim=0.0001d0
  scan_option=4
 n_scan=1
/

&nyquist
  nyq_geometry='rectangle'
  nyq_omega_min=-1.000000000000d+01
  nyq_omega_max=1.000000000000d+01
  nyq_gamma_min=1.000000000000d-04
  nyq_gamma_max=1.000000000000d+00
  nyq_find_max_growth=T
  nyq_find_fastest_root=T
  nyq_growth_spacing='log'
  nyq_growth_tolerance=1.000000000000d-03
  nyq_growth_max_iterations=32
  nyq_sampling%max_depth=48
  nyq_sampling%max_passes=24
  nyq_sampling%initial_intervals=8
  nyq_sampling%max_evaluations=400000
  nyq_save_samples=F
/

&spec_1
  nn=1.000000000000d+00
  qq=1.000000000000d+00
  mm=1.000000000000d+00
  ff=1
  relat=F
  log_fit=T
  use_bM=T
/
&bM_spec_1
  bM_nmaxs=500
  bM_Bessel_zeros=1.000000000000d-50
  bM_betas=2.878288149499d-01
  bM_alphas=8.373294773593d-01
  bM_pdrifts=-2.943516155533d-01
/

&spec_2
  nn=8.219705468589d-01
  qq=1.000000000000d+00
  mm=1.000000000000d+00
  ff=1
  relat=F
  log_fit=T
  use_bM=T
/
&bM_spec_2
  bM_nmaxs=500
  bM_Bessel_zeros=1.000000000000d-50
  bM_betas=3.972163788190d-02
  bM_alphas=3.522673297067d+00
  bM_pdrifts=5.223204242463d-01
/

&spec_3
  nn=1.821970546859d+00
  qq=-1.000000000000d+00
  mm=5.446170214901d-04
  ff=1
  relat=F
  log_fit=T
  use_bM=T
/
&bM_spec_3
  bM_nmaxs=500
  bM_Bessel_zeros=1.000000000000d-50
  bM_betas=2.128701023457d-01
  bM_alphas=8.459478353950d-01
  bM_pdrifts=4.034786273161d-05
/





&scan_input_1
 scan_type=3, swf=4.04981661716860043e-03, swlog=F, ns=1, nres=1
/
"""

def add(text,setting):return text.replace('&nyquist','&nyquist\n '+setting,1)
def fields(path):
 out={}
 for line in path.read_text().splitlines():
  if '=' in line and not line.startswith('#'):
   k,v=line.split('=',1);out[k]=v.strip()
 return out
def science(f):return {k:v for k,v in f.items() if k not in ['input','map_wall_seconds','map_attempts_completed','duplicate_candidates'] and not k.startswith(('fastest_map_','fallback_'))}
def scan_science(path):
 out=[]
 for line in path.read_text().splitlines():
  if line.startswith('#'):continue
  t=line.split();out.append(t[:15]+t[18:])
 return out
def finite_diagnostics(f,path):
 for k,v in f.items():
  if re.match(r'^(electric|magnetic|density)_\d+$|^velocity_\d+_\d+$',k):assert all(math.isfinite(float(x)) for x in v.split()),(k,v)
 if f['energy_transfer_status']=='available':
  assert math.isfinite(float(f['wave_energy']))
  for line in path.read_text().splitlines():
   if line.startswith('species='):assert all(math.isfinite(float(x)) for x in line.split('=',1)[1].split())

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--exe',type=Path,required=True);ap.add_argument('--reference-exe',type=Path);ap.add_argument('--ranks',type=int,default=6);ap.add_argument('--work-dir',type=Path);a=ap.parse_args();exe=a.exe.resolve();work=a.work_dir.resolve() if a.work_dir else Path(tempfile.mkdtemp(prefix='alps-fastest-fallback-'));work.mkdir(exist_ok=True);results=[]
 env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
 def run(name,text,binary=exe,invalid=False):
  d=work/name;d.mkdir();(d/'solution').mkdir();(d/'case.in').write_text(text);cmd=['mpirun','-np',str(a.ranks),str(binary),'case.in'];start=time.monotonic()
  with (d/'stdout.log').open('wb') as so,(d/'stderr.log').open('wb') as se:p=subprocess.run(cmd,cwd=d,env=env,stdout=so,stderr=se,timeout=180)
  info=dict(name=name,command=cmd,cwd=str(d),exit_code=p.returncode,elapsed_seconds=time.monotonic()-start);(d/'execution.json').write_text(json.dumps(info,indent=2)+'\n');results.append(info)
  if invalid:
   assert p.returncode!=0;assert 'nyq_fastest_map_fallback_nr' in (d/'stdout.log').read_text()+(d/'stderr.log').read_text();return None,d
  path=d/'solution/case.nyquist.fastest_mode';f=fields(path);assert p.returncode==(0 if f['status'] in ['success','no_unstable_mode'] else 1),(name,p.returncode,f)
  if f['status']=='success':
   assert abs(complex(*map(float,f['determinant_residual'].split())))<=float(f['root_residual_threshold'])<=1e-14
   lo,hi=map(float,f['growth_reference'].split()[1:]);tol=float(f['bracket_validation_tolerance']);assert lo-tol<=float(f['gamma_root'])<=hi+tol;finite_diagnostics(f,path)
  print(name,f['status'],f.get('fastest_map_fallback_invoked','pre-change'),flush=True);return f,d
 default,dd=run('default',MIRROR);zero,dz=run('explicit_zero',add(MIRROR,'nyq_fastest_map_fallback_nr=0'))
 assert science(default)==science(zero);assert default['fastest_map_fallback_invoked']=='F';assert default['fastest_map_fallback_nr']=='0'
 if a.reference_exe:
  gold,dg=run('pre_change_default',MIRROR,a.reference_exe.resolve());assert science(default)==science(gold);assert (dd/'solution/case.nyquist.dat').read_bytes()==(dg/'solution/case.nyquist.dat').read_bytes()
 for nr in [512,1024,2048]:
  f,d=run('existing_success_'+str(nr),add(MIRROR,'nyq_fastest_map_fallback_nr='+str(nr)));assert science(f)==science(default);assert f['fastest_map_fallback_invoked']=='F';assert f['fallback_map_grid_evaluations']=='0'
 for nr in [-1,1,128,256,2147483647]:run('invalid_'+str(nr),add(MIRROR,'nyq_fastest_map_fallback_nr='+str(nr)),invalid=True)
 multi,dm=run('multiple_default',MULTIPLE);enabled,de=run('multiple_enabled',add(MULTIPLE,'nyq_fastest_map_fallback_nr=2048'));assert science(multi)==science(enabled);assert enabled['fastest_map_fallback_invoked']=='F';assert int(enabled['validated_candidates'])>=2;assert int(enabled['root_ties'])>=1;assert int(enabled['duplicate_candidates'])>0;assert enabled['certification']=='ambiguous_tie'
 failed,df=run('localization_disabled',LOCALIZATION);recovered,dr=run('localization_fixed',add(LOCALIZATION,'nyq_fastest_map_fallback_nr=2048'));assert failed['status']!='success';assert recovered['status']=='success';assert recovered['fastest_map_fallback_invoked']=='T';assert recovered['map_attempts_completed']=='3';assert int(recovered['map_grid_evaluations'])==32768+2048*96;assert int(recovered['fallback_map_grid_evaluations'])==2048*96;assert int(recovered['fallback_candidates_examined'])>int(recovered['fallback_validated_candidates']);assert int(recovered['growth_ties'])>0;assert recovered['certification']=='ambiguous_tie';assert scan_science(df/'solution/case.nyquist.scan')==scan_science(dr/'solution/case.nyquist.scan')
 # Nonconstant k-scaled window; raw fixed bounds deliberately exclude the root.
 kp=float(re.search(r'(?im)^\s*kperp\s*=([^\n]+)',LOCALIZATION)[1]);kz=float(re.search(r'(?im)^\s*kpar\s*=([^\n]+)',LOCALIZATION)[1]);linear=10/math.hypot(kp,kz)
 scaled=add(LOCALIZATION,f"nyq_omega_range_mode='k_scaled', nyq_omega_linear={linear:.17e}, nyq_omega_quadratic=0, nyq_omega_floor=0, nyq_omega_cap=100")
 scaled=re.sub(r'(?im)^\s*nyq_omega_min\s*=.*$',' nyq_omega_min=-0.02',scaled);scaled=re.sub(r'(?im)^\s*nyq_omega_max\s*=.*$',' nyq_omega_max=0.02',scaled)
 sf,dsf=run('scaled_disabled',scaled);sr,dsr=run('scaled_fallback',add(scaled,'nyq_fastest_map_fallback_nr=2048'));assert sr['status']=='success';assert sr['fastest_map_fallback_invoked']=='T';bounds=list(map(float,sr['nyquist_domain'].split()));pair=list(map(float,sr['wavevector'].split()));expected=linear*math.hypot(*pair);assert abs(bounds[0]+expected)<1e-12 and abs(bounds[1]-expected)<1e-12;assert abs(float(sr['omega_real']))>0.02;assert scan_science(dsf/'solution/case.nyquist.scan')==scan_science(dsr/'solution/case.nyquist.scan');assert sf['map_growth_window']==sr['map_growth_window']
 # Even with the option enabled, stable scans do not launch any recovery map.
 stable=add(MIRROR.replace('bM_alphas=2.d0','bM_alphas=1.d0'),'nyq_fastest_map_fallback_nr=2048');f,d=run('stable',stable);assert f['status']=='no_unstable_mode';assert f['map_attempts_completed']=='0';assert f['fastest_map_fallback_invoked']=='F'
 (work/'results.json').write_text(json.dumps(dict(passed=True,calculations=len(results),results=results),indent=2)+'\n');print('All fastest-map fallback regression tests passed:',work)
if __name__=='__main__':main()
