#!/usr/bin/env python3
"""Bound propagation and legacy equivalence against an unmodified executable."""
import math, os, pathlib, re, subprocess, sys, tempfile
here=pathlib.Path(__file__).resolve().parent
exe=pathlib.Path(sys.argv[1]).resolve(); legacy=pathlib.Path(sys.argv[2]).resolve()
work=pathlib.Path(tempfile.mkdtemp(prefix='alps-k-regression.'))
(work/'solution').mkdir(); print('artifacts:',work,flush=True)
base=(here/'reference/final_isotropic.in').read_text()
base=base[:base.index('! Temporary 2x2')]
base=base.replace('scan_option=5, n_scan=2','scan_option=3, n_scan=0')
base=base.replace('nyq_find_fastest_root=T','nyq_find_fastest_root=F')
base=base.replace('kperp=0.5d0, kpar=0.3d0','kperp=0.d0, kpar=0.1d0')
base=base.replace('nyq_omega_min=-2.d0, nyq_omega_max=2.d0','nyq_omega_min=-.07d0, nyq_omega_max=.11d0')
base=base.replace('nyq_save_samples=F','nyq_save_samples=T')
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(name,text,binary=exe,expected=0,diagnostic=None):
    (work/f'{name}.in').write_text(text)
    with (work/f'{name}.stdout').open('w') as out, (work/f'{name}.stderr').open('w') as err:
        rc=subprocess.run(['mpirun','--oversubscribe','-np','4',str(binary),name+'.in'],cwd=work,
                          env=env,stdout=out,stderr=err,timeout=90).returncode
    if expected is None: assert rc in (0,1),(name,rc)
    else: assert (rc==0)==(expected==0),(name,rc)
    if diagnostic: assert diagnostic in (work/f'{name}.stdout').read_text(),name
    return work/'solution'/f'{name}.nyquist'
def clean(path):
    # Only timing and the input identity vary between these scientific records.
    return '\n'.join(l for l in path.read_text().splitlines() if 'seconds' not in l and 'equilibrium_input' not in l and 'growth_history_file' not in l
        and not re.match(r' NYQ_OMEGA_(RANGE_MODE|LINEAR|QUADRATIC|FLOOR|CAP)=',l))
def suffix(prefix,end): return pathlib.Path(str(prefix)+end)
old=run('legacy',base,legacy)
default=run('default',base)
explicit=run('explicit',base.replace('&nyquist','&nyquist\n nyq_omega_range_mode="fixed",'))
for ext in ['.samples','.growth','.summary']:
    assert clean(suffix(old,ext))==clean(suffix(default,ext)),('legacy default',ext)
    assert clean(suffix(default,ext))==clean(suffix(explicit,ext)),('default explicit',ext)
print('PASS: default and explicit asymmetric fixed windows match unmodified legacy samples/history/scientific summary',flush=True)
scaled=base.replace('&nyquist','&nyquist\n nyq_omega_range_mode="k_scaled",')
scaled=re.sub(r' nyq_omega_min=.*?nyq_omega_max=.*?,\n','',scaled)
single=run('single',scaled)
b=[float(x) for x in suffix(single,'.bounds').read_text().splitlines()[1].split()]
assert b==[0,.1,-.05,.05],b
# Every line coordinate family, plus a nested plane; compare to independent fixed contours.
for family in range(6):
    plane=family==5
    text=scaled.replace('scan_option=3, n_scan=0',f'scan_option={5 if plane else 4}, n_scan={2 if plane else 1}')
    text+='\n&scan_input_1\n scan_type='+str(3 if plane else family)+', swi=.1, swf=.3, swlog=F, ns=1, nres=1\n/\n'
    if plane: text+='&scan_input_2\n scan_type=4,swi=.1,swf=.4,swlog=F,ns=1,nres=1\n/\n'
    prefix=run('scan'+str(family),text)
    lines=[l.split() for l in suffix(prefix,'.scan').read_text().splitlines() if not l.startswith('#') and l.strip()]
    seen=[]
    for i,d in enumerate(lines,1):
        kp,ka=map(float,d[2:4]); K=math.hypot(kp,ka); w=min(2,max(.00544662309368,.5*K,2*K*K))
        b=[float(x) for x in suffix(prefix,f'.point_{i:06d}.bounds').read_text().splitlines()[1].split()]
        assert all(abs(x-y)<1.e-14 for x,y in zip(b,[kp,ka,-w,w])),(family,i,b)
        independent=base.replace('kperp=0.d0, kpar=0.1d0',f'kperp={kp:.17e}, kpar={ka:.17e}')
        independent=independent.replace('nyq_omega_min=-.07d0, nyq_omega_max=.11d0',f'nyq_omega_min={-w:.17e}, nyq_omega_max={w:.17e}')
        ref=run(f'ref{family}_{i}',independent)
        assert clean(suffix(prefix,f'.point_{i:06d}.samples'))==clean(suffix(ref,'.samples')),(family,i,'contour')
        seen.append(w)
    if plane: assert len(set(round(w,12) for w in seen))>1
print('PASS: option 3, all five option-4 coordinate families, and nested option 5 match independent fixed-window contours',flush=True)
for label,extra,diagnostic in [
    ('mode','nyq_omega_range_mode="wrong",','nyq_omega_range_mode must be'),
    ('linear','nyq_omega_linear=-1,','nonnegative coefficients'),
    ('quadratic','nyq_omega_quadratic=-1,','nonnegative coefficients'),
    ('floor','nyq_omega_floor=3,','floor <= cap'),
    ('cap','nyq_omega_cap=0,','positive cap'),
    ('nonfinite','nyq_omega_cap=NaN,','must be finite'),
    ('degenerate','nyq_omega_linear=0,nyq_omega_quadratic=0,nyq_omega_floor=0,','nondegenerate'),
    ('geometry','nyq_geometry="horizontal",nyq_find_max_growth=F,','requires nyq_geometry=rectangle')]:
    run('bad_'+label,re.sub(r'(&nyquist.*?)(\n/)',lambda m:m[1]+'\n '+extra+m[2],scaled,flags=re.S),expected=1,diagnostic=diagnostic)
print('PASS: invalid mode, coefficients, nonfinite/degenerate bounds and unsupported geometry reject before determinant work',flush=True)

# Recover an earlier winning point after the scan reaches a different final window.
recovery=(here/'reference/proton_recovery.in').read_text()
recovery=re.sub(r'kpar= *[0-9.E+-]+', 'kpar=.31d0',recovery,count=1)
recovery=re.sub(r'swf= *[0-9.E+-]+', 'swf=.3d0',recovery,count=1)
recovery=recovery.replace('&nyquist','&nyquist nyq_omega_range_mode="k_scaled", nyq_omega_linear=2, &\n')
recovery=recovery.replace('&\n','\n')
recovery=recovery.replace(' nyq_find_max_growth=T,',' nyq_find_max_growth=T,nyq_find_fastest_root=T,nyq_find_all_unstable_roots=T,')
prefix=run('recovery',recovery,expected=None)
def kv(path): return dict(l.split('=',1) for l in path.read_text().splitlines() if '=' in l)
fast=kv(suffix(prefix,'.fastest_mode')); allroots=kv(suffix(prefix,'.unstable_modes'))
assert fast['selected_index']=='1',fast
assert fast['status']=='success',fast
bounds=[float(x) for x in suffix(prefix,'.point_000001.bounds').read_text().splitlines()[1].split()][2:]
last=[float(x) for x in suffix(prefix,'.point_000002.bounds').read_text().splitlines()[1].split()][2:]
assert bounds!=last
assert [float(x) for x in fast['nyquist_domain'].split()][:2]==bounds
assert [float(x) for x in allroots['nyquist_domain'].split()][:2]==bounds
assert abs(float(fast['omega_root'].split()[0]))<=bounds[1]
print('PASS: fastest and optional all-root recovery retain the earlier winning point window; all-root status='+allroots['overall_search_status'],flush=True)
