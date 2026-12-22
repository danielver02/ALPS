#!/usr/bin/env python3
"""Generate and run ONLY the small paired electron validation (four MPI ranks)."""
import csv, json, math, os, pathlib, re, signal, subprocess, sys, time
here=pathlib.Path(__file__).resolve().parent
out=here/'results_final'; out.mkdir(exist_ok=True); (out/'solution').mkdir(exist_ok=True)
exe=pathlib.Path(sys.argv[1]).resolve()
base=(here/'reference/final_firehose.in').read_text()
cases=[('isotropic',3,1,[(0,.1),(.18,.24),(0,1)]),
       ('firehose',3,.5,[(0,.1),(0,.3),(.5,.3)]),
       ('firehose_parallel',8,.2,[(.001,.1),(.001,.3)]),
       ('whistler',3,2,[(.001,.1),(.001,.3),(.001,.5),(0,1)]),
       ('stress',100,4,[(.001,.03),(.001,.1),(.18,.24)])]
fields=['case','beta_e','alpha_e','beta_p','alpha_p',
        'n_e','q_e','m_e','drift_e','n_p','q_p','m_p','drift_p','vA_over_c','gamma_min','gamma_max','kperp','kpar','K','mode','omega_min','omega_max',
        'exit_code','scan_status','contour_status','growth_status','unstable_roots','gamma_lower','gamma_upper',
        'root_status','count_comparison','gamma_root','omega_root','scan_disp_calls','recovery_disp_calls','total_disp_calls',
        'wall_seconds','scaled_over_fixed_evaluations','scaled_over_fixed_runtime','comparison']
rows=[]
def kv(path):
    if not path.exists(): return {}
    return dict(line.split('=',1) for line in path.read_text().splitlines() if '=' in line)
def number(x):
    try: return float(x)
    except (ValueError,TypeError): return math.nan
def run_case(case,beta,alpha,kperp,kpar,mode):
    name=f'{case}_kp{kperp:g}_ka{kpar:g}_{mode}'
    text=base[:base.index('! Temporary 2x2')]
    text=text.replace('kperp=0.5d0, kpar=0.3d0',f'kperp={kperp:.16e}, kpar={kpar:.16e}')
    text=text.replace('scan_option=5, n_scan=2','scan_option=4, n_scan=1')
    text=text.replace('bM_betas=3.d0, bM_alphas=0.5d0',f'bM_betas={beta:.16e}, bM_alphas={alpha:.16e}')
    text=text.replace('&nyquist\n',f"&nyquist\n nyq_omega_range_mode='{mode}',\n")
    # A two-point line with identical endpoints gives each selected wavevector its own root recovery.
    text+=f'''! Two identical endpoints: no survey grid is run.
&scan_input_1
 scan_type=4, swi={kpar:.16e}, swf={kpar:.16e}, swlog=F,
 ns=1, nres=1, eigen=T, heating=T
/
'''
    (out/f'{name}.in').write_text(text)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    started=time.perf_counter()
    with (out/f'{name}.stdout').open('w') as stdout, (out/f'{name}.stderr').open('w') as stderr:
        try:
            proc=subprocess.Popen(['mpirun','--oversubscribe','-np','4',str(exe),f'{name}.in'],cwd=out,
                                  env=env,stdout=stdout,stderr=stderr,start_new_session=True)
            rc=proc.wait(timeout=360)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid,signal.SIGTERM)
            try: proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid,signal.SIGKILL); proc.wait()
            rc=124
    elapsed=time.perf_counter()-started
    prefix=out/'solution'/f'{name}.nyquist'
    summary=kv(prefix.with_suffix('.nyquist.summary'))
    root=kv(prefix.with_suffix('.nyquist.fastest_mode'))
    scan=prefix.with_suffix('.nyquist.scan')
    data=[line.split() for line in scan.read_text().splitlines() if line and not line.startswith('#')] if scan.exists() else []
    d=data[0] if data else ['']*28
    bounds=out/'solution'/f'{name}.nyquist.point_000001.bounds'
    b=[line.split() for line in bounds.read_text().splitlines() if not line.startswith('#')][0] if bounds.exists() else ['']*4
    z=root.get('omega_root','').split()
    scan_calls=summary.get('disp_calls',''); recovery=root.get('additional_disp_calls','0' if root.get('status')=='no_unstable_mode' else '')
    row=dict(zip(fields,['']*len(fields)))
    row.update(case=case,beta_e=beta,alpha_e=alpha,beta_p=1,alpha_p=1,
               n_e=1,q_e=-1,m_e=1,drift_e=0,n_p=1,q_p=1,m_p=1836,drift_p=0,
               vA_over_c=.01,gamma_min=1.e-8,gamma_max=.5,kperp=kperp,kpar=kpar,K=math.hypot(kperp,kpar),
               mode=mode,omega_min=b[2],omega_max=b[3],exit_code=rc,scan_status=summary.get('scan_status','unavailable'),
               contour_status=d[5],growth_status=d[6],unstable_roots=d[4],gamma_lower=d[7],gamma_upper=d[8],
               root_status=root.get('status','unavailable'),gamma_root=z[1] if z else '',omega_root=z[0] if z else '',
               scan_disp_calls=scan_calls,recovery_disp_calls=recovery,
               total_disp_calls=number(scan_calls)+number(recovery),wall_seconds=elapsed)
    print(name,rc,row['unstable_roots'],row['root_status'],f'{elapsed:.2f}s',flush=True)
    return row
for case,beta,alpha,waves in cases:
    for kt,kp in waves:
        fixed=run_case(case,beta,alpha,kt,kp,'fixed')
        scaled=run_case(case,beta,alpha,kt,kp,'k_scaled')
        scaled['scaled_over_fixed_evaluations']=number(scaled['total_disp_calls'])/number(fixed['total_disp_calls'])
        scaled['scaled_over_fixed_runtime']=scaled['wall_seconds']/fixed['wall_seconds']
        counts_reliable=fixed['contour_status']=='0' and scaled['contour_status']=='0'
        count_comparison=('same' if number(fixed['unstable_roots'])==number(scaled['unstable_roots']) else 'different') if counts_reliable else 'unresolved'
        fixed['count_comparison']=scaled['count_comparison']=count_comparison
        if counts_reliable and count_comparison=='different': comparison='count_discrepancy'
        elif fixed['exit_code'] or fixed['scan_status']!='0': comparison='fixed_unresolved'
        elif scaled['exit_code'] or scaled['scan_status']!='0': comparison='scaled_unresolved'
        elif number(fixed['unstable_roots'])!=number(scaled['unstable_roots']): comparison='count_discrepancy'
        elif number(fixed['unstable_roots'])==0: comparison='same_no_roots_in_domain'
        elif fixed['root_status']!='success' or scaled['root_status']!='success': comparison='recovery_unresolved'
        else:
            gf=number(fixed['gamma_root']); gs=number(scaled['gamma_root'])
            wf=number(fixed['omega_root']); ws=number(scaled['omega_root'])
            tol=max(number(fixed['gamma_upper'])-number(fixed['gamma_lower']),number(scaled['gamma_upper'])-number(scaled['gamma_lower']))
            # +/- omega degeneracy is a tie in these drift-free symmetric equilibria.
            comparison='match' if abs(gf-gs)<=tol and abs(abs(wf)-abs(ws))<=tol else 'root_discrepancy'
        fixed['comparison']=comparison; scaled['comparison']=comparison
        rows.extend([fixed,scaled])
        with (here/'comparison.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fields,lineterminator='\n'); writer.writeheader();writer.writerows(rows)
(here/'run_metadata.json').write_text(json.dumps({'executable':str(exe),'mpi_ranks':4,'timeout_seconds':360,
    'command':['mpirun','--oversubscribe','-np','4',str(exe),'<case>.in']},indent=2)+'\n')
