#!/usr/bin/env python3
"""Check domain discrepancies using independent fixed contours of the scaled size."""
import csv, math, os, pathlib, re, subprocess, sys
here=pathlib.Path(__file__).resolve().parent
work=here/'results_final'; exe=pathlib.Path(sys.argv[1]).resolve()
rows=list(csv.DictReader((here/'comparison.csv').open()))
output=[]
for i in range(0,len(rows),2):
    fixed,scaled=rows[i:i+2]
    if scaled['count_comparison']!='different': continue
    name=f"{scaled['case']}_kp{float(scaled['kperp']):g}_ka{float(scaled['kpar']):g}"
    w=float(scaled['omega_max']); z=abs(float(fixed['omega_root'])) if fixed['omega_root'] else math.nan
    assert fixed['root_status']=='success' and z>w,(name,'requires reliable excluded fixed root')
    text=(work/f'{name}_k_scaled.in').read_text().replace("nyq_omega_range_mode='k_scaled'","nyq_omega_range_mode='fixed'")
    text=text.replace('nyq_omega_min=-2.d0, nyq_omega_max=2.d0',f'nyq_omega_min={-w:.17e}, nyq_omega_max={w:.17e}')
    narrow=name+'_narrow_fixed'; (work/f'{narrow}.in').write_text(text)
    with (work/f'{narrow}.stdout').open('w') as stdout, (work/f'{narrow}.stderr').open('w') as stderr:
        rc=subprocess.run(['mpirun','--oversubscribe','-np','4',str(exe),narrow+'.in'],cwd=work,
                env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=stdout,stderr=stderr,timeout=90).returncode
    assert rc==0,(narrow,rc)
    def data(name):
        return [l.split() for l in (work/'solution'/f'{name}.nyquist.scan').read_text().splitlines() if l and not l.startswith('#')]
    a=data(narrow); b=data(name+'_k_scaled')
    assert len(a)==len(b) and all(x[:15]==y[:15] and x[18:]==y[18:] for x,y in zip(a,b)),narrow
    output.append(f'PASS: {name}: fixed recovered |omega_r|={z:.12g} > W={w:.12g}; independent narrow fixed mode matches scaled counts, brackets, statuses and evaluation counts exactly.')
(here/'exclusion_checks.txt').write_text('\n'.join(output)+'\n')
print('\n'.join(output))
