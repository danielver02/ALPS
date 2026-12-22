#!/usr/bin/env python3
"""Reproduce the fixed-window recovery limitation in an unmodified executable."""
import os, pathlib, signal, subprocess, sys, time
here=pathlib.Path(__file__).resolve().parent
name='firehose_kp0.5_ka0.3_fixed'
work=here/'baseline_firehose'; work.mkdir(exist_ok=True); (work/'solution').mkdir(exist_ok=True)
source=here/'results_final'
text=(source/(name+'.in')).read_text().replace(" nyq_omega_range_mode='fixed',\n",'')
(work/(name+'.in')).write_text(text)
started=time.perf_counter()
with (work/(name+'.stdout')).open('w') as out,(work/(name+'.stderr')).open('w') as err:
    proc=subprocess.Popen(['mpirun','--oversubscribe','-np','4',str(pathlib.Path(sys.argv[1]).resolve()),name+'.in'],
         cwd=work,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),stdout=out,stderr=err,start_new_session=True)
    try: rc=proc.wait(timeout=360)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid,signal.SIGTERM); proc.wait(timeout=10);rc=124
assert rc!=124,'baseline timed out'
def rows(path): return [l.split() for l in path.read_text().splitlines() if l and not l.startswith('#')]
def prefix(directory): return directory/'solution'/(name+'.nyquist')
a=rows(pathlib.Path(str(prefix(work))+'.scan'));b=rows(pathlib.Path(str(prefix(source))+'.scan'))
assert len(a)==len(b) and all(x[:15]==y[:15] and x[18:]==y[18:] for x,y in zip(a,b)),'scan comparison'
def record(path): return [l for l in path.read_text().splitlines() if 'seconds' not in l and not l.startswith('input=')]
a=record(pathlib.Path(str(prefix(work))+'.fastest_mode'));b=record(pathlib.Path(str(prefix(source))+'.fastest_mode'))
assert a==b,'root recovery comparison'
(here/'baseline_firehose_check.txt').write_text(f'PASS: unmodified baseline exit={rc}, external wall_seconds={time.perf_counter()-started:.6f}; every scientific/counter column in the scan and every non-timing recovery field matches the final fixed-window calculation.\n')
print((here/'baseline_firehose_check.txt').read_text())
