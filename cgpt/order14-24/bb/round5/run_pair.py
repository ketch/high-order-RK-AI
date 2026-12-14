"""One bounded single-core msolve job on a reduced-coefficient ordinary pivot system."""
import os,resource,shutil,subprocess,sys,time
from pathlib import Path
w=Path(sys.argv[1]);l,r,lp,rp=sys.argv[2:6];timeout=int(sys.argv[6]) if len(sys.argv)>6 else 3600
prime=1000003;seed=131
exe=Path(os.environ.get('MSOLVE') or shutil.which('msolve')).resolve()
if 'HEAD-f5216f9' not in str(exe):
    src=Path(os.environ.get('MSOLVE_SOURCE',exe.parent))
    commit=subprocess.check_output(['git','-C',src,'rev-parse','HEAD'],text=True).strip()
    if not commit.startswith('f5216f9'):raise SystemExit('use the f5216f9 msolve build')
tag=f'{l}-{r}-{lp}-{rp}-{prime}'
inp=w/(tag+'.ms');out=w/(tag+'.out');log=w/(tag+'.log')
with inp.open('w') as f:
    subprocess.run([sys.executable,Path(__file__).with_name('pair_input.py'),l,r,lp,rp,'--prime',str(prime)],stdout=f,check=True)
def limits():
    if sys.platform.startswith('linux'):
        cap=30*1024**3
        resource.setrlimit(resource.RLIMIT_AS,(cap,cap))
tic=time.monotonic()
# A per-run output path prevents a time-out from being mistaken for an earlier result.
import tempfile
with tempfile.TemporaryDirectory(dir=w) as scratch, log.open('w') as fd:
    result=Path(scratch)/'basis'
    try:
        job=subprocess.run([exe,'-t','1','--random-seed',str(seed),'-g','2','-v','1','-f',inp,'-o',result],stdout=fd,stderr=subprocess.STDOUT,preexec_fn=limits,timeout=timeout)
        if job.returncode:status=f'INCOMPLETE (process exit {job.returncode})'
        else:
            if not result.exists():raise RuntimeError('missing solver output')
            with result.open('rb') as fp:
                fp.seek(0,2);fp.seek(max(0,fp.tell()-1024))
                last=fp.read().decode(errors='replace').strip().splitlines()[-1].strip()
            status='MODULAR UNIT BASIS' if last=='[1]:' else 'INSPECT BASIS AND PROJECT WITNESS VARIABLES'
            result.replace(out)
    except subprocess.TimeoutExpired:status='INCOMPLETE (time limit)'
print(tag,status,'seconds',round(time.monotonic()-tic,1),'log',log)
