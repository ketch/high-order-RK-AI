"""Run one certificate at a time, with a wall-time and resident-memory ceiling."""
import ctypes,os,signal,sys,subprocess,time
from pathlib import Path
if sys.platform=='darwin':
    proc=ctypes.CDLL('libproc.dylib')
def children(pid):
    if sys.platform=='darwin':
        buf=(ctypes.c_int*32)()
        count=proc.proc_listchildpids(pid,buf,ctypes.sizeof(buf))
        return [p for p in buf[:max(0,count)] if p]
    try:return list(map(int,Path('/proc/%d/task/%d/children'%(pid,pid)).read_text().split()))
    except FileNotFoundError:return []
def resident(pid):
    if sys.platform=='darwin':
        buf=(ctypes.c_uint64*12)()
        if proc.proc_pidinfo(pid,4,0,buf,ctypes.sizeof(buf))>0:return buf[1]
    else:
        try:return int(Path('/proc/%d/statm'%pid).read_text().split()[1])*os.sysconf('SC_PAGE_SIZE')
        except FileNotFoundError:return 0
    return 0
def tree_rss(pid):
    return resident(pid)+sum(tree_rss(p) for p in children(pid))
def run(argv,seconds):
    t=time.monotonic();child=subprocess.Popen(argv,start_new_session=True);peak=0
    try:
        while child.poll() is None:
            peak=max(peak,tree_rss(child.pid))
            if peak>820*1024**2 or time.monotonic()-t>seconds:
                os.killpg(child.pid,signal.SIGKILL)
                raise RuntimeError('case budget reached at %.1fs, %.1f MiB'%(time.monotonic()-t,peak/1024**2))
            time.sleep(.10)
    finally:child.wait()
    if child.returncode:raise SystemExit(child.returncode)
    print('case resources: %.1fs, %.1f MiB maximum sampled resident set'%(time.monotonic()-t,peak/1024**2),flush=True)
if __name__=='__main__':run(sys.argv[2:],float(sys.argv[1]))
