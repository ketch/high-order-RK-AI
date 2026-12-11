"""run_mod.py P TIME SAT CASE... : msolve (one thread) modulo P on gen_bb2.py systems.
CASE = SF/SG[/drop=i,j][/mutual=9].  Prints EMPTY if the reduced Groebner basis is [1]
(no zero over the algebraic closure of F_P), else the size of the basis and the dimension
reported by msolve.  Stops msolve after TIME seconds or above MAXMB megabytes (environment, default 9000).  Results modulo a prime are evidence only."""
import sys, os, subprocess, time, re
H = os.path.dirname(os.path.abspath(__file__))
MS = os.path.expanduser('~/rk_msolve/inst/bin/msolve')
P, T, sat = sys.argv[1], float(sys.argv[2]), sys.argv[3]
MAXMB = int(os.environ.get('MAXMB', '9000'))
for case in sys.argv[4:]:
    parts = case.split('/')
    sf, sg, extra = parts[0], parts[1], parts[2:]
    tag = '_'.join([sf, sg, sat.replace(',', '-')] + [e.replace('=', '').replace(',', '-') for e in extra] + [P])
    a, b, lg = ['work/%s.%s' % (tag, x) for x in ('ms', 'out', 'log')]
    gen = subprocess.run([sys.executable, H + '/gen_bb2.py', sf, sg, sat, P] + extra, capture_output=True, text=True, check=True)
    open(a, 'w').write(gen.stdout)
    t0 = time.time()
    pr = subprocess.Popen([MS, '-t', '1', '-g', '2', '-v', '1', '-f', a, '-o', b], stdout=open(lg, 'w'), stderr=subprocess.STDOUT)
    st = None; mx = 0
    while pr.poll() is None:
        time.sleep(0.5)
        r = subprocess.run(['ps', '-o', 'rss=', '-p', str(pr.pid)], capture_output=True, text=True).stdout.strip()
        mx = max(mx, int(r or 0)//1024)
        if time.time() - t0 > T:
            pr.kill(); pr.wait(); st = 'STOPPED (time)'; break
        if mx > MAXMB:
            pr.kill(); pr.wait(); st = 'STOPPED (memory > %d MB)' % MAXMB; break
    if st is None:
        x = ''.join(l for l in open(b) if not l.startswith('#')).strip()
        x = re.sub(r'\s', '', x)
        st = 'EMPTY' if x in ('[1]:', '[1]') else 'NONEMPTY basis with %d elements' % (x.count(',') + 1)
        if 'positive dimension' in open(lg).read() or 'Positive dimensional' in open(lg).read():
            st += ' (positive dimensional)'
    print('%s | %s | mod %s | %s | %.0f s | %d MB' % (gen.stderr.strip(), case, P, st, time.time() - t0, mx), flush=True)
