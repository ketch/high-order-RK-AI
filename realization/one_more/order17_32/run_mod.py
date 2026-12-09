"""run_mod.py P TIME CASE...   with CASE = NAME:D:drop.   Runs msolve (one thread) on direct17.py modulo P, one case after the other;
stops its own child process after TIME seconds or above 900 MB.  [1] as Groebner basis means: no zero with f != 0 modulo P.
WORK: scratch folder."""
import sys, os, subprocess, time, re
W = os.environ['WORK']; H = os.path.dirname(os.path.abspath(__file__)); P, T = sys.argv[1], float(sys.argv[2])
for c in sys.argv[3:]:
    n, D, dr = c.split(':'); a, b = [W+'/rm_%d_%s_%s_%s.%s' % (os.getpid(), n, D, dr, x) for x in ('ms', 'out')]
    open(a, 'w').write(subprocess.run([sys.executable, H+'/direct17.py', n, D, P, 'drop='+dr], capture_output=True, text=True, check=True).stdout)
    t = time.time(); pr = subprocess.Popen(['msolve', '-t', '1', '-g', '2', '-f', a, '-o', b], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL); st = None; mx = 0
    while pr.poll() is None:
        time.sleep(0.2); r = subprocess.run(['ps', '-o', 'rss=', '-p', str(pr.pid)], capture_output=True, text=True).stdout.strip(); mx = max(mx, int(r or 0)//1024)
        if time.time()-t > T or mx > 900: pr.kill(); pr.wait(); st = 'stopped (time or memory)'; break
    if st is None:
        x = ''.join(l for l in open(b) if not l.startswith('#')).strip()
        st = 'EMPTY' if re.sub(r'\s', '', x) in ('[1]:', '[1]') else 'basis with %d elements, %d bytes' % (x.count(',')+1, len(x))
    print('%s deg u0 = %s, %s equations of (REC) dropped, mod %s: %s  (%.0f s, %d MB)' % (n, D, dr, P, st, time.time()-t, mx), flush=True)
