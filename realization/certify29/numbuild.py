"""Numerical build (115 digits) of the method of a stored second part with a prescribed node order of the opening, for comparison only [N].
The build of the stored method erk29_94_a.txt (removed 2026-12-12; kept copy `search/solutions/s94_p29_certify29_c29s.txt`; see realization/cleanup/METHODS.md) (realization/moderate/explicit9/build12.py) tries four node orders of the opening
(od in wppw, wpwp; swap False/True) and keeps the one with the smallest max|a|; for P29E_fit_1 it kept "wppw True". The certified
tableau uses ChatGPT's exact opening (cgpt/priority-work/opening5.py, run(h, False): order wppw, swap False), a different opening
tableau with the same spaces U(j). This program is build12.py's main block with the node order fixed, so the certified tableau
can be compared with a numerical one of the same construction.
usage: python3 -B numbuild.py REPO SECOND.json FIRST.json METHOD1 OUT.txt OD SWAP     (e.g. OD = wppw, SWAP = 0)"""
import sys, os, json, time
root = os.path.abspath(sys.argv[1]); M = os.path.join(root, 'realization', 'moderate')
sys.path[:0] = [os.path.join(M, 'explicit20to22'), os.path.join(M, 'explicit9')]
sys.dont_write_bytecode = True
os.chdir(os.path.join(M, 'explicit9'))            # build12 reads data/openings.json relative to its folder
from build12 import *
args = [os.path.abspath(os.path.join(os.environ.get('CALLER_CWD', '.'), t)) if i < 4 else t for i, t in enumerate(sys.argv[2:])]
SEC, FIRST, METH, OUT, OD, SW = args[0], args[1], args[2], args[3], tuple(args[4]), bool(int(args[5]))
mp.mp.dps = 115; t0 = time.time(); D = json.load(open(SEC)); F = json.load(open(FIRST)); K, e = D['K'], D['e']; assert F['K'] == K
O = json.load(open('data/openings.json'))[D['op']-1]; D['fam'] = O['fam']; par = OP.root(O['fam'], float(O['par'])); d = float(D['d'])
nodes = [float(t) for t in D['x']]+[float(s[1]) for s in D['stages']]+[(1-float(m))/d for m in D['marks']]+[1/d]; h = hidden(O['fam'], par, 1, nodes)
S2, rho, P = second12(D, par, h, OD, SW, False); print(" node order", ''.join(OD), SW, "max|a| of the second part", mp.nstr(max(abs(v) for r_ in S2.A for v in r_), 4))
B2 = words(S2, P, rho, e); S1, marks = build_first(F, METH, False, 0); B1 = coefrows(S1, K); A, b = join(S1, mpf(D['marks'][0]), marks, B1, K, S2, rho, B2, P, e)
write(OUT, A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 115-digit build" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)",
                  "built by realization/certify29/numbuild.py from %s with the opening node order %s %s" % (os.path.basename(SEC), ''.join(OD), SW)])
print(" written", OUT, "%.0f s" % (time.time()-t0))
def readtab(fn):
    st = {}
    for line in open(fn):
        t = line.split()
        if t and t[0] in ('a', 'b'): st[(t[0], int(t[1]), int(t[2]) if t[0] == 'a' else 0)] = mpf(t[-1])
    return st
if len(sys.argv) > 8:                              # compare with a tableau file (e.g. the certified out29/tableau.txt)
    T1, T2 = readtab(OUT), readtab(os.path.abspath(os.path.join(os.environ.get('CALLER_CWD', '.'), sys.argv[8])))
    worst = max(abs(T1.get(k, 0)-T2.get(k, 0))/max(1, abs(T2.get(k, 0))) for k in set(T1) | set(T2))
    print(" largest distance to %s relative to max(1,|a|): %s" % (sys.argv[8], mp.nstr(worst, 3)))
