"""Methods from sp12hp.jl: second part with an opening of ../explicit20to22 (openings.py, 15 stages and a free row of order 9), free stages, top stages, chain; first part from fphp.jl or fp6hp.jl (fbuild.py); joined by Theorem E of ../../nonlinear/build/NOTES.md.
python3 build12.py SECOND.json FIRST.json METHOD1 out.txt [which last mark] [seed of the hidden parameters]"""
import sys; sys.dont_write_bytecode = True
import json, random, time
from types import SimpleNamespace
from fbuild import *
from build4 import words
import openings as OP
def second12(D, par, h, od, sw, verbose):
    e, I = D['e'], D['I']; d = mpf(D['d']); marks = [mpf(0)]+[mpf(x) for x in D['marks']]; x = [mpf(t) for t in D['x']]; n = I+e+4; w = [mpf(1)]
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-x[i-1], mpf(1)])
    P = SimpleNamespace(I=I, psi=psi, d=d, marks=marks, x=x); S, W = OP.build15(D['fam'], par, h, od, sw, False); OP.row9(S, W); js = range(5, e+2)
    if verbose: print(" second part, dimensions of U(j) after 15 stages:", dims(S, js))
    for o, y, f in D['stages']:
        f = [mpf(t) for t in f]; sc = max(map(abs, f)); S.stage(mpf(y), o, [t/sc for t in f]); verbose and print("   order", o, "node", mp.nstr(S.c[-1], 8), "z", mp.nstr(S.z[-1], 3), dims(S, js), "max|row|", mp.nstr(max(map(abs, S.A[-1])), 4))
    r = S.row(e, psi[0])
    for i in range(1, I+1): r = S.stage(x[i-1], e+1, psi[i], mp_row=[-c for c in r])
    assert not S.U(e); return S, r, P
def hidden(fam, par, seed, nodes, tries=150):
    """hidden parameters (r2, r3, x6, x8, x10) with well separated nodes (after build_n.py of ../explicit20to22)"""
    rng = random.Random(seed); best = None; dps = mp.mp.dps
    for t in range(tries):
        h = [rng.uniform(-.2, 1.3) for _ in range(5)]; g = 6*h[0]*h[1]-4*(h[0]+h[1])+3
        if min(abs(g), abs(1-2*h[0]), abs(h[0]-h[1])) < .05: continue
        mp.mp.dps = 60
        try: S, _ = OP.build11(fam, par*1, [mpf(x) for x in h], False); N = [float(c) for c in S.c]; big = float(max(abs(v) for r in S.A for v in r))
        except (ValueError, AssertionError, ZeroDivisionError, StopIteration): continue
        finally: mp.mp.dps = dps
        if max(map(abs, N)) > 3: continue
        eq = {(3, 4), (7, 8) if fam == 'Ib' else (5, 6)}; q = min([abs(N[i]-N[j]) for j in range(11) for i in range(j) if (i, j) not in eq]+[abs(a-b) for a in N[1:] for b in nodes if abs(b-1) > 1e-12 or abs(a-1) > 1e-12])/(1+big/30)
        if best is None or q > best[0]: best = (q, h, big)
    print(" hidden parameters", [round(x, 4) for x in best[1]], "quality %.4f max|a| %.1f" % (best[0], best[2])); return [mpf(str(round(x, 6))) for x in best[1]]
if __name__ == '__main__':
    mp.mp.dps = 115; t0 = time.time(); D = json.load(open(sys.argv[1])); F = json.load(open(sys.argv[2])); K, e = D['K'], D['e']; wh = int(sys.argv[5]) if len(sys.argv) > 5 else 0; assert F['K'] == K
    O = json.load(open('data/openings.json'))[D['op']-1]; D['fam'] = O['fam']; par = OP.root(O['fam'], float(O['par'])); assert abs(par-mpf(O['par'])) < mpf(10)**-100; d = float(D['d'])
    nodes = [float(t) for t in D['x']]+[float(s[1]) for s in D['stages']]+[(1-float(m))/d for m in D['marks']]+[1/d]; h = hidden(O['fam'], par, int(sys.argv[6]) if len(sys.argv) > 6 else 1, nodes); best = None
    for od in (('w', 'p', 'p', 'w'), ('w', 'p', 'w', 'p')):
        for sw in (False, True):
            try: T = second12(D, par, h, od, sw, best is None)
            except (ValueError, AssertionError) as x: print("  second part fails", od, sw, repr(x)[:200]); continue
            q = max(abs(v) for r_ in T[0].A for v in r_); print("  order of the nodes", ''.join(od), sw, "max|a| %s, least |rho| %s" % (mp.nstr(q, 4), mp.nstr(min(abs(t) for t in T[1]), 3)))
            if best is None or q < best[0]: best = (q, T, od, sw)
    assert best, "second part"; S2, rho, P = best[1]; B2 = words(S2, P, rho, e); S1, marks = build_first(F, sys.argv[3], False, wh); B1 = coefrows(S1, K); A, b = join(S1, mpf(D['marks'][0]), marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[4], A, b, digits=110, header=["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 110 digits" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)", "first part: dense order %d with %d stages (%s), seed %s" % (K+1, S1.n, sys.argv[2].split('/')[-1], sys.argv[3].split('/')[-1]),
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326; opening %d (type %s) of realization/moderate/explicit20to22; %s" % (D['op'], O['fam'], sys.argv[1].split('/')[-1]), "hidden parameters %s, node order %s %s" % ([mp.nstr(x, 8) for x in h], ''.join(best[2]), best[3])]); print(" %.0f s" % (time.time()-t0))
