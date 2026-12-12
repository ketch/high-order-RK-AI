"""Methods from n9hp.jl: second part with the openings of openings.py (15 stages, orders 7, 8, 8, 8 at the end), five stages of order 9, chain. First parts as in ../explicit17to21/build_ia.py.
python3 build_n.py SECOND.json FIRST out.txt [random seed for the hidden parameters]      FIRST: - for K = 8, 9; FIRST.json:METHOD for K = 10; FIRST.json:SEED (j8hp.jl, seedq.py) for the first part of Section 7 with K = 8"""
from build9 import *
from types import SimpleNamespace
from first10 import build_first10
from refine import marks_hp
import openings as OP, random, itertools
from info import load
def second_n(D, h, od, sw, verbose=True):
    e, I = D['e'], D['I']; d = mpf(D['d']); marks = [mpf(0)] + [mpf(x) for x in D['marks']]; x = [mpf(t) for t in D['x']]; n = I+e+4; w = [mpf(1)]
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-x[i-1], mpf(1)])
    P = SimpleNamespace(I=I, psi=psi, d=d, marks=marks, x=x); S, W = OP.build15(D['fam'], OP.root(D['fam'], float(D['par'])), h, od, sw, False); OP.row9(S, W); js = range(5, e+2)
    if verbose: print(" second part, dimensions of U(j) after 15 stages:", dims(S, js))
    for o, y, f in D['stages']:
        y = mpf(y); y = next((c for c in S.c if abs(c-y) < mpf(10)**-60), y); S.stage(y, o, [mpf(t) for t in f])
        if verbose: print("   order", o, "node", mp.nstr(S.c[-1], 8), dims(S, js), "max|row| %s" % mp.nstr(max(map(abs, S.A[-1])), 4))
    r = S.row(e, psi[0])
    for i in range(1, I+1): r = S.stage(x[i-1], e+1, psi[i], mp_row=[-c for c in r])
    if verbose: print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r_ in S.A for v in r_), 4)); print("  nodes", [mp.nstr(c, 6) for c in S.c])
    assert not S.U(e); return S, r, P
def hidden(D, seed, nodes):
    """random hidden parameters (r2, r3, x6, x8, x10): the nodes of the stages 2'..11' are well separated from each other and from nodes"""
    rng = random.Random(seed); best = None; par = OP.root(D['fam'], float(D['par'])); dps = mp.mp.dps
    for t in range(150):
        h = [rng.uniform(-.2, 1.3) for _ in range(5)]; g = 6*h[0]*h[1]-4*(h[0]+h[1])+3
        if min(abs(g), abs(1-2*h[0]), abs(h[0]-h[1])) < .05: continue
        mp.mp.dps = 60
        try: S, _ = OP.build11(D['fam'], par*1, [mpf(x) for x in h], False); N = [float(c) for c in S.c]; big = float(max(abs(v) for r in S.A for v in r))
        except (ValueError, AssertionError, ZeroDivisionError, StopIteration): continue
        finally: mp.mp.dps = dps
        if max(map(abs, N)) > 3: continue
        eq = {(3, 4), (7, 8) if D['fam'] == 'Ib' else (5, 6)}; q = min([abs(N[i]-N[j]) for j in range(11) for i in range(j) if (i, j) not in eq]+[abs(a-b) for a in N[1:] for b in nodes if abs(b-1) > 1e-12 or abs(a-1) > 1e-12])/(1+big/30)
        if best is None or q > best[0]: best = (q, h, big)
    print(" hidden parameters", [round(x, 4) for x in best[1]], "quality %.4f max|a| %.1f" % (best[0], best[2])); return [mpf(str(round(x, 6))) for x in best[1]]
if __name__ == '__main__':
    import os; mp.mp.dps = int(os.environ.get("DPS", "112")); D = json.load(open(sys.argv[1])); K, e = D['K'], D['e']; a = mpf(D['marks'][0]); mk = [mpf(m)/a for m in D['marks'][1:]]; d = float(D['d'])
    nodes = [float(t) for t in D['x']] + [float(s[1]) for s in D['stages']] + [(1-float(m))/d for m in D['marks']] + [1/d]; h = hidden(D, int(sys.argv[4]) if len(sys.argv) > 4 else 1, nodes); best = None
    for od in (('w', 'p', 'p', 'w'), ('w', 'p', 'w', 'p')):
        for sw in (False, True):
            try: T = second_n(D, h, od, sw, best is None)
            except (ValueError, AssertionError) as x: print("  second part fails", od, sw, repr(x)[:150]); continue
            q = max(abs(v) for r_ in T[0].A for v in r_); mr = min(abs(t) for t in T[1]); print("  order of the nodes", od, sw, "max|a| %s, smallest |rho| %s" % (mp.nstr(q, 4), mp.nstr(mr, 3)))
            if best is None or q < best[0]: best = (q, T, od, sw)
    assert best, "second part"; S2, rho, P = best[1]; B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho])
    if K == 8 and sys.argv[2] != '-':
        from first8s import stages8, build_first8; f1, sf = sys.argv[2].split(':'); F = json.load(open(f1)); ST, df = stages8([mpf(x) for x in F['q']], mpf(F['s']), [mpf(x) for x in F['x']]); y6 = mpf(next(l for l in open(sf) if l.startswith('# y6')).split()[2]); S1, marks = build_first8(load(sf, 13), ST, y6, [mpf(x) for x in F['x'][:3]], True); assert max(abs(x-mpf(y)) for x, y in zip(mk, F['x'][:3])) < mpf(10)**-95
        cred = "dense order 9, 22 stages (first8s.py), seed: 13 stages, order 9, of the type of M. Moenius (see THIRD_PARTY.md), file %s" % sf.split('/')[-1]
    elif K == 8: w, m2 = marks_hp(K, [float(x) for x in mk]); assert max(abs(x-y) for x, y in zip(m2, mk)) < mpf(10)**-95, "marks of the first part"; S1, marks = build_first(K, w, stepanov(), m2[2]); cred = "dense order 9, 22 stages, seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)"
    elif K == 9: S1, marks = build_first9(mk, [mpf(2), mpf(3), mpf(4)]); cred = "dense order 10 with 26 stages from D. K. Zhang (dzhang314/RKResearch), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)"
    else: fj, meth = sys.argv[2].split(':'); S1, marks = build_first10(json.load(open(fj)), meth); cred = "dense order %d with %d stages (first10.py, %s), seed: %s" % (K+1, S1.n, fj.split('/')[-1], meth.split('/')[-1])
    B1 = test_first(S1, K, marks); A, b = join(S1, a, marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[3], A, b, digits=int(os.environ.get("DIG", "80")), header=["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, %s digits" % (len(b), K+e+3, os.environ.get("DIG", "80")), "layout: a i j value, b i value (1-based)", "first part: "+cred,
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326, with an opening of type %s (openings.py, NOTES.md Section 3)" % D['fam'], "second part %s, hidden parameters %s, node order %s %s" % (sys.argv[1].split('/')[-1], [mp.nstr(x, 8) for x in h], ''.join(best[2]), best[3])])
