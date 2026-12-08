"""Methods from iahp.jl: second part with the opening I alpha (checks/order14_nonlinear/CHECK.md, Section 2), first parts with K = 7 (18 stages), 8 (22), 9 (26), 10 (30), 11 (36).
python3 build_ia.py SECOND.json FIRST out.txt [random seed for the hidden parameters]      FIRST: - for K = 7, 8, 9; FIRST.json:METHOD for K = 10, 11."""
from build9 import *
from types import SimpleNamespace
from first10 import build_first10
from refine import marks_hp
import random
def opening(D, h):
    """stages 1..11 of the end I alpha, unit c = 1. h = (r2, r3, x6, x8, x10)"""
    a, b, x6, x8, x10 = h; g = 6*a*b-4*(a+b)+3; b2 = (2*b-1)/(12*a*(b-a)*(1-a)); b3 = (1-2*a)/(12*b*(b-a)*(1-b)); b4 = g/(12*(1-a)*(1-b)); r5 = [1-b2-b3-b4, b2, b3, b4]
    a32 = b*(b-a)/(2*a*(1-2*a)); a42 = (1-a)*(a+b-1-(2*b-1)**2)/(2*a*(b-a)*g); a43 = (1-2*a)*(1-a)*(1-b)/(b*(b-a)*g); S = Sys([[], [a], [b-a32, a32], [1-a42-a43, a42, a43]], r5, 4, False)
    n = 20; par = lambda x: (1-x)/(1-(1+D)*x); ff = lambda k, i: mpf(mp.ff(k, i)); d = lambda i: [ff(k, i) for k in range(n)]; o = lambda i: [mpf(mp.factorial(i)) if k == i else mpf(0) for k in range(n)]; G = 12*D*(D+1); x7, x9, x11 = par(x6), par(x8), par(x10)
    S.stage(x6, 4, lin((1, d(1)), ((1-x6)/x6, o(1)))); S.stage(x7, 5, lin((1, d(1)), (D, o(1)))); S.stage(x8, 5, lin((1-x9, d(2)), (-x9*D, o(2)))); S.stage(x9, 6, lin((1, d(2)), (D, o(2))))
    S.stage(x10, 6, lin((1-x11, d(3)), (-x11*D, o(3)), (-x11*G, o(1)))); S.stage(x11, 7, lin((1, d(3)), (D, o(3)), (G, o(1)))); return S
def second_ia(D, h):
    e, I = D['e'], D['I']; d = mpf(D['d']); marks = [mpf(0)] + [mpf(x) for x in D['marks']]; x = [mpf(t) for t in D['x']]; n = I+e+4; w = [mpf(1)]
    if D['K'] in (7, 8, 10, 11): pass
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-x[i-1], mpf(1)])
    P = SimpleNamespace(I=I, psi=psi, d=d, marks=marks, x=x); S = opening(mpf(D['D']), h); js = range(5, e+2); print(" second part, dimensions of U(j):", dims(S, js))
    for o, y, f in D['stages']: S.stage(mpf(y), o, [mpf(t) for t in f]); print("   order", o, "node", mp.nstr(S.c[-1], 8), dims(S, js))
    r = S.row(e, psi[0])
    for i in range(1, I+1): r = S.stage(x[i-1], e+1, psi[i], mp_row=[-c for c in r])
    print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r_ in S.A for v in r_), 4)); assert not S.U(e); return S, r, P
def hidden(D, seed, nodes):
    """random hidden parameters whose nodes are well separated from each other and from nodes"""
    rng = random.Random(seed); D = float(D); best = None
    for t in range(4000):
        h = [rng.uniform(-.2, 1.3) for _ in range(5)]; den = [1-(1+D)*x for x in h[2:]]
        if min(map(abs, den)) < .05: continue
        N = [0., 1.]+h+[(1-x)/q for x, q in zip(h[2:], den)]+nodes
        if max(map(abs, N[:10])) > 2.5: continue
        g = 6*h[0]*h[1]-4*(h[0]+h[1])+3; q = min([abs(N[i]-N[j]) for i in range(10) for j in range(len(N)) if i != j and j != i]+[.1*abs(g), .1*abs(1-2*h[0])])
        if best is None or q > best[0]: best = (q, h)
    print(" hidden parameters", [round(x, 4) for x in best[1]], "separation %.4f" % best[0]); return [mpf(round(x, 6)) for x in best[1]]
if __name__ == '__main__':
    mp.mp.dps = 112; D = json.load(open(sys.argv[1])); K, e = D['K'], D['e']; a = mpf(D['marks'][0]); mk = [mpf(m)/a for m in D['marks'][1:]]; d = float(D['d'])
    if K in (7, 8):
        w, m2 = marks_hp(K, [float(x) for x in mk]); assert max(abs(x-y) for x, y in zip(m2, mk)) < mpf(10)**-95, "marks of the first part"
        S1, marks = build_first(K, w, cv8() if K == 7 else stepanov(), mpf('0.35') if K == 7 else m2[2]); cred = "dense order %d, %d stages, seed: %s" % (K+1, S1.n, "Cooper and Verner, order 8, 11 stages" if K == 7 else "Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)")
    elif K == 9: S1, marks = build_first9(mk, [mpf(2), mpf(3), mpf(4)]); cred = "dense order 10 with 26 stages from D. K. Zhang (dzhang314/RKResearch), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)"
    else: fj, meth = sys.argv[2].split(':'); S1, marks = build_first10(json.load(open(fj)), meth); cred = "dense order %d with %d stages (first10.py, %s), seed: %s" % (K+1, S1.n, fj.split('/')[-1], meth.split('/')[-1])
    B1 = test_first(S1, K, marks); nodes = [float(t) for t in D['x']] + [float(s[1]) for s in D['stages']] + [(1-float(m))/d for m in D['marks']] + [1/d]
    h = hidden(D['D'], int(sys.argv[4]) if len(sys.argv) > 4 else 1, nodes); S2, rho, P = second_ia(D, h); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho]); A, b = join(S1, a, marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[3], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)", "first part: "+cred,
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326, with the end I alpha of one_more/order15 and order16 (11 stages)", "second part %s, hidden parameters %s" % (sys.argv[1].split('/')[-1], [mp.nstr(x, 8) for x in h])])
