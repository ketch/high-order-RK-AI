"""Second parts from genhp.jl, first parts with K = 9 (26 stages, free marks), 10 (30 stages, first10.py) or 8 (22 stages): build, test, join.
python3 build_gen.py SECOND.json FIRST SEEDS out.txt      FIRST: - for K = 9, FIRST.json:METHOD12 for K = 10.  SEEDS: file.jsonl:line (orders 4 to 10) or METHOD12:-:random:size"""
from build9 import *
from types import SimpleNamespace
from first10 import build_first10
def second_gen(D, seed, verbose=True):
    q, e, I = D['q'], D['e'], D['I']; d = mpf(D['d']); marks = [mpf(0)] + [mpf(x) for x in D['marks']]; x = [mpf(t) for t in D['x']]; n = I+e+4
    w = [mpf(1)]
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-x[i-1], mpf(1)])
    P = SimpleNamespace(I=I, psi=psi, d=d, marks=marks, x=x); S = Sys(seed[0], seed[1], q, False); js = range(e-5, e+2); print(" second part, dimensions of U(j):", dims(S, js))
    for o, y, f in D['stages']: S.stage(mpf(y), o, [mpf(t) for t in f]); print("   order", o, "node", mp.nstr(S.c[-1], 8), dims(S, js))
    r = S.row(e, psi[0])
    for i in range(1, I+1): r = S.stage(x[i-1], e+1, psi[i], mp_row=[-c for c in r])
    print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r_ in S.A for v in r_), 4)); assert not S.U(e); return S, r, P
if __name__ == '__main__':
    mp.mp.dps = 115; D = json.load(open(sys.argv[1])); K, e = D['K'], D['e']; sd = sys.argv[3].split(':'); a = mpf(D['marks'][0]); nodes = [mpf(t) for t in D['x']] + [mpf(s[1]) for s in D['stages']] + [(1-mpf(m))/mpf(D['d']) for m in D['marks']] + [1/mpf(D['d'])]
    if K == 9: S1, marks = build_first9([mpf(m)/a for m in D['marks'][1:]], [mpf(2), mpf(3), mpf(4)]); cred = "dense order 10 with 26 stages from D. K. Zhang (dzhang314/RKResearch), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)"
    elif K in (10, 11): fj, meth = sys.argv[2].split(':'); S1, marks = build_first10(json.load(open(fj)), meth); cred = "dense order %d with %d stages (first10.py, %s), seed: %s (%s)" % (K+1, S1.n, fj.split('/')[-1], '19-stage method of order 12' if K == 10 else '25-stage method of order 14', meth.split('/')[-1])
    B1 = test_first(S1, K, marks)
    if D['q'] < 12: L = json.loads(open(sd[0]).read().splitlines()[int(sd[1])-1]); assert L['Q'] == D['q']; seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True)
    else: seed = seed12(sd[0], None, int(sd[2]), float(sd[3]), nodes)
    c = [mp.fsum(r) for r in seed[0]]; print(" seed nodes", [mp.nstr(x, 6) for x in c], "weights", [mp.nstr(x, 5) for x in seed[1]]); print(" least distance to the other nodes", mp.nstr(min(abs(x-y) for x in c for y in nodes), 3))
    S2, rho, P = second_gen(D, seed); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho]); A, b = join(S1, a, marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[4], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)", "first part: "+cred,
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326; structure suggested by D. K. Zhang's methods (dzhang314/RKResearch)", "second part %s, seed %s" % (sys.argv[1].split('/')[-1], sys.argv[3].split('/')[-1])])
