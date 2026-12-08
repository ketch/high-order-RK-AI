# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Copy of ../explicit2/build20.py, also for e = 9 (order 21 with 54 stages): see the end of the file for the arguments
First part: D. K. Zhang's 26 stages (note erk_nested_four_mark_contrasts_order20_51_20261123.md in dzhang314/RKResearch), rebuilt here
with Lemma A: Stepanov's method and its endpoint; E_{1/2} (order 7); E_u + k E_{1/2} (order 8); E_u + E_z + 2k E_{1/2} (order 9), where
u = (1-1/sqrt 3)/2, z = 1-u, k = 16/27; E_{1/3} (order 8); three signed functionals of order 9 at the free nodes s1, s2, s3; three marks of order 10."""
from build import *
import moveseed

def build_first9(mk, sn, verbose=True):
    """mk: the marks v, b, c divided by a (this order). Returns the system and the marks as (node, stage)"""
    K = 9; A, b = stepanov(); S = Sys(A, b, 10, True); n = 22; marks = [(mpf(1), S.n - 1)]; js = range(5, 11); h = mpf(1) / 2; u = (1 - 1 / mp.sqrt(3)) / 2; z = 1 - u; k = mpf(16) / 27
    if verbose: print(" first part, dimensions of U(j):", dims(S, js))
    S.stage(h, 7, E_(h, n)); S.stage(u, 8, lin((1, E_(u, n)), (k, E_(h, n)))); S.stage(z, 9, lin((1, E_(u, n)), (1, E_(z, n)), (2 * k, E_(h, n)))); S.stage(mpf(1) / 3, 8, E_(mpf(1) / 3, n))
    if verbose: print("  after the prefix (20 stages):", dims(S, js))
    v, b_, c = mk; I, E = (lambda x: I_(x, n)), (lambda x: E_(x, n))
    for s, main, rest in ((sn[0], I(c), [I(b_), I(v), E(b_), E(v)]), (sn[1], I(b_), [I(v), E(v)]), (sn[2], I(v), [])):
        C = [f for q in S.U(8) for f in (J(q), tx(q, s))]; assert len(C) == len(rest)
        if C: x, fr = solve([[app(r, f) for r in rest] for f in C], [app(main, f) for f in C]); assert not fr; main = lin((1, main), *[(-y, r) for y, r in zip(x, rest)]); print("  coefficients", [mp.nstr(y, 8) for y in x])
        S.stage(s, 9, main)
    for x in (v, b_, c): S.stage(x, 10, E(x)); marks.append((x, S.n - 1))
    if verbose: print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r in S.A for v in r), 4))
    assert not S.U(K); return S, marks

def seed12(f, target, sd, size, others, verbose=True):
    """19-stage linear seed of order 12 near the stored method f (c_2 = target, or no condition if target is None), no zero weight. others: nodes to avoid"""
    from info import load
    from moveseed import move, flat, correct, unpack, jac
    moveseed.CUT = 1e-13; n = 19; A, b = load(f, n); v = flat(A, b)
    if target is not None: v = move(v, n, 12, {2: float(target)}, h=.1, hmin=1e-4); assert v is not None, "c_2 not reached"
    rng = np.random.default_rng(sd); node = [] if target is None else [(2, float(target))]; hp = [] if target is None else [(2, target)]; D = jac(v, n, 12, node); D = D/np.maximum(np.linalg.norm(D, axis=1), 1e-30)[:, None]; U, S, V = np.linalg.svd(D); k = int((S > 1e-12).sum()); N = V[k:]; best = None
    for t in range(40):
        w, r = correct(v + size*rng.uniform(.2, 1)*(rng.normal(size=len(N)) @ N), n, 12, node)
        if r > 1e-11 or abs(w).max() > 30: continue
        A, b = unpack(w, n); c = A.sum(1); gap = min(abs(x-float(y)) for x in c for y in others); m = min(abs(b)); q = min(gap*1e-3, m)
        if best is None or q > best[0]: best = (q, gap, m, w)
    q, gap, m, w = best; print(" seed: null space", len(N), "distance to other nodes %.1e, smallest weight %.1e, size %.1f" % (gap, m, abs(w).max())); return hp_refine(w, n, 12, hp, tol=1e-12, verbose=verbose)

if __name__ == '__main__':
    """python3 build9.py refined.json SEEDS out.txt; SEEDS = file.jsonl:line (order 8 or 10), or method12.txt:mark:random:size (order 12; mark = -, or the number of the mark placed at 1-d c_2)"""
    D = json.load(open(sys.argv[1])); mp.mp.dps = D['dps']; e, K, I, br = D['e'], D['K'], D['I'], D['br']; assert K == 9 and e in (8, 9, 10); v = [mpf(x) for x in D['v']]; sn = [mpf(2), mpf(3), mpf(4)]
    q = seedU(SEED[e], e - 3)[0]; r, P, T1, T2, T3, s6 = residual(v, e, I, None, br, q, seedU(SEED[e], e), True); P.br = br; print("residual", mp.nstr(max(map(abs, r)), 3))
    S1, marks = build_first9(P.mk, sn); B1 = test_first(S1, K, marks); sd = sys.argv[2].split(':')
    if e < 10: L = json.loads(open(sd[0]).read().splitlines()[int(sd[1]) - 1]); assert L['Q'] == SEED[e]; seed = hp_refine(np.array(L['v']), L['s'], L['Q'], [], verbose=True)
    else: seed = seed12(sd[0], None if sd[1] == '-' else (1 - P.marks[int(sd[1])]) / P.d, int(sd[2]), float(sd[3]), [x for x in P.x + P.s + [s6]] + [(1 - m) / P.d for m in P.marks ])
    print(" seed nodes", [mp.nstr(mp.fsum(r), 6) for r in seed[0]], "weights", [mp.nstr(x, 5) for x in seed[1]])
    S2, rho = build_second(P, T1, T2, T3, s6, seed, e); B2 = test_second(S2, P, rho, e); print(" rho", [mp.nstr(x, 4) for x in rho])
    A, b = join(S1, P.a, marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[3], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K + e + 3), "layout: a i j value, b i value (1-based)",
          "first part: dense order 10 with 26 stages from D. K. Zhang (dzhang314/RKResearch, order 20 with 51 stages), seed: Stepanov, order 10, 15 stages (doi:10.5281/zenodo.15429897)",
          "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326", "candidate %s line %d, seed %s" % (D['source'], D['line'], sys.argv[2].split('/')[-1])])
