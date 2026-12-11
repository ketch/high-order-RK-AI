"""Exact construction of the d_7 = 10 play (and the d_8 = 13 play) over Q or a number field.

usage: python3 exact_build.py seed out_prefix
  1. stages 1-8 over Q with random choices (seed), node y of stage 10 rational;
  2. stages 9-11 over Q(p) (p = parameter of the element h, see construct.py); C(p) = nu_z(f) as a rational function;
  3. for each irreducible factor g of the numerator of C: K = Q (deg g = 1) or Q[a]/(g); rebuild stages 9-12 over K with p = root,
     check that stage 12 cuts exactly [6,7], finish stages 13-18 (k = 7) generically over K, and, with the same stages 1-14,
     stages 15-22 of the k = 8 pattern;
  4. write the plays (JSON); verify.py checks them independently.
"""
import sys, json, random, time
from flint import fmpq, fmpq_poly
from gengine import QField, RFField, NFField, RF, embed
from construct import opening, middle, finish, stage_unique, PAT7, PAT8

seed, outp = int(sys.argv[1]), sys.argv[2]
rnd = random.Random(seed)
Q = QField()
t0 = time.time()
while True:
    try:
        S8, y, c1, c2 = opening(7, Q, rnd, PAT7)
        break
    except AssertionError as e:
        print('opening failed:', e, flush=True)
x11 = fmpq(rnd.choice([-1, 1]) * rnd.randint(61, 300), rnd.randint(1, 7))
print('stages 1-8 over Q: nodes', [str(x) for x in S8.used], ' y =', y, ' x11 =', x11, flush=True)

R = RFField()
S8r = embed(S8, R, R.from_q)
h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
S11r, zr, fr, C, nuz = middle(S8r, R.from_q(y), h, R.from_q(x11))
print('C(p): numerator degree %d, denominator degree %d  [%.1f s]' % (C.n.degree(), C.d.degree(), time.time() - t0), flush=True)
print('z(p) =', zr, flush=True)
cont, fac = C.n.factor()
fac = sorted(fac, key=lambda t: t[0].degree())
print('factors of the numerator (degree, multiplicity):', [(g.degree(), e) for g, e in fac], flush=True)

results = []
for g, e in fac:
    if g.degree() == 1:
        K = Q
        al = -g[0] / g[1]
        conv = Q.from_q
    else:
        K = NFField(g)
        al = K.a
        conv = K.from_q
    tag = 'factor %s' % (g if g.degree() <= 4 else 'of degree %d' % g.degree())
    try:
        S8k = embed(S8, K, conv)
        hk = [conv(a) + al * conv(b) for a, b in zip(c1, c2)]
        S11, z, f, Ck, nuzk = middle(S8k, conv(y), hk, conv(x11))
        assert K.iszero(Ck), 'C does not vanish at the root'
        assert not S11.isused(z), 'z is a used node'
        S12, L = stage_unique(S11, z, 7, 6)
        assert L == 6, 'stage 12 cuts [%d,7]' % L
        S12.check_closure()
        done = None
        for attempt in range(20):
            try:
                T7 = finish(S12, PAT7, 12, rnd)
                done = T7
                break
            except AssertionError as err:
                last = err
        assert done is not None, 'finish k = 7: %s' % last
        T7 = done
        assert len(T7.U[7]) == 0 and T7.d() == [0, 0, 1, 2, 4, 6, 8, 10]
        # k = 8: same stages 2-14, stage 1 of order 8
        S8b = GS = None
        from gengine import GState
        T8 = GState(8, K)
        T8.apply(K.zero, 8, [K.one] + [K.zero] * 8)
        for (x, H, nu) in T7.moves[1:14]:
            T8.apply(x, H, list(nu) + [K.zero], check=False)
        done8 = None
        for attempt in range(20):
            try:
                done8 = finish(T8, PAT8, 14, rnd)
                break
            except AssertionError as err:
                last = err
        assert done8 is not None, 'finish k = 8: %s' % last
        assert len(done8.U[8]) == 0 and done8.d() == [0, 0, 1, 2, 4, 6, 8, 10, 13]
        print('%s: SUCCESS, d_7 = 10 and d_8 = 13 plays built over %s  [%.1f s]' % (tag, K.name, time.time() - t0), flush=True)
        rr = g.real_roots() if g.degree() > 1 else None
        results.append({'minpoly': [str(c) for c in g.coeffs()], 'degree': g.degree(), 'n_real_roots': (len(rr) if rr is not None else 1),
                        'p': K.s(al), 'z': K.s(z),
                        'k7': [[K.s(x), H, [K.s(c) for c in nu]] for x, H, nu in T7.moves],
                        'k8': [[K.s(x), H, [K.s(c) for c in nu]] for x, H, nu in done8.moves]})
    except AssertionError as err:
        print('%s: failed: %s' % (tag, err), flush=True)
json.dump({'seed': seed, 'y': str(y), 'x11': str(x11), 'C_num_factors': [([str(c) for c in g.coeffs()], e) for g, e in fac],
           'results': results}, open(outp + '.json', 'w'))
print('written', outp + '.json', ' successes:', len(results), flush=True)
