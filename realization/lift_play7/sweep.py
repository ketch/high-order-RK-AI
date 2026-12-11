"""Run the construction of exact_build.py for many seeds (rational case only) and keep the plays of smallest height.
usage: python3 sweep.py seed0 nseeds out.json
Height of a play = largest number of bits of a numerator or denominator among its nodes and functional coefficients
(functionals scaled to coprime integers first)."""
import sys, json, random, time
from math import gcd
from flint import fmpq
from gengine import QField, RFField, GState, embed
from construct import opening, middle, finish, stage_unique, PAT7, PAT8


def prim(nu):
    """scale a rational vector to coprime integers"""
    from math import lcm
    L = 1
    for c in nu:
        L = lcm(L, int(c.q))
    v = [int(c * L) for c in nu]
    g = 0
    for a in v:
        g = gcd(g, a)
    return [fmpq(a // g) for a in v] if g else [fmpq(0)] * len(v)


def height(moves):
    b = 0
    for x, H, nu in moves:
        b = max(b, int(x.p).bit_length(), int(x.q).bit_length())
        for c in prim(nu):
            b = max(b, int(c.p).bit_length())
    return b


def best_finish(S, pat, start, rnd, tries=8):
    best = None
    for _ in range(tries):
        try:
            T = finish(S, pat, start, rnd)
        except AssertionError:
            continue
        if best is None or height(T.moves[start:]) < height(best.moves[start:]):
            best = T
    return best


s0, ns, outf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
Q, R = QField(), RFField()
best = None
for seed in range(s0, s0 + ns):
    rnd = random.Random(seed)
    try:
        S8, y, c1, c2 = opening(7, Q, rnd, PAT7)
        x11 = fmpq(rnd.choice([-1, 1]) * rnd.randint(1, 30), rnd.randint(1, 5))
        S8r = embed(S8, R, R.from_q)
        h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
        _, _, _, C, _ = middle(S8r, R.from_q(y), h, R.from_q(x11))
        _, fac = C.n.factor()
        found = None
        for g, e in fac:
            if g.degree() != 1 or e != 1:
                continue
            p = -g[0] / g[1]
            S11, z, f, Ck, _ = middle(S8, y, [a + p * b for a, b in zip(c1, c2)], x11)
            assert Ck == 0 and not S11.isused(z)
            S12, L = stage_unique(S11, z, 7, 6)
            if L != 6:
                continue
            T7 = best_finish(S12, PAT7, 12, rnd)
            T8 = GState(8, Q)
            T8.apply(Q.zero, 8, [Q.one] + [Q.zero] * 8)
            for (x, H, nu) in S12.moves[1:12]:
                T8.apply(x, H, list(nu) + [Q.zero], check=False)
            T8 = best_finish(T8, PAT8, 12, rnd)
            if T7 is None or T8 is None:
                continue
            found = (T7, T8, p, z)
            break
        if found is None:
            print('seed', seed, 'no rational play', [(g.degree(), e) for g, e in fac], flush=True)
            continue
        T7, T8, p, z = found
        assert len(T7.U[7]) == 0 and T7.d()[7] == 10 and len(T8.U[8]) == 0 and T8.d()[8] == 13
        hk = (height(T7.moves), height(T8.moves))
        print('seed', seed, 'heights (bits) k7, k8:', hk, flush=True)
        if best is None or max(hk) < best[0]:
            best = (max(hk), seed, T7, T8, p, z)
    except AssertionError as e:
        print('seed', seed, 'failed:', str(e)[:100], flush=True)
hb, seed, T7, T8, p, z = best
out = {'seed': seed, 'height_bits': hb, 'p': str(p), 'results': [{
    'k7': [[str(x), H, [str(c) for c in prim(nu)]] for x, H, nu in T7.moves],
    'k8': [[str(x), H, [str(c) for c in prim(nu)]] for x, H, nu in T8.moves]}]}
json.dump(out, open(outf, 'w'), indent=0)
print('best seed', seed, 'height', hb, 'written', outf)
