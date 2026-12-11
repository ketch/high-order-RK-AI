"""Independent exact check of a play over K = Q or Q(a), a^2 + g1 a + g0 = 0 (Python fractions only; no code shared with
gengine.py / construct.py / build10.py).
usage: python3 verify_quad.py plays.json key     (key = k10; file written by build10.py; scalars encoded as [c0, c1])
Checks per stage: node distinct from all earlier nodes; nu supported on P_H; nu kills W_x(H); nu does not kill U_H; the levels
cut form [L, H] equal to the pattern; closure; at the end U_k = 0 and the d-sequence.  Prints slack at the node and at 4 random
rational nodes.  Reports whether a is real (discriminant g1^2 - 4 g0 > 0)."""
import sys, json, random
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr

Z = json.load(open(sys.argv[1]))
key = sys.argv[2]
gp = Z.get('field_poly')
if gp:
    gp = [Fr(c) for c in gp]
    assert len(gp) == 3 and gp[2] == 1
    G0, G1 = gp[0], gp[1]
    disc = G1 * G1 - 4 * G0
    # irreducible over Q: discriminant not a rational square
    from math import isqrt
    assert not (disc >= 0 and isqrt(disc.numerator) ** 2 == disc.numerator and isqrt(disc.denominator) ** 2 == disc.denominator)
else:
    G0 = G1 = None


class E:
    """c0 + c1 a"""
    __slots__ = ('a', 'b')

    def __init__(s, a, b=Fr(0)):
        s.a, s.b = Fr(a), Fr(b)
        if G0 is None:
            assert s.b == 0

    def __add__(s, o): o = o if isinstance(o, E) else E(o); return E(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, E) else E(o); return E(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return E(o) - s
    def __neg__(s): return E(-s.a, -s.b)
    def __mul__(s, o):
        o = o if isinstance(o, E) else E(o)
        if G0 is None:
            return E(s.a * o.a)
        bb = s.b * o.b                       # a^2 = -G1 a - G0
        return E(s.a * o.a - G0 * bb, s.a * o.b + s.b * o.a - G1 * bb)
    __rmul__ = __mul__
    def conj(s): return E(s.a - G1 * s.b, -s.b)      # a -> -G1 - a
    def __truediv__(s, o):
        o = o if isinstance(o, E) else E(o)
        if G0 is None:
            return E(s.a / o.a)
        n = o * o.conj()
        assert n.b == 0 and n.a != 0, 'division by zero'
        t = s * o.conj()
        return E(t.a / n.a, t.b / n.a)
    def __eq__(s, o): o = o if isinstance(o, E) else E(o); return s.a == o.a and s.b == o.b
    def __ne__(s, o): return not s.__eq__(o)
    def __hash__(s): return hash((s.a, s.b))
    def nz(s): return s.a != 0 or s.b != 0


def dec(c):
    return E(Fr(c[0]), Fr(c[1]) if len(c) > 1 else Fr(0))


PAT10 = [(10, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 4), (4, 3), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (8, 6), (7, 6),
         (8, 7), (9, 7), (8, 7), (9, 8), (9, 8), (10, 8), (9, 8), (10, 9), (10, 9), (10, 9), (10, 9), (10, 10), (10, 10), (10, 10),
         (10, 10), (10, 10)]
PAT9 = [(min(H, 9), L) for (H, L) in PAT10 if L <= 9]
pat = {'k10': PAT10, 'k9': PAT9}[key]
play = [(dec(x), H, [dec(c) for c in nu]) for x, H, nu in Z['results'][0][key]]
k = play[0][1]
n = k + 1
Z0 = E(0)


def rref(rows):
    R = [list(r) for r in rows]
    out = []
    for c in range(n):
        i = next((i for i, r in enumerate(R) if r[c].nz()), None)
        if i is None:
            continue
        r = R.pop(i)
        iv = E(1) / r[c]
        r = [a * iv for a in r]
        R = [[a - s[c] * b for a, b in zip(s, r)] for s in R]
        out = [[a - s[c] * b for a, b in zip(s, r)] for s in out]
        out.append(r)
    return out


rank = lambda rows: len(rref(rows)) if rows else 0
U = [[[E(int(i == l)) for i in range(n)] for l in range(j + 1)] for j in range(n)]
Jv = lambda v: [Z0] + [v[i] / (i + 1) for i in range(k)]
Tv = lambda v, x: [(v[i - 1] if i else Z0) - x * v[i] for i in range(n)]
W = lambda H, x: ([Jv(u) for u in U[H - 1]] + [Tv(u, x) for u in U[H - 1]]) if H >= 1 else []


def dt(a, b):
    s = Z0
    for p, q in zip(a, b):
        s = s + p * q
    return s


rnd = random.Random(4321)
gen_nodes = [E(Fr(rnd.randint(10**6, 10**7), rnd.randint(1, 999))) for _ in range(4)]
used = []
for s, (x, H, nu) in enumerate(play):
    assert all(x != u for u in used), 'stage %d: repeated node' % (s + 1)
    assert all(not c.nz() for c in nu[H + 1:]), 'stage %d: nu not supported on P_H' % (s + 1)
    Wr = W(H, x)
    assert all(not dt(w, nu).nz() for w in Wr), 'stage %d: nu does not kill W_x(H)' % (s + 1)
    assert any(dt(r, nu).nz() for r in U[H]), 'stage %d: nu does not cut U_H' % (s + 1)
    sl = len(U[H]) - rank(Wr)
    gsl = min(len(U[H]) - rank(W(H, g)) for g in gen_nodes)
    cut = []
    for j in range(H + 1):
        B = U[j]
        vals = [dt(r, nu) for r in B]
        i0 = next((i for i, v in enumerate(vals) if v.nz()), None)
        if i0 is None:
            continue
        cut.append(j)
        U[j] = rref([[a - (vals[i] / vals[i0]) * b for a, b in zip(B[i], B[i0])] for i in range(len(B)) if i != i0])
        assert len(U[j]) == len(B) - 1
    L = cut[0]
    assert cut == list(range(L, H + 1)), 'stage %d: levels cut %s' % (s + 1, cut)
    assert (H, L) == pat[s], 'stage %d: cut [%d,%d], pattern %s' % (s + 1, L, H, pat[s])
    for j in range(1, n):
        if U[j - 1]:
            assert rank(U[j] + U[j - 1] + W(j, Z0)) == len(U[j]), 'closure violated after stage %d' % (s + 1)
    used.append(x)
    print('stage %2d: node in %s, order %2d, cut [%d,%d], slack at node %d, generic slack %d%s, u = %s' % (
        s + 1, 'Q' if x.b == 0 else 'K\\Q', H, L, H, sl, gsl, '  SPECIAL' if sl > gsl else '', [len(b) for b in U]), flush=True)
assert all(len(b) == 0 for b in U), 'U_k != 0'
d = [sum(1 for (_, H, _) in play if H < j) for j in range(n)]
print('all checks passed: %d stages, U_%d = 0, d = %s, %d distinct nodes; field %s' % (
    len(play), k, d, len(used), 'Q' if G0 is None else 'Q(a), a^2 + (%s) a + (%s) = 0, discriminant %s: %s' % (
        G1, G0, G1 * G1 - 4 * G0, 'real' if G1 * G1 - 4 * G0 > 0 else 'complex')))
