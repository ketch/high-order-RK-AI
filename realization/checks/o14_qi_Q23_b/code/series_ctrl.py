"""Control of series.py by a different evaluation method, modulo a prime l [M]: read the exact series
(series_N*.txt), map beta to a root r of mu mod l (all twelve roots if mu splits), and substitute the series
directly into W, Dz, Ez, R1z (powers of the truncated series, no Taylor expansion).
Usage: python3 series_ctrl.py INPUT_FOLDER SERIES_FILE"""
import sys
from fractions import Fraction as Fr
from polys import load

W, D, E, R1, lcD = load(sys.argv[1])
rows = {}
for line in open(sys.argv[2]):
    k, *v = line.split()
    rows[k] = [Fr(x) for x in v]
mu = rows["mu"]
N = max(int(k[1:]) for k in rows if k[0] == "b") + 1

def roots_mod(l):
    m = [int(x) % l for x in mu]
    out = []
    for r in range(l):
        s = 0
        for a in reversed(m): s = (s * r + a) % l
        if s == 0: out.append(r)
    return out
def kmap(v, r, l):     # element of K (coefficients of beta^i) -> F_l at beta = r
    s = 0
    for x in reversed(v):
        assert x.denominator % l != 0
        s = (s * r + x.numerator * pow(x.denominator, -1, l)) % l
    return s
def zc(P):
    d = max(e[0] for e in P); return {(d - e[0], e[1], e[2]): v for e, v in P.items()}
def smul(x, y, l):
    out = [0] * N
    for i in range(N):
        if x[i]:
            for j in range(N - i): out[i + j] = (out[i + j] + x[i] * y[j]) % l
    return out

l = 10007
while True:   # a prime l with at least one root of mu and no denominator divisible by l
    l += 2
    if any(l % q == 0 for q in range(3, int(l ** 0.5) + 1, 2)): continue
    if int(mu[-1]) % l == 0: continue
    if any(x.denominator % l == 0 for v in rows.values() for x in v): continue
    rts = roots_mod(l)
    if rts: break
print("l = %d, roots of mu mod l: %s" % (l, rts))
for r in rts:
    bs = [kmap(rows["b%d" % n], r, l) for n in range(N)]
    cs = [kmap(rows["c%d" % n], r, l) for n in range(N)]
    maxc = max(max(e[1] for e in P) for P in (W, D, E, R1)); maxb = max(max(e[2] for e in P) for P in (W, D, E, R1))
    one = [1] + [0] * (N - 1)
    Cp, Bp = [one], [one]
    for _ in range(maxc): Cp.append(smul(Cp[-1], cs, l))
    for _ in range(maxb): Bp.append(smul(Bp[-1], bs, l))
    res = []
    for name, P in [("W", W), ("Dz", zc(D)), ("Ez", zc(E)), ("R1z", zc(R1))]:
        acc = [0] * N
        for (ez, ec, eb), v in P.items():
            if ez >= N: continue
            m = smul(Cp[ec], Bp[eb], l)
            for n in range(N - ez): acc[n + ez] = (acc[n + ez] + v * m[n]) % l
        o = next((n for n in range(N) if acc[n]), None)
        res.append("%s %s" % (name, "0" if o is None else "order %d" % o))
    print("root %d: direct substitution mod z^%d mod l: %s" % (r, N, ", ".join(res)))
