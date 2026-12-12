"""Check A of cgpt/order36-gap (147 stages, order 36): own numerical test of the 76-stage degree-17 adjoint
(the linear system (At, Ct, zt) with row rho and coefficient rows H) against the hypotheses of Theorem E
(realization/nonlinear/build/NOTES.md), independently of the construction code.

Usage: python3 -I adjoint_check.py ADJ.json PREDICTOR.json [NRANDOM] [SEED]
  ADJ.json, PREDICTOR.json: the checkpoint files written by `reduce.py ... prepare` and `dense18.py ... dense17`
  (lists of [m, r] balls, value m 2^-bits, radius r 2^-bits). Only the ball midpoints are used.

Tests (n = 17 dense order, e = 17, I = 7, marks x_1 = 0, x_i = (17/19) y_i, d = 23/25, scaled system (d At, d Ct)):
  (L)  At strictly lower triangular, At zt = Ct zt.
  (H1) (d rho)(d Ct)^i w(d At, d Ct) zt = int_0^1 pi(1-s) s^i w(J,t)1(s) ds  for 0 <= i <= I, |w| <= e,
  (H2) the same for 0 <= i <= I-1, |w| = e+1,
  (H3) rho_s != 0 and 1 - d ct_s is not a mark (smallest distances printed),
  (Adm) H_k w(At, Ct) zt = coefficient of t^k in w(J,t)1 for 0 <= k <= e, |w| <= e,
  all words |w| <= FULL, plus NRANDOM random words of each longer length; controls: (H1) at |w| = e+1 for i = I and
  (H2) at |w| = e+2 for i = 0, (Adm) at |w| = e+1, which should fail for some word.
pi(t) = prod (t - x_i). Words w in the letters A (integration J) and C (multiplication by t), applied right to left.
Own code: fixed-point integers (exact reading of the ball midpoints) and fractions; nothing from cgpt/ is imported.
"""
import json, random, sys, time
from fractions import Fraction as F

adj_path, pred_path = sys.argv[1], sys.argv[2]
NRANDOM = int(sys.argv[3]) if len(sys.argv) > 3 else 300
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
FULL = 11
n_dense, e, I = 17, 17, 7
a, d = F(17, 19), F(23, 25)

bits, A, (c, z, rho), H = json.load(open(adj_path))
pbits, _, pmarks, _ = json.load(open(pred_path))
P = bits
A = [[m for m, r in row] for row in A]
c = [m for m, r in c]; z = [m for m, r in z]; rho = [m for m, r in rho]
H = [[m for m, r in row] for row in H]
n2 = len(c)
print('adjoint stages', n2, 'bits', P, 'coefficient rows', len(H))
assert len(H) == e + 1 and all(len(r) == n2 for r in A + H) and len(z) == len(rho) == n2

def fx(q):  # Fraction -> fixed point
    return (q.numerator << P) // q.denominator if q >= 0 else -((-q.numerator << P) // q.denominator)
def mul(x, y): return (x * y) >> P
def dot(u, v): return sum(p * q for p, q in zip(u, v)) >> P
def matvec(M, v): return [sum(p * q for p, q in zip(row, v)) >> P for row in M]
def tofloat(x): return x / (1 << P)

marks = [F(0)] + [a * F(y) for y, _ in pmarks]
assert len(set(marks)) == len(marks) == n_dense + 1 - I, (len(marks), len(set(marks)))
print('marks (g = %d):' % len(marks), [float(m) for m in marks])

# (L)
assert all(A[i][j] == 0 for i in range(n2) for j in range(i, n2)), 'At not strictly lower triangular'
Az = matvec(A, z); Cz = [mul(ci, zi) for ci, zi in zip(c, z)]
scale = max(max(abs(x) for x in Az), 1 << P)
print('(L) max |At zt - Ct zt| / max(1,|At zt|) = %.3e' % (max(abs(p - q) for p, q in zip(Az, Cz)) / scale))

# (H3)
dist = []
for s in range(n2):
    x = F(1) - d * F(c[s], 1 << P)
    dist.append(min(abs(x - m) for m in marks))
print('(H3) min |rho_s| = %.3e, min distance of 1 - d ct_s to a mark = %.3e' %
      (min(abs(tofloat(r)) for r in rho), float(min(dist))))
nodes = [F(ci, 1 << P) for ci in c]
print('nodes ct: min %.6g max %.6g; abscissas 1 - d ct in [%.6g, %.6g]' %
      (float(min(nodes)), float(max(nodes)), float(1 - d * max(nodes)), float(1 - d * min(nodes))))

# pi(1-s) and the moments int_0^1 pi(1-s) s^k ds
pi = [F(1)]
for m in marks:  # multiply by (t - m)
    pi = [-m * pi[0]] + [pi[k - 1] - m * pi[k] for k in range(1, len(pi))] + [pi[-1]]
# pi(1-s) = sum_k pi_k (1-s)^k, expand
from math import comb
pis = [F(0)] * len(pi)
for k, p in enumerate(pi):
    for j in range(k + 1):
        pis[j] += p * comb(k, j) * (-1) ** j
MOM = [sum(p / (k + j + 1) for j, p in enumerate(pis)) for k in range(60)]

def poly_word(w):
    """w(J,t)1 as coefficient list; letters applied right to left"""
    p = [F(1)]
    for L in reversed(w):
        p = [F(0)] + ([q / (k + 1) for k, q in enumerate(p)] if L == 'A' else p)
    return p

# vectors v_w = w(At, Ct) zt, rows rho Ct^i, scaled factors
rows_rho = [rho]
for i in range(I):
    rows_rho.append([mul(r, ci) for r, ci in zip(rows_rho[-1], c)])
dpow = [fx(d ** k) for k in range(60)]

def apply(L, v): return matvec(A, v) if L == 'A' else [mul(ci, vi) for ci, vi in zip(c, v)]

def vec(w):
    v = z
    for L in reversed(w):
        v = apply(L, v)
    return v

worst = {}
def record(key, val):
    worst[key] = max(worst.get(key, 0.0), val)

def test(w, v):
    L = len(w)
    p = poly_word(w)
    for i in range(I + 1):
        if not ((L <= e) or (L == e + 1 and i <= I - 1) or (L == e + 1 and i == I) or (L == e + 2 and i == 0)):
            continue
        lhs = mul(dot(rows_rho[i], v), dpow[1 + i + L])
        rhs = sum(q * MOM[i + k] for k, q in enumerate(p))
        sc = max(1.0, sum(abs(tofloat(x) * tofloat(y)) for x, y in zip(rows_rho[i], v)) * float(d) ** (1 + i + L))
        dev = abs(lhs - fx(rhs)) / (1 << P)
        key = ('H1' if L <= e else 'H2' if i <= I - 1 and L == e + 1 else 'control H1 |w|=e+1, i=I' if L == e + 1 else 'control H2 |w|=e+2, i=0')
        record(key, dev / sc)
    if L <= e + 1:
        for k in range(e + 1):
            lhs = dot(H[k], v)
            rhs = p[k] if k < len(p) else F(0)
            sc = max(1.0, sum(abs(tofloat(x) * tofloat(y)) for x, y in zip(H[k], v)))
            dev = abs(lhs - fx(rhs)) / (1 << P)
            record('Adm' if L <= e else 'control Adm |w|=e+1', dev / sc)

t0 = time.time()
level = {'': z}
count = 0
for L in range(1, FULL + 1):
    new = {}
    for w, v in level.items():
        for X in 'AC':
            new[X + w] = apply(X, v)
    level = new
    for w, v in level.items():
        test(w, v); count += 1
    print('  all words of length %d done (%d words, %.0f s)' % (L, count, time.time() - t0), flush=True)
for L in range(FULL + 1, e + 3):
    for _ in range(NRANDOM if L <= e + 1 else NRANDOM // 3):
        w = ''.join(random.choice('AC') for _ in range(L))
        test(w, vec(w)); count += 1
    print('  %d random words of length %d done (%.0f s)' % (NRANDOM if L <= e + 1 else NRANDOM // 3, L, time.time() - t0), flush=True)
print('words tested:', count)
for k in sorted(worst):
    print('  %-28s largest scaled defect %.3e' % (k, worst[k]))
