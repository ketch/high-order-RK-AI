# Exact test of the endpoint construction as defined in lean/RKGen/Endpoint.lean (EndData.tab, EndData.weights),
# PROOF.md step 5. Usage: python3 bpN_test_endpoint.py n e seed   (n in {1,2}, 0 <= e <= 2, e <= n)
# Dense base methods (n = 1: Euler; n = 2: c2 = 1), a random second system whose rows Bt_d and rho are found by
# solving the linear-sense conditions, random valid nodes; checks all rooted trees of order <= p + 1, p = n + e + 2.
import sys, random, itertools
from sympy import Rational as R, symbols, Poly, Matrix, integrate, expand, prod, zeros
X = symbols('X')
random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
n = int(sys.argv[1]); e = int(sys.argv[2]); p = n + e + 2

def ang(P): return integrate(P, (X, 0, 1))
def polyJ(P): return integrate(P, (X, 0, X))
def comp1mX(P): return expand(R(1) * P).subs(X, 1 - X).expand()

# words of length <= e
def words(L):
    for l in range(L + 1):
        for w in itertools.product('AC', repeat=l):
            yield list(w)
def act(a, nst, w, v):
    c = [sum(a[i][j] for j in range(i)) for i in range(nst)]
    for Z in reversed(w):
        if Z == 'A': v = [sum(a[i][j] * v[j] for j in range(i)) for i in range(nst)]
        else: v = [c[i] * v[i] for i in range(nst)]
    return v
def wpoly(w, f):
    f = R(1) * f
    for Z in reversed(w):
        f = polyJ(f) if Z == 'A' else expand(X * f)
    return f

# dense method
if n == 1: s0, a0, bp = 1, [[0]], [X]
elif n == 2: s0, a0, bp = 2, [[0, 0], [1, 0]], [X - X**2 / 2, X**2 / 2]
else: raise SystemExit('n <= 2 only')
# second system: random tableau, n2 = number of distinct word columns
n2 = {0: 1, 1: 2, 2: 4}[e]
while True:
    aT = [[R(random.randint(-9, 9), random.randint(1, 5)) if j < i else 0 for j in range(n2)] for i in range(n2)]
    cT = [sum(aT[i][:i]) for i in range(n2)]
    if all(ci != 1 for ci in cT) and len(set(cT)) == n2: break
W = list(words(e))
Wm = Matrix([act(aT, n2, w, [1] * n2) for w in W])  # rows: words, cols: stages
def solve_row(nu, generic=False):
    rhs = Matrix([nu(wpoly(w, 1)) for w in W])
    M = Wm  # r * Wm^T = rhs^T  <=> Wm r = rhs
    sol, params = M.gauss_jordan_solve(rhs)
    sub = {t: (R(random.randint(1, 50), 7) if generic else 0) for t in params}
    return [sol[i].subs(sub) for i in range(n2)]
Bt = [solve_row(lambda P, d=d: Poly(P, X).coeff_monomial(X**d)) for d in range(e + 1)]
while True:
    xs = [R(0)] + [R(random.randint(2, 40), random.randint(3, 11)) for _ in range(n)]
    if len(set(xs)) == len(xs) and all(x != 1 - c for x in xs for c in cT): break
piP = expand(prod(X - x for x in xs))
psi = lambda f: ang(expand(piP * comp1mX(f)))
rho = solve_row(psi, generic=True)
assert all(r != 0 for r in rho), rho
X2 = lambda s: 1 - cT[n2 - 1 - s]
A2 = lambda s, s1: aT[n2 - 1 - s1][n2 - 1 - s]
z2 = lambda s: rho[n2 - 1 - s] / piP.subs(X, X2(s))
ycol = lambda P, s: sum(ang(expand((1 - X)**d * P)) * Bt[d][n2 - 1 - s] for d in range(e + 1))
NS = s0 + n + n2
Ycoef = lambda t: [bp[j].subs(X, t) if j < s0 else 0 for j in range(NS)]
Ydcoef = lambda t: [bp[j].diff(X).subs(X, t) if j < s0 else 0 for j in range(NS)]
xStage = lambda i: 0 if i == 0 else s0 + i - 1
unit = lambda s, j: 1 if j == s else 0
Fcoef = lambda i: [unit(xStage(i), j) - Ydcoef(xs[i])[j] for j in range(NS)]
FC = [Fcoef(i) for i in range(n + 1)]
L = [expand(prod((X - xs[k]) / (xs[i] - xs[k]) for k in range(n + 1) if k != i)) for i in range(n + 1)]
Fpi = [expand(sum(L[i] * FC[i][j] for i in range(n + 1))) for j in range(NS)]
sStage = lambda s: s0 + n + s
G = []
for s in range(n2):
    yd = Ydcoef(X2(s))
    G.append([z2(s) * (unit(sStage(s), j) - yd[j] - Fpi[j].subs(X, X2(s))) for j in range(NS)])
Wc = [[ycol(polyJ(Fpi[j]), s) + sum(A2(s, s1) * G[s1][j] for s1 in range(s)) for j in range(NS)] for s in range(n2)]
secRow = [[Ycoef(X2(s))[j] + Wc[s][j] / z2(s) for j in range(NS)] for s in range(n2)]
tab = [[0] * NS for _ in range(NS)]
for i in range(NS):
    for j in range(NS):
        if i < s0: tab[i][j] = a0[i][j] if j < s0 else 0
        elif i < s0 + n: tab[i][j] = bp[j].subs(X, xs[i - s0 + 1]) if j < s0 else 0
        else: tab[i][j] = secRow[i - s0 - n][j]
for i in range(NS):
    for j in range(i, NS): assert tab[i][j] == 0, ('not explicit', i, j, tab[i][j])
wts = [Ycoef(1)[j] + ang(Fpi[j]) + sum(G[s][j] for s in range(n2)) for j in range(NS)]
# trees (non-planar, as sorted tuples of children)
from functools import lru_cache
@lru_cache(None)
def trees(m):
    if m == 1: return ((),)
    res = set()
    def rec(rem, minkey, acc):
        if rem == 0: res.add(tuple(sorted(acc))); return
        for k in range(1, rem + 1):
            for t in trees(k):
                if (k, t) >= minkey: rec(rem - k, (k, t), acc + [t])
    rec(m - 1, (0, ()), [])
    return tuple(sorted(res))
def order(t): return 1 + sum(order(u) for u in t)
def gamma(t): return order(t) * prod(gamma(u) for u in t) if t else 1
cvec = [sum(tab[i][:i]) for i in range(NS)]
@lru_cache(None)
def ew(t):
    v = [R(1)] * NS
    for u in t:
        eu = ew(u)
        Au = [sum(tab[i][j] * eu[j] for j in range(i)) for i in range(NS)]
        v = [v[i] * Au[i] for i in range(NS)]
    return tuple(v)
bad = []
for m in range(1, p + 2):
    for t in trees(m):
        val = sum(wts[i] * ew(t)[i] for i in range(NS))
        if val != R(1, gamma(t)): bad.append((m, t))
print(f"n={n} e={e} p={p} stages={NS}: first failing order =", min([b[0] for b in bad], default=None),
      "; failures at order <= p:", sum(1 for b in bad if b[0] <= p))
print("valid: xs distinct", len(set(xs)) == len(xs), "; xs != 1-c:", all(x != 1 - c for x in xs for c in cT),
      "; rho != 0:", all(r != 0 for r in rho), "; Bt rows ok, Wm rank", Wm.rank(), "of", n2)
