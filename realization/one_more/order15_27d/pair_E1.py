"""W in L ([O] Prop. 3: rank B(L, L') <= 3) for a pair (v0, v0') over F_p, with w = c_12 and w' in P^1 over the
algebraic closure of F_p: the 25 4x4 minors of G = B(L(v0,w), L(v0',w')) are interpolated exactly (degree <= 2 in each
chart variable) and msolve mod p decides the four charts.  L(v,w) = <Jv, (t-w)v, tJv, t(t-w)v, J^2 v> (chart i: z = 1/w).
usage: python3 pair_E1.py p v1..v5 u1..u5    -> 'EMPTY' if no (w, w') exists"""
import sys, itertools, subprocess
from math import factorial
p = int(sys.argv[1]); va = [int(a) % p for a in sys.argv[2:7]]; vb = [int(a) % p for a in sys.argv[7:12]]
inv = lambda a: pow(int(a) % p, p - 2, p)
BC = [[factorial(i) * factorial(j) * inv(factorial(i + j + 1)) % p for j in range(10)] for i in range(10)]
def J(P): return [0] + [P[k] * inv(k + 1) % p for k in range(len(P))]
def T(P): return [0] + list(P)
def add(P, Q, a=1, b=1):
    n = max(len(P), len(Q)); P = P + [0] * (n - len(P)); Q = Q + [0] * (n - len(Q))
    return [(a * x + b * y) % p for x, y in zip(P, Q)]
def Lbasis(v, z, chart):
    V0 = [0] + v; u1 = J(V0)
    u2 = add(T(V0), V0, 1, -z) if chart == 'f' else add(T(V0), V0, z, -1)
    return [u1, u2, T(u1), T(u2), J(u1)]
def B(P, Q): return sum(a * b * BC[i][j] for i, a in enumerate(P) if a for j, b in enumerate(Q) if b) % p
def det(M):
    M = [list(r) for r in M]; n = len(M); d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] % p), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % p; ic = inv(M[c][c])
        for r in range(c + 1, n):
            f = M[r][c] * ic % p
            if f: M[r] = [(x - f * y) % p for x, y in zip(M[r], M[c])]
    return d % p
def interp(xs, ys):
    n = len(xs); coef = [0] * n
    for i in range(n):
        num = [1]; den = 1
        for j in range(n):
            if j != i:
                num = [(a - xs[j] * b) % p for a, b in zip([0] + num, num + [0])]; den = den * (xs[i] - xs[j]) % p
        f = ys[i] * inv(den) % p
        coef = [(c + f * a) % p for c, a in zip(coef, num)]
    return coef
X = [1, 2, 3]
def mono(c, a, b): return '*'.join([str(c)] + (['z^%d' % a] if a else []) + (['zp^%d' % b] if b else []))
res = []
for cl, cr in itertools.product('fi', repeat=2):
    tab = {}
    for a in X:
        for b in X:
            G = [[B(f, g) for g in Lbasis(vb, b, cr)] for f in Lbasis(va, a, cl)]
            tab[a, b] = [det([[G[i][j] for j in C] for i in R]) for R in itertools.combinations(range(5), 4) for C in itertools.combinations(range(5), 4)]
    polys = []
    for m in range(25):
        rows = [interp(X, [tab[a, b][m] for b in X]) for a in X]
        P = {}
        for e2 in range(3):
            ca = interp(X, [rows[k][e2] for k in range(3)])
            for e1 in range(3):
                if ca[e1]: P[e1, e2] = ca[e1]
        if P: polys.append('+'.join(mono(c, a_, b_) for (a_, b_), c in P.items()))
    if not polys: res.append(False); continue
    fn = 'tmp/pe1_%d.ms' % p
    open(fn, 'w').write('z,zp\n%d\n' % p + ',\n'.join(polys) + '\n')
    pr = subprocess.run(['msolve', '-f', fn, '-g', '2', '-t', '1'], capture_output=True, text=True); out = pr.stdout.strip()
    assert pr.returncode == 0 and 'rror' not in out + pr.stderr and out.endswith(':'), out[-200:]
    res.append(out.endswith('[1]:'))
print('p', p, 'v0', va, "v0'", vb, 'W in L possible:', 'NO (EMPTY in all charts)' if all(res) else 'yes in some chart', res)
