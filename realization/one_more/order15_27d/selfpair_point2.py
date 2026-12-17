"""Self pair of type A with a = 0 at ONE point v0 over F_p; unknowns w = c_12 (left end), w' (right end), each in P^1.
Same conditions as selfpair_point.py, computed by evaluation and interpolation over F_p (exact: degree bounds below):
 E1  rank G <= 3, G = B(L(v0,w), L(v0,w')): 4x4 minors, degree <= 2 in z and in z'          ([O] Prop. 3)
 E2  rank <W, tW, JW> <= 5, W = ann_B(L(v0,w')): 6x6 minors, degree <= 12 in z'             ([O2] Prop. 2 (a), left end... see NOTES)
 E3  the same for W' = ann_B(L(v0,w)), degree <= 12 in z
Kernel vectors of ann_B are the signed 5x5 minors (polynomial in the chart variable, degree <= 2).
Charts: f: z = w (u2 = (t-z) v0); i: z = 1/w (u2 = (z t - 1) v0).  msolve mod p on the combinations of E1, E2, E3.
usage: python3 selfpair_point2.py p v1 v2 v3 v4 v5"""
import sys, itertools, subprocess, os
from math import factorial
p = int(sys.argv[1]); v0 = [int(a) % p for a in sys.argv[2:7]]
NK = int(os.environ.get('NK', '7'))
inv = lambda a: pow(int(a) % p, p - 2, p)
BC = [[factorial(i) * factorial(j) * inv(factorial(i + j + 1)) % p for j in range(10)] for i in range(10)]
def J(P): return [0] + [P[k] * inv(k + 1) % p for k in range(len(P))]
def T(P): return [0] + list(P)
def add(P, Q, a=1, b=1):
    n = max(len(P), len(Q)); P = P + [0] * (n - len(P)); Q = Q + [0] * (n - len(Q))
    return [(a * x + b * y) % p for x, y in zip(P, Q)]
V0 = [0] + v0                                   # coefficients t^0..t^5
def Lbasis(z, chart):
    u1 = J(V0)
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
def ann(L):
    M = [[B([0] * (i + 1) + [1], L[j]) for i in range(7)] for j in range(5)]
    out = []
    for S in itertools.combinations(range(7), 6):
        k = [0] * 8
        for a, col in enumerate(S):
            k[col + 1] = (-1) ** a * det([[M[r][c] for c in S if c != col] for r in range(5)]) % p
        out.append(k)
    return out
def rank_minors(H):
    vals = []
    for h1, h2 in itertools.combinations(H[:NK], 2):
        rows = [(h + [0] * 9)[1:9] for h in (h1, T(h1), J(h1), h2, T(h2), J(h2))]
        for C in itertools.combinations(range(8), 6):
            vals.append(det([[r[c] for c in C] for r in rows]))
    return vals
def interp(xs, ys):          # Lagrange over F_p -> coefficients
    n = len(xs); coef = [0] * n
    for i in range(n):
        num = [1]; den = 1
        for j in range(n):
            if j != i:
                num = [(a - xs[j] * b) % p for a, b in zip([0] + num, num + [0])]; den = den * (xs[i] - xs[j]) % p
        f = ys[i] * inv(den) % p
        coef = [(c + f * a) % p for c, a in zip(coef, num)]
    return coef
assert p > 30
X1 = list(range(1, 4)); X12 = list(range(1, 15))
def E1(cl, cr):
    tab = {}
    for a in X1:
        for b in X1:
            G = [[B(f, g) for g in Lbasis(b, cr)] for f in Lbasis(a, cl)]
            tab[a, b] = [det([[G[i][j] for j in C] for i in R]) for R in itertools.combinations(range(5), 4) for C in itertools.combinations(range(5), 4)]
    polys = []
    for m in range(25):
        rows = [interp(X1, [tab[a, b][m] for b in X1]) for a in X1]          # in z' for each a
        P = {}
        for e2 in range(3):
            ca = interp(X1, [rows[k][e2] for k in range(3)])
            for e1 in range(3):
                if ca[e1]: P[e1, e2] = ca[e1]
        if P: polys.append(P)
    return polys
def Erank(chart, var):
    tab = [rank_minors(ann(Lbasis(a, chart))) for a in X12]
    polys = []
    for m in range(len(tab[0])):
        c = interp(X12, [tab[k][m] for k in range(len(X12))])
        P = {(e, 0) if var == 'z' else (0, e): x for e, x in enumerate(c) if x}
        if P: polys.append(P)
    return polys
def mono(c, a, b): return '*'.join([str(c)] + (['z^%d' % a] if a else []) + (['zp^%d' % b] if b else []))
def tostr(P): return '+'.join(mono(c, a, b) for (a, b), c in P.items())
E2c = {c: Erank(c, 'zp') for c in 'fi'}      # left-end condition, from the right L'(w')
E3c = {c: Erank(c, 'z') for c in 'fi'}
summary = {}
for cl, cr in itertools.product('fi', repeat=2):
    e1 = E1(cl, cr); e2 = E2c[cr]; e3 = E3c[cl]
    for name, pol in (('E1', e1), ('E2', e2), ('E3', e3), ('E1+E2', e1 + e2), ('E1+E3', e1 + e3), ('E2+E3', e2 + e3), ('E1+E2+E3', e1 + e2 + e3)):
        if not pol: r = 'no condition (all vanish)'
        else:
            fn = 'tmp/pt2_%d_%s_%s_%s.ms' % (p, '_'.join(map(str, v0)), cl + cr, name)
            open(fn, 'w').write('z,zp\n%d\n' % p + ',\n'.join(tostr(P) for P in pol) + '\n')
            pr = subprocess.run(['msolve', '-f', fn, '-g', '2', '-t', '1'], capture_output=True, text=True); out = pr.stdout.strip()
            assert pr.returncode == 0 and 'rror' not in pr.stdout + pr.stderr and out.endswith(':'), (fn, pr.stdout[-300:], pr.stderr[-300:])
            if out.endswith('[1]:'): r = 'EMPTY'
            else:
                body = out.split('#---')[-1].strip().replace('\n', ' ')
                r = 'NOT EMPTY ' + body[:300]
        summary[cl + cr, name] = r
        print(cl + cr, name, '(%d polys)' % len(pol), r, flush=True)
for name in ('E1', 'E1+E2', 'E1+E3', 'E1+E2+E3'):
    print('p', p, 'v0', v0, name, 'empty in all charts:', all(summary[c, name] == 'EMPTY' for c in ('ff', 'fi', 'if', 'ii')))
