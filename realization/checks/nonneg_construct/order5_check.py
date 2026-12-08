"""Section 3: the reduced system at order 5, in exact rational arithmetic. Derivation: CHECK.md.
(1) both rational methods: signs, 17 conditions, 20 conditions of order 6, and every reduced equation;
(2) own solution of the linear steps: from nodes c2..c6, row 4, a76 and a65 the rest of the tableau is computed and compared with the files;
(3) determinants of the linear steps (they must not vanish; this is an assumption of the parametrization);
(4) a nonconfluent method near the confluent one, written to nonconfluent.txt.
usage: python3 order5_check.py"""
from fractions import Fraction as F
from rk import BY, dens
def load(fn):
    s = 7; A = [[F(0)]*s for _ in range(s)]; b = [F(0)]*s
    for l in open(fn):
        w = l.split()
        if not w or l[0] == '#': continue
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = F(w[3])
        else: b[int(w[1])-1] = F(w[2])
    return A, b
def dot(x, y): return sum((p*q for p, q in zip(x, y)), F(0))
def mul(A, v): return [dot(r, v) for r in A]
def conditions(A, b, n):
    mem = {}
    def Phi(t):
        if t not in mem:
            f = [F(1)]*len(b)
            for u in t: f = [x*y for x, y in zip(f, mul(A, Phi(u)))]
            mem[t] = f
        return mem[t]
    return [dens(t)*dot(b, Phi(t)) - 1 for t in BY[n]]
psi = lambda t: t*(t*t - F(6, 5)*t + F(3, 10))
def solve(M, r):
    """square system, exact; returns solution and determinant"""
    n = len(M); M = [list(map(F, a)) + [F(v)] for a, v in zip(M, r)]; det = F(1); assert all(len(a) == n+1 for a in M)
    for j in range(n):
        p = next((k for k in range(j, n) if M[k][j] != 0), None)
        if p is None: return None, F(0)
        if p != j: M[j], M[p] = M[p], M[j]; det = -det
        det *= M[j][j]; M[j] = [v/M[j][j] for v in M[j]]
        for k in range(n):
            if k != j and M[k][j] != 0: f = M[k][j]; M[k] = [a - f*c for a, c in zip(M[k], M[j])]
    return [a[-1] for a in M], det
def reduced(A, b):
    c = [sum(r) for r in A]; d = [x - t*t/2 for x, t in zip(mul(A, c), c)]; e = [x - t**3/3 for x, t in zip(mul(A, [t*t for t in c]), c)]; g = mul(A, d)
    u = [sum((b[i]*A[i][j] for i in range(7)), F(0)) for j in range(7)]; k = 2; lam, mu = e[k]/psi(c[k]), g[k]/psi(c[k])
    R = [dot(b, [t**j for t in c]) - F(1, j+1) for j in range(5)] + [d[i] for i in (2, 4, 6)] + [e[i] - lam*psi(c[i]) for i in (2, 4, 6)] + [g[i] - mu*psi(c[i]) for i in (2, 4, 6)]
    R += [dot(u, [x*y for x, y in zip(c, d)]), dot(u, [x - lam*psi(t) for x, t in zip(e, c)]), dot(u, [x - mu*psi(t) for x, t in zip(g, c)]), dot(u, [t**3 for t in c]) - F(1, 20)]
    return R, lam, mu
def complete(c2, c3, c4, c5, c6, a42, a43, a76, a65):
    S, P = c3+c5, c3*c5; c7 = (F(1, 5) - S/4 + P/3)/(F(1, 4) - S/3 + P/2); nod = [F(0), c3, c5, c7]; dets = {'psi(c3)': psi(c3)}
    w, dets['quadrature'] = solve([[t**j for t in nod] for j in range(4)], [F(1, j+1) for j in range(4)])
    b = [w[0], 0, w[1], 0, w[2], 0, w[3]]; b = list(map(F, b)); c = [F(0), c2, c3, c4, c5, c6, c7]; A = [[F(0)]*7 for _ in range(7)]
    A[2][1] = c3*c3/(2*c2); A[3][1], A[3][2] = a42, a43
    d = [F(0)]*7; e = [F(0)]*7; g = [F(0)]*7; c_2 = [t*t for t in c]
    def upd(i): d[i] = dot(A[i], c) - c[i]**2/2; e[i] = dot(A[i], c_2) - c[i]**3/3; g[i] = dot(A[i], d)
    for i in (1, 2, 3): upd(i)
    lam, mu = e[2]/psi(c3), g[2]/psi(c3)
    col = lambda J: [[c[j] for j in J], [c_2[j] for j in J], [d[j] for j in J]]
    r, dets['row 5'] = solve(col([1, 2, 3]), [c5**2/2, c5**3/3 + lam*psi(c5), mu*psi(c5)]); A[4][1:4] = r; upd(4); assert d[4] == 0
    # row 7: unknowns a72..a75, D, E, H = a76 (d6, e6, g6); a76 given
    ph = lambda v: (b[2]*dot(A[2], v) + b[4]*dot(A[4], v))/b[6]; J = [1, 2, 3, 4]
    cd = [x*y for x, y in zip(c, d)]; es = [x - lam*psi(t) for x, t in zip(e, c)]; gs = [x - mu*psi(t) for x, t in zip(g, c)]; cc = [t**3 for t in c]
    M = [[c[j] for j in J] + [0, 0, 0], [c_2[j] for j in J] + [0, 0, 0], [d[j] for j in J] + [1, 0, 0], [cd[j] for j in J] + [c6, 0, 0],
         [es[j] for j in J] + [0, 1, 0], [gs[j] for j in J] + [0, 0, 1], [cc[j] for j in J] + [0, 0, 0]]
    for v in (cd, es, gs, cc): v[5] = F(0)      # stage 6 enters through D, E, H below
    R = [c7**2/2 - a76*c6, c7**3/3 + lam*psi(c7) - a76*c6**2, mu*psi(c7), -ph(cd), -ph(es) + a76*lam*psi(c6), -ph(gs) + a76*mu*psi(c6), F(1, 20)/b[6] - ph(cc) - a76*c6**3]
    x, dets['row 7'] = solve(M, R); A[6][1:5] = x[:4]; A[6][5] = a76; d6, e6, g6 = (v/a76 for v in x[4:])
    r, dets['row 6'] = solve(col([1, 2, 3]), [d6 + c6**2/2 - a65*c5, e6 + c6**3/3 - a65*c5**2, g6 - a65*d[4]]); A[5][1:4] = r; A[5][4] = a65
    for i in range(1, 7): A[i][0] = c[i] - sum(A[i][1:])
    return A, b, dets
if __name__ == "__main__":
    M = '../../nonneg/construct/methods/'
    for fn in ('s7_p5_rational.txt', 's7_p5_positive_rational.txt'):
        A, b = load(M + fn); c = [sum(r) for r in A]; assert min(min(r) for r in A + [b]) >= 0
        bad = [sum(v != 0 for v in conditions(A, b, n)) for n in range(1, 7)]; R, lam, mu = reduced(A, b)
        print(fn, 'nodes', [str(t) for t in c], 'violated conditions per order', bad, 'reduced equations all zero:', not any(R), 'lambda', lam, 'mu', mu, 'min a_ij', min(A[i][j] for i in range(7) for j in range(i)))
        assert not any(bad[:5]) and bad[5] == 20 and not any(R)
        B, bb, dets = complete(c[1], c[2], c[3], c[4], c[5], A[3][1], A[3][2], A[6][5], A[5][4]); assert B == A and bb == b
        print('   own completion gives the same tableau; determinants', {k: str(v) if len(str(v)) < 30 else float(v) for k, v in dets.items()}); assert all(dets.values())
    A, b = load(M + 's7_p5_positive_rational.txt'); c = [sum(r) for r in A]
    B, bb, dets = complete(c[1] - F(1, 100), c[2], c[3], c[4], c[5], A[3][1], A[3][2], A[6][5], A[5][4]); cc = [sum(r) for r in B]
    bad = [sum(v != 0 for v in conditions(B, bb, n)) for n in range(1, 7)]; mn = min(B[i][j] for i in range(7) for j in range(i))
    print('nonconfluent variant: nodes', [str(t) for t in cc], 'violated conditions', bad, 'min a_ij', float(mn)); assert not any(bad[:5]) and mn > 0 and min(bb) >= 0 and len(set(cc)) == 7
    with open('nonconfluent.txt', 'w') as f:
        f.write('# 7 stages, order 5, b >= 0, a_ij > 0, distinct nodes (order5_check.py)\n')
        for i in range(7):
            for j in range(i): f.write(f'a {i+1} {j+1} {B[i][j]}\n')
        for i in range(7): f.write(f'b {i+1} {bb[i]}\n')
