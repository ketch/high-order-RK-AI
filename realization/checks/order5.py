"""Independent recomputation for realization/order_five/NOTE.md (written without reading check_order_five.py).
Run: python3 order5.py"""
import sympy as sp
from itertools import product, combinations
R = sp.Rational; t = sp.symbols('t')


def exact(w):
    """integral over [0,1] of the word acting on 1; w is read left to right as a matrix product"""
    k, l = 0, R(1)
    for x in reversed(w): k += 1; l = l / k if x == 'A' else l
    return l / (k + 1)
def words(p): return [''.join(w) for n in range(p) for w in product('AC', repeat=n)]
def vecs(A, C, one, nmax):
    V = {'': one}; lev = ['']
    for n in range(nmax):
        new = []
        for w in lev:
            for x, M in (('A', A), ('C', C)): V[x + w] = (M * V[w]).applyfunc(sp.expand); new.append(x + w)
        lev = new
    return V
def model(p):
    A = sp.zeros(p); b = sp.zeros(1, p)
    for k in range(p):
        b[k] = R(1, k + 1)
        if k + 1 < p: A[k + 1, k] = R(1, k + 1)
    return A, b, sp.Matrix([1] + [0] * (p - 1))


print('--- A. normal form at s = p: all conditions, p = 3..7')
Csol = {}
for p in range(3, 8):
    A, b, one = model(p)
    d = sp.symbols(f'c2:{p+1}'); C = sp.zeros(p); C[1, 0] = 1; off = []
    for j in range(1, p):
        C[j, j] = d[j - 1]
        for i in range(j + 1, p): x = sp.Symbol(f'C{i+1}{j+1}'); C[i, j] = x; off.append(x)
    lin = [(b * A ** i * C * A ** j * one)[0] - exact('A' * i + 'C' + 'A' * j) for j in range(1, p - 1) for i in range(p - 1 - j)]
    S = sp.solve(lin, off, dict=True); assert len(S) == 1 and set(S[0]) == set(off)     # unique: C is determined by its nodes
    C = C.subs(S[0]).applyfunc(sp.factor); Csol[p] = (A, b, one, C, d)
    V = vecs(A, C, one, p - 1); res = {sp.expand((b * V[w])[0] - exact(w)) for w in words(p)} - {0}
    claim = [d[i - 2] * (d[j - 2] - 1) for i in range(2, p + 1) for j in range(i + 2, p + 1)]
    if claim:
        G = sp.groebner(claim, *d, order='grevlex', domain='QQ'); assert all(G.contains(r) for r in res)
        H = sp.groebner(list(res), *d, order='grevlex', domain='QQ'); assert all(H.contains(g) for g in claim)
    else: assert not res
    print(f'p={p}: C unique given nodes; ideal of the remaining conditions = <c_i(c_j-1), i>=2, j>=i+2>, {len(claim)} generators, {len(res)} nonzero residuals')
A, b, one, C, (c2, c3, c4, c5) = Csol[5]
note = sp.Matrix([[0, 0, 0, 0, 0], [1, c2, 0, 0, 0], [0, 1 - R(5, 2) * c2, c3, 0, 0], [0, R(5, 6) * c2, 1 - R(5, 3) * c3, c4, 0], [0, R(5, 8) * c2, R(5, 12) * c3, 1 - R(5, 4) * c4, c5]])
assert (C - note).applyfunc(sp.expand) == sp.zeros(5); print('matrix C of the note: confirmed')

print('--- B. dimension counts and Jordan types')
def counts(C):
    Y = sp.eye(5) - C; c = A * one; E = sp.Matrix.hstack(one, c, C * c, A * c); z = A * c - C * c / 2
    h1 = b * A - b * Y; h2 = 2 * b * Y * A - b * Y * Y; V = sp.Matrix.vstack(h1, h1 * A, h1 * Y, h2); e5 = sp.Matrix([0, 0, 0, 0, 1])
    assert (V * E).applyfunc(sp.expand) == sp.zeros(4, 4)
    ex = int((V * e5).applyfunc(sp.expand) == sp.zeros(4, 1) and sp.Matrix.hstack(E, e5).rank() > E.rank())
    return any(z), E.rank(), V.rank(), ex, any(h1)
def jordan(C):
    """dict node -> list of block sizes, from ranks of powers (rational nodes)"""
    out = {}
    for lam in set(C[i, i] for i in range(5)):
        N = C - lam * sp.eye(5); r = [5] + [(N ** k).rank() for k in range(1, 7)]
        out[lam] = sorted([k for k in range(1, 6) for _ in range(r[k - 1] - 2 * r[k] + r[k + 1])], reverse=True)
    return out
def at(n): return C.subs(dict(zip((c2, c3, c4, c5), map(sp.nsimplify, n))))
for nm, n in (('I', (0, 0, R(2, 7), R(3, 11))), ('II', (0, R(2, 7), R(3, 11), 1)), ('III', (R(2, 7), R(3, 11), 1, 1)), ('K[t]/t^5', (0, 0, 0, 0))):
    print(nm, 'z!=0, dimE2, dimV1, [e5], h1!=0:', counts(at(n)), 'Jordan', {str(k): v for k, v in jordan(at(n)).items()})

print('--- C. all points with exactly one Jordan block of size 2 and C otherwise diagonalizable')
# defect = 5 - sum over distinct nodes of dim ker(C-node); single 2-block <=> defect 1.
def strata(pl, names):
    """split the plane by coincidences of nodes; on each stratum list where the defect is 1"""
    x, y = sp.symbols('x y'); out = []
    nodes = [sp.Integer(0)] + [sp.sympify(v) for v in pl(x, y)]
    special = sorted({v for v in nodes if v.is_number})
    lines = []
    for v in special: lines += [(x, v), (y, v)]
    lines.append((y, x))
    def defect_info(sub, par):
        nn = [sp.sympify(v).subs(sub) for v in nodes]; M = C.subs(dict(zip((c2, c3, c4, c5), nn[1:])), simultaneous=True)
        dist = []
        for v in nn:
            if v not in dist: dist.append(v)
        return nn, M, dist
    # open stratum
    nn, M, dist = defect_info({}, (x, y)); nullities = [5 - (M - v * sp.eye(5)).rank() for v in dist]
    out.append(('open stratum', nn, 5 - sum(nullities)))
    pts = set()
    for a, v in lines:
        sub = {a: v}; par = y if a == x else x; nn, M, dist = defect_info(sub, par)
        if a == y and v == x: par = x
        # values of par where the generic rank of some M - node drops, or nodes coincide further
        crit = set()
        for i in range(len(dist)):
            for j in range(i): crit |= set(sp.solve(dist[i] - dist[j], par))
        gen = 0
        for lam in dist:
            N = M - lam * sp.eye(5); r = N.rank(); gen += 5 - r
            g = 0
            for I in combinations(range(5), r):
                for J in combinations(range(5), r): g = sp.gcd(g, sp.factor(N.extract(list(I), list(J)).det()))
            if sp.sympify(g).has(par): crit |= set(sp.roots(sp.Poly(g, par)))
        out.append((f'line {a}={v}', nn, 5 - gen))
        for q in crit: pts.add(tuple(sp.simplify(sp.sympify(n).subs(par, q)) for n in nn))
    for q in sorted(pts, key=str):
        M = C.subs(dict(zip((c2, c3, c4, c5), q[1:]))); D = set(q); out.append(('point', q, 5 - sum(5 - (M - v * sp.eye(5)).rank() for v in D)))
    return out
single = set()
for nm, pl in (('I', lambda x, y: (0, 0, x, y)), ('II', lambda x, y: (0, x, y, 1)), ('III', lambda x, y: (x, y, 1, 1))):
    for kind, n, df in strata(pl, nm):
        assert df >= 1
        if df == 1:
            print(f'plane {nm}: {kind}: nodes {n}')
            if kind == 'point': single.add(tuple(n))
        elif kind != 'point': print(f'   (plane {nm}: {kind}: nodes {n}: generic defect {df})')
exp = {(0, 0, 1, R(3, 5), 1), (0, 0, R(3, 5), 0, 1), (0, 0, R(3, 5), R(3, 5), 1), (0, 1, R(2, 5), 1, 1), (0, R(2, 5), 0, 1, 1), (0, R(2, 5), R(2, 5), 1, 1)}
print('exceptional points equal to the note\'s six:', {tuple(map(sp.nsimplify, q)) for q in single} == exp, sorted(single, key=str))
for q in sorted(exp, key=str): print('  ', q, {str(k): v for k, v in jordan(at(q[1:])).items()})

print('--- D. the 17th tree b(Ac . Ac) = 1/20, product of the algebra K[C] with unit 1')
def square_residual(M):
    Kry = sp.Matrix.hstack(*[M ** k * one for k in range(5)]); dt = sp.factor(Kry.det())
    u = A * A * one; co = Kry.LUsolve(u); pC = sum((co[k] * M ** k for k in range(5)), sp.zeros(5)); return dt, sp.factor((b * pC * u)[0] - R(1, 20))
x, y = sp.symbols('x y')
for nm, n in (('I', (0, 0, x, y)), ('II', (0, x, y, 1)), ('III', (x, y, 1, 1))):
    dt, rs = square_residual(C.subs(dict(zip((c2, c3, c4, c5), n)), simultaneous=True)); print(nm, 'Krylov determinant:', dt, '| residual:', rs)
for q in ((R(1, 4), R(1, 2), 1, 1), (R(1, 4), R(2, 5), 1, 1)): print('  at', q, square_residual(at(q)))

print('--- E. lines T1-T5, Z2-Z4, Butcher 2009 for a general lower triangular C, s = 5')
a = sp.Matrix(5, 5, lambda i, j: sp.Symbol(f'a{i+1}{j+1}') if j < i else 0); B = sp.Matrix(1, 5, lambda i, j: sp.Symbol(f'b{j+1}')); u1 = sp.ones(5, 1); cc = a * u1
Cg = sp.Matrix(5, 5, lambda i, j: sp.Symbol(f'C{i+1}{j+1}') if 0 < j <= i else 0)
for i in range(1, 5): Cg[i, 0] = cc[i] - sum(Cg[i, j] for j in range(1, 5))
Y = sp.eye(5) - Cg; ex = lambda e: sp.expand(e); s_ = lambda n: sp.Symbol(n)
z = (a * cc - Cg * cc / 2).applyfunc(ex); assert z[0] == 0 and ex(z[1] + s_('C22') * cc[1] / 2) == 0
g = (B * a * a - B * a * Y / 2).applyfunc(ex); assert g[4] == 0 and ex(g[3] + B[4] * a[4, 3] * (1 - s_('C44')) / 2) == 0
assert (B * a)[4] == 0 and (B * a * Cg).applyfunc(ex)[4] == 0
g2 = ((B * a - B * Y) * (Cg - s_('C55') * sp.eye(5))).applyfunc(ex); assert g2[4] == 0 and ex(g2[3].subs(s_('C44'), 1) - B[4] * a[4, 3] * (1 - s_('C55'))) == 0
A2c = a * a * cc; t5 = ex((B * Y * A2c)[0].subs({s_('C44'): 1, s_('C55'): 1}) + B[4] * s_('C54') * A2c[3]); assert t5 == 0
z4 = ex((B * (Cg - sp.eye(5)) * a ** 3 * u1)[0].subs({s_('C44'): 1, s_('C55'): 1}) - B[4] * s_('C54') * (a ** 3 * u1)[3]); assert z4 == 0
F = lambda ker, f: sp.integrate(sp.expand(ker * f), (t, 0, 1)); J = lambda f: sp.integrate(sp.expand(f), (t, 0, t))
rows = [lambda f: F(1, J(f)), lambda f: F(1, J(t * f)), lambda f: F(1, J(J(f)) - J((1 - t) * f) / 2)]; cols = [t, t * t, J(t) - t * t / 2]
print('T1 exact product:', sp.Matrix(3, 3, lambda i, j: rows[i](cols[j])).tolist())
rows4 = rows[:2] + [lambda f: F(1, J((t - s_('C55')) * f) - (1 - t) * (t - s_('C55')) * f)]; print('T4 exact product:', sp.Matrix(3, 3, lambda i, j: sp.expand(rows4[i](cols[j]))).tolist())
C2, C4, C5 = s_('C22'), s_('C44'), s_('C55')
r09 = [B * a * a, B * (Cg - C5 * sp.eye(5)) * a, B * (Cg - C5 * sp.eye(5)) * (Cg - C4 * sp.eye(5))]; k09 = [a * cc, (Cg - C2 * sp.eye(5)) * cc]
assert all(ex(q[3]) == 0 == ex(q[4]) for q in r09) and all(ex(q[0]) == 0 == ex(q[1]) for q in k09)
f09 = [lambda f: F(1, J(J(f))), lambda f: F(1, (t - C5) * J(f)), lambda f: F(1, (t - C5) * (t - C4) * f)]; kk = [J(t), t * (t - C2)]
M = sp.Matrix(3, 2, lambda i, j: f09[i](kk[j])); mins = [sp.factor(M.extract(I, [0, 1]).det()) for I in ([0, 1], [0, 2], [1, 2])]; print('Butcher 2009 minors:', mins)
print('   ideal:', sp.groebner(mins, C2, C4, C5, domain='QQ').exprs)
print('exact b Y A^2 c =', F(1, (1 - t) * J(J(t))))

print('--- F. Zhang limit tableau, Fehlberg m=2 (HNW I Table 13.1), sharpness at (5,6)')
def check_alg(A, b, C, one, p=5):
    V = vecs(A, C, one, p - 1); return all((b * V[w])[0] == exact(w) for w in words(p)) and A * one == C * one
AZ = sp.Matrix([[0] * 5, [1, 0, 0, 0, 0], [R(9, 20), R(81, 800), 0, 0, 0], [R(11, 45), R(1, 50), R(16, 45), 0, 0], [R(193, 243), R(7, 54), -R(400, 243), R(50, 27), 0]])
bZ = sp.Matrix([[R(8, 27), R(1, 36), 0, R(125, 216), R(1, 8)]]); oZ = sp.Matrix([1, 0, 1, 1, 1]); CZ = sp.diag(sp.Matrix([[0, 0], [1, 0]]), R(9, 20), R(3, 5), 1)
print('limit tableau satisfies the 16 caterpillar conditions:', check_alg(AZ, bZ, CZ, oZ), '; b(Ac.Ac) with the jet product:', end=' ')
u = AZ * AZ * oZ; sq = sp.Matrix([u[0] ** 2, 2 * u[0] * u[1], u[2] ** 2, u[3] ** 2, u[4] ** 2]); print((bZ * sq)[0])
def E2V1(A, b):
    s = A.shape[0]; one = sp.ones(s, 1); c = A * one; C = sp.diag(*c); Y = sp.eye(s) - C; assert check_alg(A, b, C, one)
    E = sp.Matrix.hstack(one, c, C * c, A * c); h1 = b * A - b * Y; V = sp.Matrix.vstack(h1, h1 * A, h1 * Y, 2 * b * Y * A - b * Y * Y)
    es = sp.zeros(s, 1); es[s - 1] = 1; return c[s - 1], 'E2', E.rank(), 'V1', V.rank(), 'h1=0', not any(h1), 'e_s in E2', sp.Matrix.hstack(E, es).rank() == E.rank()
L = lambda rows: sp.Matrix(len(rows), len(rows), lambda i, j: rows[i][j] if j < len(rows[i]) else 0)
KN = L([[], [R(1, 3)], [R(4, 25), R(6, 25)], [R(1, 4), -3, R(15, 4)], [R(2, 27), R(10, 9), -R(50, 81), R(8, 81)], [R(2, 25), R(12, 25), R(2, 15), R(8, 75), 0]])
print('Kutta-Nystrom', E2V1(KN, sp.Matrix([[R(23, 192), 0, R(125, 192), 0, -R(27, 64), R(125, 192)]])))
DP = L([[], [R(1, 5)], [R(3, 40), R(9, 40)], [R(44, 45), -R(56, 15), R(32, 9)], [R(19372, 6561), -R(25360, 2187), R(64448, 6561), -R(212, 729)], [R(9017, 3168), -R(355, 33), R(46732, 5247), R(49, 176), -R(5103, 18656)]])
print('Dormand-Prince', E2V1(DP, sp.Matrix([[R(35, 384), 0, R(500, 1113), R(125, 192), -R(2187, 6784), R(11, 84)]])))

print('--- G. p = 6, 7: rank of the nilpotent part of C at nodes 0^h, x, y, 1^k')
for p in (6, 7):
    Cc, dd = Csol[p][3], Csol[p][4]
    for h in range(1, p - 2):
        k = p - 2 - h; n = [0] * h + [R(2, 7), R(3, 11)] + [1] * k; M = Cc.subs(dict(zip(dd, n[1:])))
        print(p, n, 'defect', p - sum(p - (M - v * sp.eye(p)).rank() for v in set(n)))

print('--- H. Fehlberg (HNW I, (13.15)-(13.16), Table 13.1) as a five-dimensional algebra tableau, m = 2')
# Coordinates: value at 0, derivative at 0, values at the nodes 1, theta, 1.  Subtracting the Taylor polynomial of degree m=2 of y
# means that a stage at x integrates v(0) + v'(0) t exactly and applies a_ij to v_j - v(0) - x_j v'(0).
th = R(3, 5); m = 2; nd = [1, th, 1]
a21s = sp.Symbol('a21')
for lab, a21 in (('theta^m/(m+3)', th ** m / (m + 3)), ('theta*m/(m+3)', th * m / (m + 3))):
    aa = sp.Matrix([[0, 0, 0], [a21, 0, 0], [-R(1, m + 1), 2 / ((m + 1) * th ** m), 0]]); bb = [0, (m + 3) / (2 * (m + 1) * (m + 2) * th ** m), R(1, 2 * (m + 2))]
    def line(x, w): return [x - sum(w), R(1, 2) * x ** 2 - sum(q * n for q, n in zip(w, nd))] + list(w)
    AF = sp.Matrix([[0] * 5, [1, 0, 0, 0, 0]] + [line(sp.Integer(1) * nd[i], list(aa[i, :])) for i in range(3)]); bF = sp.Matrix([line(sp.Integer(1), bb)])
    CF = sp.diag(sp.Matrix([[0, 0], [1, 0]]), 1, th, 1); oF = sp.Matrix([1, 0, 1, 1, 1])
    good = check_alg(AF, bF, CF, oF); u = AF * AF * oF; sq = (bF * sp.Matrix([u[0] ** 2, 2 * u[0] * u[1], u[2] ** 2, u[3] ** 2, u[4] ** 2]))[0]
    print(f'a21 = {lab}: 16 caterpillar conditions {good}, b(Ac.Ac) = {sq}')
    if good:
        T = sp.Matrix.hstack(*[sp.factorial(k) * AF ** k * oF for k in range(5)]); assert all(T[i, j] == 0 for i in range(5) for j in range(i + 1, 5))
        print('   lower triangular change of basis to the normal form; C there equals C(0,0,1,3/5,1):', T.inv() * CF * T == at((0, 1, R(3, 5), 1)), '; A, b:', T.inv() * AF * T == A, bF * T == b)
# 1 is not a cyclic vector of C here (node 1 is repeated with two eigenvectors)
print('   Krylov rank of 1:', sp.Matrix.hstack(*[CF ** k * oF for k in range(5)]).rank())
