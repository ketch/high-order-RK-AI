"""POSITIVE CONTROL for padic3.py on the branch v8 = 1/2 (system E2, E3, F4, F5 in v6, v9, a, v10), where the
v6-polynomial has the factor h12 (degree 12, coefficients below 10^14).  Otherwise like padic3.py:
Like padic2.py, but in the Galois ring GR(p^K, n) = (Z/p^K)[T]/(G), G a monic lift of an irreducible factor g of
degree n <= NMAX of the eliminating polynomial: lifts the genuine middle solutions (generic branch) attached to every
such factor, collects the factors over Z_p of the v6-polynomial (the characteristic polynomial of v6 over the
unramified extension, reduced to its distinct part), and tests every product of up to 4 of them of degree <= 9 for
small rational coefficients (a factor over Q of small height).
python3 padic3.py PRIME OUT_FILE NSTEPS NMAX"""
import sys, itertools
from fractions import Fraction as Fr
import flint
from padic import intpoly, dterms, ratrec
import half_flint as HF
import msparse, exact_halves as H, fields
from point1 import left_x, full_point
p, OUT, NSTEPS, NMAX = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
def system_half():
    B = HF.build()
    E2, _ = HF.strip(B['E2'], [2])
    while all(int(m[2]) > 0 for m in E2.monoms()): E2 = E2/HF.a
    E3, _ = HF.strip(B['E3'], [3])
    cs = B['f5'][1:]; g = cs[0]
    for c in cs[1:]: g = g.gcd(c)
    cs = [c/g for c in cs]
    from math import factorial
    fc = [HF.zero]+[cs[k-1]*HF.a**(5-k) for k in range(1, 6)]
    JFc = [HF.zero]+[fc[k]*flint.fmpq(1, k+1) for k in range(len(fc))]
    beta = lambda i, j: flint.fmpq(factorial(i)*factorial(j), factorial(i+j+1))
    def pr(gc, coeffs):
        r = HF.zero
        for i, gi in enumerate(gc):
            for j, fj in enumerate(coeffs): r = r+gi*fj*beta(i, j)
        return r
    lam = [pr([HF.zero]*k+[HF.one], JFc) for k in range(6)]
    return [E2, E3, 9*lam[2]*lam[4]-8*lam[3]**2, 27*lam[2]**2*lam[5]-20*lam[3]**3]
S = system_half(); ST = [intpoly(e) for e in S]
ST = [[(mon[:4], c) for mon, c in t] for t in ST]          # variables v6, v9, a, v10 (d unused)
DT = [[dterms(t, i) for i in range(4)] for t in ST]
P = msparse.parse(OUT); assert P['p'] == p
e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
def pmulmod(f, g, G, m):
    """product of coefficient lists f, g modulo the monic G and m"""
    n = len(G)-1; r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        if a:
            for j, b in enumerate(g): r[i+j] += a*b
    for k in range(len(r)-1, n-1, -1):
        c = r[k] % m
        if c:
            for j in range(n+1): r[k-n+j] -= c*G[j]
    return [x % m for x in r[:n]]+[0]*max(0, n-len(r))
class Ring:
    def __init__(s, G, m): s.G, s.m, s.n = G, m, len(G)-1
def solve(J, f, R, inv_p):
    n = len(f); A = [row[:]+[f[i]] for i, row in enumerate(J)]
    for c in range(n):
        k = next(i for i in range(c, n) if inv_p(A[i][c]) is not None); A[c], A[k] = A[k], A[c]
        iv = lift_inv(A[c][c], inv_p(A[c][c]), R)
        A[c] = [pmulmod(v, iv, R.G, R.m) for v in A[c]]
        for i in range(n):
            if i != c and any(A[i][c]):
                fct = A[i][c]; A[i] = [[(x-y) % R.m for x, y in zip(u, pmulmod(fct, v, R.G, R.m))] for u, v in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]
def lift_inv(x, u, R):
    """Newton lift of an inverse u mod p of x to mod R.m"""
    mm = p
    while mm < R.m:
        mm = min(mm*mm, R.m)
        t = pmulmod(x, u, R.G, R.m); t = [(-c) % R.m for c in t]; t[0] = (t[0]+2) % R.m
        u = pmulmod(u, t, R.G, R.m)
    return u
def ev_fast(terms, x, R):
    pw = [[[1]+[0]*(R.n-1)] for _ in x]; r = [0]*R.n
    for mon, c in terms:
        t = [c % R.m]+[0]*(R.n-1)
        for i, k in enumerate(mon):
            while len(pw[i]) <= k: pw[i].append(pmulmod(pw[i][-1], x[i], R.G, R.m))
            if k: t = pmulmod(t, pw[i][k], R.G, R.m)
        r = [(a+b) % R.m for a, b in zip(r, t)]
    return r
H.set_field(fields.fq_conv)
facs = []                         # factors over Z_p (mod p^K) of the v6-polynomial, as coefficient lists
for g, mult in e.factor()[1]:
    if g.degree() > NMAX: continue
    fields.FQ.m = g; T = fields.FQ(flint.nmod_poly([0, 1], p)); dv = fields.FQ(den); vals = {}
    for k, v in enumerate(P['vars'][:-1]): vals[v] = -fields.FQ(flint.nmod_poly(P['params'][k], p))/dv
    r = T
    for c, v in zip(P['lin'][:-1], P['vars'][:-1]): r = r-vals[v]*c
    vals[P['vars'][-1]] = r/P['lin'][-1]

    n = g.degree(); gc = [int(c) for c in g.coeffs()]; lc = gc[-1]; il = pow(lc, -1, p)
    G = [c*il % p for c in gc]                               # monic lift (integers < p)
    m = p**(2**NSTEPS); R = Ring(G, m)
    def tolist(x): co = [int(c) for c in x.v.coeffs()]; return co+[0]*(n-len(co))
    x = [tolist(vals[k]) for k in ('v6', 'v9', 'a', 'v10')]
    def inv_p(a):
        y = fields.FQ(flint.nmod_poly([c % p for c in a], p))
        if y == 0: return None
        return tolist(1/y)
    Rp = Ring(G, p)
    assert all(not any(ev_fast(t, x, Rp)) for t in ST)
    mm = p
    for _ in range(NSTEPS):
        mm = mm*mm; Rk = Ring(G, mm)
        f = [ev_fast(t, x, Rk) for t in ST]; J = [[ev_fast(dt, x, Rk) for dt in row] for row in DT]
        dx = solve(J, f, Rk, inv_p); x = [[(a-b) % mm for a, b in zip(xi, di)] for xi, di in zip(x, dx)]
    assert all(not any(ev_fast(t, x, Ring(G, mm))) for t in ST)
    # characteristic polynomial of v6 over Z/p^K: det(X - mult(v6)) on the basis 1, T, ..., T^(n-1); compute via the
    # minimal polynomial over F_p degree k and the power sums (Newton identities) of the conjugates
    v = x[0]; Rk = Ring(G, mm)
    # conjugates of v under Frobenius are not directly available; use power sums tr(v^j) = trace of the matrix
    def mulmat(a):
        cols = []
        for i in range(n):
            basis = [0]*n; basis[i] = 1; cols.append(pmulmod(a, basis, G, mm))
        return [[cols[j][i] for j in range(n)] for i in range(n)]
    Mv = mulmat(v)
    # characteristic polynomial by Faddeev-LeVerrier is division-free up to 1/k (k <= n < p): fine modulo p^K
    Ck = [[int(i == j) for j in range(n)] for i in range(n)]; cp = [1]
    Mk = [row[:] for row in Mv]
    coeffs = [1]
    Mc = [[0]*n for _ in range(n)]
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    Mprev = [[0]*n for _ in range(n)]; c_prev = 1
    cs = [1]
    Mcur = I
    for k in range(1, n+1):
        AM = [[sum(Mv[i][l]*Mcur[l][j] for l in range(n)) % mm for j in range(n)] for i in range(n)]
        ck = (-sum(AM[i][i] for i in range(n))*pow(k, -1, mm)) % mm
        cs.append(ck)
        Mcur = [[(AM[i][j]+(ck if i == j else 0)) % mm for j in range(n)] for i in range(n)]
    charp = cs[::-1]                                         # constant first: x^n + c1 x^(n-1) + ... + cn
    # reduce to the distinct part: if v has degree k over F_p, charp = minpoly^(n/k)
    kdeg = n
    y = fields.FQ(flint.nmod_poly([c % p for c in v], p))
    for j in range(1, n+1):
        z = y
        for _ in range(j): z = fields.FQ(z.v.pow_mod(p, g))
        if z == y: kdeg = j; break
    if kdeg < n:
        # minimal polynomial over Z_p of degree kdeg: take the kdeg-th root of charp via Newton on power sums
        e_ = n//kdeg
        ps = []                                              # power sums of charp roots
        # Newton identities on charp to get power sums p_1..p_kdeg, divide by e_, then back to coefficients
        a_ = cs                                              # a_[0] = 1, a_[k] = c_k
        for k in range(1, kdeg+1):
            s_ = (-k*a_[k]-sum(a_[i]*ps[k-i-1] for i in range(1, k))) % mm
            ps.append(s_)
        ps = [x_*pow(e_, -1, mm) % mm for x_ in ps]
        b_ = [1]
        for k in range(1, kdeg+1):
            b_.append((-(ps[k-1]+sum(b_[i]*ps[k-i-1] for i in range(1, k)))*pow(k, -1, mm)) % mm)
        charp = b_[::-1]
    if charp not in facs: facs.append(charp)
print('factors over Z_p of the v6-polynomial (degrees):', [len(f)-1 for f in facs], flush=True)
def pm(f, g):
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = (r[i+j]+a*b) % mm
    return r
hits = 0
for rsz in range(1, 7):
    for sub in itertools.combinations(range(len(facs)), rsz):
        dsum = sum(len(facs[i])-1 for i in sub)
        if dsum > 12: continue
        f = [1]
        for i in sub: f = pm(f, facs[i])
        rec = [ratrec(c, mm) for c in f[:-1]]
        if all(z is not None and len(str(z)) < len(str(mm))//3 for z in rec):
            hits += 1; print('degree %d product %s: SMALL RATIONAL COEFFICIENTS %s' % (dsum, [len(facs[i])-1 for i in sub], [str(z) for z in rec]), flush=True)
print('tested all products of <= 4 factors with degree <= 9; hits:', hits)
