"""Check A of cgpt/order41: functional-level mirror of method.py/layers.py, own code.

Nothing from cgpt/ is imported. The stage functionals of both blocks depend only on the seed's functionals
(E_0, E_1 of order 20, f -> int_0^1 t^j f of order 19-j), on the rational data written in layers.py/method.py
(Random(37) draws, PLAN, preparation nodes (115+57m)/1031, marks, scales, chain nodes, base node 61/103) and on the
pencil roots. They do not depend on the seed's coefficients or on the pivot choices of chart.json (Section 3 of
CHECK.md explains why). This program
  1. regenerates the 27 layer functionals in exact rational arithmetic (own RREF; the kernel bases are the canonical
     RREF null-space bases, so the same Random(37) draws give the same functionals) and checks every predecessor
     membership by exact ranks, independently of python-flint;
  2. replays the predictor (all rational): the two rational preparations, the seven square preparations, the ten
     evaluations, the final degree-19 rank; every membership exactly;
  3. replays the correction: two rational preparations exactly; the first pencil (size 6) exactly (determinant
     polynomial, squarefree test and real-root isolation in SymPy); the later pencils, the base row and the chain in
     mpmath with DPS digits [N];
  4. optionally (--generic N) reruns the layer opening with N other random seeds, to see whether the counts are
     generic.
Usage: python3 -I mirror41.py CHART_JSON [DPS] [--generic N] [--opening-only]
"""
import sys, json, random, time
import os
if os.environ.get('MIRROR_NUM') == 'fmpq':     # FLINT rationals (python-flint) as the number type, for speed only;
    from flint import fmpq as Fr                # all algorithms below are this file's own
else:
    try:
        from gmpy2 import mpq as Fr             # exact rationals (GMP); fractions.Fraction is the fallback
    except ImportError:
        from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

args = [a for a in sys.argv[1:]]
GEN = 0
if '--generic' in args:
    i = args.index('--generic'); GEN = int(args[i+1]); del args[i:i+2]
OPENING_ONLY = '--opening-only' in args
if OPENING_ONLY: args.remove('--opening-only')
CHART = json.load(open(args[0]))
DPS = int(args[1]) if len(args) > 1 else 1000
mp.mp.dps = DPS
TOL = mp.mpf(10)**(-(DPS//2))
EXACT = True
STATS = {'min_kept_pivot': None, 'max_rejected': mp.mpf(0)}
T0 = time.time()

def say(*a):
    print(f'[{time.time()-T0:7.1f}s]', *a, flush=True)

def Z(): return Fr(0) if EXACT else mp.mpf(0)
def O(): return Fr(1) if EXACT else mp.mpf(1)
def cv(x):
    if EXACT: return x
    if isinstance(x, Fr): return mp.mpf(int(x.numerator))/int(x.denominator)
    return mp.mpf(x)
def dot(a, b):
    assert len(a) == len(b), (len(a), len(b))
    s = Z()
    for x, y in zip(a, b): s += x*y
    return s
def lincomb(w, rows): return [dot(w, col) for col in zip(*rows)]
def polymul(p, q):
    r = [Z()]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += a*b
    return r
def polyint(u): return [Z()]+[v/(i+1) for i, v in enumerate(u)]
def nJ(f): return [v/(j+1) for j, v in enumerate(f[1:])]          # f(J t^j), j = 0..deg-1
def ns(f, x): return [b-x*a for a, b in zip(f, f[1:])]            # f((t-x) t^j)
def fmt(x): return str(x) if isinstance(x, Fr) else mp.nstr(x, 20)
def nz(x): return x != 0 if EXACT else abs(x) > TOL

def _lcm(a, b):
    from math import gcd
    return a//gcd(a, b)*b
def rref_exact(M):
    """Exact RREF by fraction-free Gauss-Jordan elimination on integer rows (Bareiss divisions, each asserted
    to be exact), then one division per row. Same output as rational Gauss-Jordan with first nonzero pivots."""
    A = []
    for row in M:
        L = 1
        for x in row: L = _lcm(L, int(x.denominator))
        A.append([int(x.numerator)*(L//int(x.denominator)) for x in row])
    piv = []; r = 0; prev = 1
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        if r == len(A): break
        p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]; Ar = A[r]
        for i in range(len(A)):
            if i == r: continue
            q = A[i][c]; Ai = A[i]; new = []
            for x, y in zip(Ai, Ar):
                v, rem = divmod(pv*x-q*y, prev)
                assert rem == 0, 'Bareiss division not exact'
                new.append(v)
            A[i] = new
        prev = pv; piv.append(c); r += 1
    R = []
    for i, c in enumerate(piv):
        d = A[i][c]
        R.append([Fr(x, d) for x in A[i]])
    return R, piv
def rref(M):
    """Reduced row echelon form; exact (first nonzero pivot) or mpf (partial pivoting, tolerance TOL)."""
    if EXACT and os.environ.get('MIRROR_NUM') != 'fmpq': return rref_exact(M)
    A = [list(r) for r in M]; piv = []; r = 0
    ncol = len(A[0]) if A else 0
    for c in range(ncol):
        if r == len(A): break
        if EXACT:
            p = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        else:
            p = max(range(r, len(A)), key=lambda i: abs(A[i][c]))
            if abs(A[p][c]) <= TOL:
                STATS['max_rejected'] = max(STATS['max_rejected'], abs(A[p][c])); p = None
            else:
                a = abs(A[p][c])
                STATS['min_kept_pivot'] = a if STATS['min_kept_pivot'] is None else min(STATS['min_kept_pivot'], a)
        if p is None: continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]; A[r] = [x/pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                q = A[i][c]; A[i] = [x-q*y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    return A[:r], piv
def rank(M): return len(rref(M)[1]) if M else 0
def kernel(M, n):
    """Canonical RREF null-space basis of the rows M (each of length n)."""
    if not M: return [[O() if i == j else Z() for i in range(n)] for j in range(n)]
    R, piv = rref(M); out = []
    for j in range(n):
        if j in piv: continue
        v = [Z()]*n; v[j] = O()
        for i, k in enumerate(piv): v[k] = -R[i][j]
        out.append(v)
    return out

# ---------------------------------------------------------------- functionals
def seed_rows():
    rows = [(99, [Fr(1)]+[Fr(0)]*32), (20, [Fr(1)]*21)]
    return rows+[(19-j, [Fr(1, i+j+1) for i in range(20-j)]) for j in range(20)]
def avail(rows, k): return [f[:k+1] for o, f in rows if o >= k]
def U(rows, k): return kernel(avail(rows, k), k+1)
def member(rows, k, targets):
    """every target (functional on P_k) lies in the span of the available functionals of order >= k"""
    # Finite-dimensional duality: a functional on P_k is in the span of the available ones iff it vanishes on their
    # common kernel U_k. Exact: every dot product is 0. mpf: the kernel is numerical and the test uses TOL.
    Us = U(rows, k)
    if EXACT: return all(dot(t, u) == 0 for t in targets for u in Us)
    ok = True
    for t in targets:
        for u in Us:
            v = abs(dot(t, u))/(max(abs(a) for a in t)*max(abs(a) for a in u))
            STATS['max_member_resid'] = max(STATS.get('max_member_resid', mp.mpf(0)), v)
            ok = ok and v < TOL
    return ok
def dims(rows, lo, hi): return {j: j+1-rank(avail(rows, j)) for j in range(lo, hi+1)}

PLAN = [(12, 15, 4), (13, 15, 3), (14, 15, 2), (15, 15, 1), (15, 16, 2), (15, 17, 3), (16, 18, 3), (16, 18, 4),
        (17, 18, 3), (18, 18, 2)]

def opening(seed, verbose):
    rng = random.Random(seed)
    draw = lambda: Fr(rng.randrange(1, 97), 101)
    rows = seed_rows(); stages = []; used = set(); log = []
    for L, (start, cap, length) in enumerate(PLAN, 1):
        degrees = [min(start+i, cap) for i in range(length)]
        nodes = []
        while len(nodes) < length:
            x = draw()
            if x not in used: nodes.append(x); used.add(x)
        P = [[Fr(1)]]                                     # P[i] = prod_{j >= i} (t - x_j), 0-based
        for x in reversed(nodes): P.insert(0, polymul([-x, Fr(1)], P[0]))
        width = max(k+length-i for i, k in enumerate(degrees))
        pad = lambda u: u+[Fr(0)]*(width-len(u))
        cons = [pad(polymul(P[0], u)) for u in U(rows, start-1)]
        nmul = len(cons)
        for i, k in enumerate(degrees):
            cons += [pad(polymul(P[i+1], polyint(u))) for u in U(rows, k-1)]
        free = kernel(cons, width)
        w = [draw() for _ in free]
        eta = lincomb(w, free)
        for c in cons: assert dot(c, eta) == 0
        for i, (x, k) in enumerate(zip(nodes, degrees)):
            f = [dot(P[i+1], eta[j:j+len(P[i+1])]) for j in range(k+1)]
            preds = [nJ(f), ns(f, x)]
            ok_int = member(rows, k-1, [preds[0]]); ok_mul = member(rows, k-1, [preds[1]])
            same = (i == 0) or preds[1] == rows[-1][1][:k]
            assert ok_int and ok_mul and same, (L, i)
            stages.append((x, k, f, i > 0)); rows.append((k, f))
        log.append((L, degrees, [str(x) for x in nodes], f'constraints {len(cons)} (mult {nmul}) on {width}',
                    f'solution space {len(free)}', f'rank {rank(cons) if cons else 0}'))
    d = dims(rows, 11, 19)
    if verbose:
        for l in log: say('   layer', *l)
    return stages, rows, d

def preparation_node(m): return Fr(115+57*m, 1031)

def prescribed(rows, options, m, index):
    """Exact preparation of layers.prescribed: canonical null space, w = sum (i+1) v_i, normalized."""
    x = preparation_node(m); cons = []
    for u in U(rows, 18):
        for p in (polyint(u), polymul([-x, Fr(1)], u)): cons.append([dot(p, t) for t in options])
    free = kernel(cons, len(options))
    w = [sum(((i+1)*v for i, v in enumerate(col)), Fr(0)) for col in zip(*free)]
    assert w[index] != 0 and all(dot(c, w) == 0 for c in cons)
    f = [dot(w, col)/w[index] for col in zip(*options)]
    return x, f, len(cons), rank(cons), len(free)

def square_prepare(rows, x, options, index):
    """build.System.prepare: coefficient 1 at index, the predecessor conditions on the others."""
    Us = U(rows, 18)
    C = [[dot(p, f) for f in options] for t in Us for p in (polyint(t), polymul([-x, O()], t))]
    others = [j for j in range(len(options)) if j != index]
    assert len(others) == len(C), 'not square: the solution would depend on the chart'
    Ms = [[r[j] for j in others] for r in C]; rhs = [-r[index] for r in C]
    R, piv = rref([row+[b] for row, b in zip(Ms, rhs)])
    assert piv == list(range(len(others))), 'singular'
    w = [O()]*len(options)
    for i, j in enumerate(others): w[j] = R[i][-1]
    for r in C:
        if EXACT: assert dot(r, w) == 0
        else:
            v = abs(dot(r, w))/max(abs(a) for a in r)
            STATS['max_member_resid'] = max(STATS.get('max_member_resid', mp.mpf(0)), v); assert v < TOL
    return lincomb(w, options), len(Us)

def predictor(rows):
    global EXACT
    Y = [Fr(2*i+1, 21) for i in range(10)]
    ev = [[y**j for j in range(20)] for y in Y]; it = [[y**(j+1)/(j+1) for j in range(20)] for y in Y]
    assert len(U(rows, 18)) == 8
    nst = 48+27
    for m in range(9, 0, -1):
        opts = it[:m]+ev[:m-1]
        if m >= 8:
            d0 = len(U(rows, 18)); d17 = len(U(rows, 17))
            x, f, nc, rc, nul = prescribed(rows, opts, m, m-1)
            say(f'   predictor rational preparation m={m}: dim U_18 = {d0}, dim U_17 = {d17}; {nc} conditions of rank {rc} on '
                f'{len(opts)} options; solution space {nul}; node {x}')
        else:
            if m == 7 and os.environ.get('MIRROR_PRED_MPF') and EXACT:
                # switch the rest of the predictor to mpmath (DPS digits) [N]
                EXACT = False
                rows[:] = [(o, [cv(v) for v in f]) for o, f in rows]
                Y = [cv(y) for y in Y]; ev = [[cv(v) for v in r] for r in ev]; it = [[cv(v) for v in r] for r in it]
                say('   (predictor continues in mpmath with', DPS, 'digits)')
            opts = it[:m]+ev[:m-1]
            x = cv(preparation_node(m))
            d17 = len(U(rows, 17))
            f, d0 = square_prepare(rows, x, opts, m-1)
            say(f'   predictor square preparation m={m}: dim U_18 = {d0}, dim U_17 = {d17}, {2*d0} conditions on {2*m-2} unknowns, '
                f'nonsingular; node {fmt(x)}')
        assert d0 == m-1
        # the two predecessor memberships of the new degree-19 stage
        assert member(rows, 18, [nJ(f), ns(f, x)])
        rows.append((19, f)); nst += 1
    assert len(U(rows, 18)) == 0
    for i, y in enumerate(Y):
        if i == 9: assert not U(rows, 19)
        d19 = len(U(rows, 19))
        f = [y**j for j in range(21)]
        assert member(rows, 19, [nJ(f)])
        rows.append((20, f)); nst += 1
        say(f'   evaluation {i+1} at y = {fmt(y)}: dim U_19 before = {d19}; integral over [0,y] available' + (' exactly' if EXACT else ' (mpmath)'))
    assert not U(rows, 19)
    EXACT = True                                   # the correction starts again from the exact opening
    return nst, Y

def poly_exact(L, T, n):
    """det(L - xT) exactly: own exact determinants at x = 0..n, own Lagrange interpolation, then a SymPy Poly."""
    def det(M):
        M = [list(r) for r in M]; d = Fr(1)
        for c in range(n):
            p = next((i for i in range(c, n) if M[i][c] != 0), None)
            if p is None: return Fr(0)
            if p != c: M[c], M[p] = M[p], M[c]; d = -d
            d *= M[c][c]
            for i in range(c+1, n):
                q = M[i][c]/M[c][c]; M[i] = [a-q*b for a, b in zip(M[i], M[c])]
        return d
    xs = list(range(n+1))
    ys = [det([[a-x*b for a, b in zip(l, t)] for l, t in zip(L, T)]) for x in xs]
    coef = [Fr(0)]*(n+1)
    for i, xi in enumerate(xs):
        basis = [Fr(1)]; den = Fr(1)
        for j, xj in enumerate(xs):
            if j != i: basis = polymul(basis, [Fr(-xj), Fr(1)]); den *= (xi-xj)
        for k, c in enumerate(basis): coef[k] += ys[i]*c/den
    for x, y in zip(xs, ys):                      # the interpolant reproduces the determinants
        assert sum((c*Fr(x)**k for k, c in enumerate(coef)), Fr(0)) == y
    X = sp.symbols('X')
    return sp.Poly([sp.Rational(int(c.numerator), int(c.denominator)) for c in reversed(coef)], X)

def correction(rows, marks, centers):
    global EXACT
    d = Fr(23, 25)
    CHAIN = [Fr(i, 23) for i in (3, 5, 8, 12, 15, 18, 21, 10, 16)]
    poly = [Fr(1)]
    for y in marks: poly = polymul(poly, [1-y, Fr(-1)])           # pi(1-t)
    psi = [[sum((c/(j+k+1) for k, c in enumerate(poly)), Fr(0))/d**j for j in range(32)]]
    for x in reversed(CHAIN): psi.insert(0, ns(psi[0], x))
    fun = [psi[0]]+[nJ(g) for g in psi[1:]]
    assert len(U(rows, 18)) == 8
    nst = 48+27; prepared = []; roots = []
    for m in range(8, 0, -1):
        opts = [g[:20] for g in fun[:m+1]+psi[1:m]]
        if m >= 7:
            d0 = len(U(rows, 18)); d17 = len(U(rows, 17))
            x, f, nc, rc, nul = prescribed(rows, opts, m, m)
            say(f'   correction rational preparation m={m}: dim U_18 = {d0}, dim U_17 = {d17}; {nc} conditions of rank {rc} on '
                f'{len(opts)} options; solution space {nul}; node {x}')
            assert d0 == m
        else:
            Us = U(rows, 18); n = len(Us)
            N = kernel([[dot(polyint(u), f) for f in opts] for u in Us], len(opts))
            assert len(N) == n == m, (len(N), n, m)
            G = [lincomb(w, opts) for w in N]
            L = [[dot([Z()]+u, g) for g in G] for u in Us]
            T = [[dot(u+[Z()], g) for g in G] for u in Us]
            center = mp.mpf(centers[n-1]); info = {}
            if EXACT:
                P = poly_exact(L, T, n)
                sqf = sp.gcd(P, P.diff()).degree() == 0
                rr = P.intervals(eps=sp.Rational(1, 10**40))
                q2m = lambda r: mp.mpf(sp.Rational(r).p)/sp.Rational(r).q
                mids = [(q2m(a)+q2m(b))/2 for (a, b), _ in rr]
                k = min(range(len(mids)), key=lambda i: abs(mids[i]-center))
                (a, b), _ = rr[k]
                co = [q2m(c) for c in P.all_coeffs()]
                x = mp.findroot(lambda t: mp.polyval(co, t), mids[k])
                assert q2m(a) <= x <= q2m(b)
                info.update(degree=P.degree(), squarefree=sqf, n_real=len(rr),
                            real_roots=[mp.nstr(t, 10) for t in mids],
                            isolating_interval_width=mp.nstr(q2m(b)-q2m(a), 3),
                            nearest_other=mp.nstr(min([abs(t-x) for i, t in enumerate(mids) if i != k]), 4)
                            if len(mids) > 1 else None)
                # switch to mpf from here on
                EXACT = False
                rows[:] = [(o, [cv(v) for v in f]) for o, f in rows]
                psi = [[cv(v) for v in g] for g in psi]; fun = [[cv(v) for v in g] for g in fun]
                prepared = [[cv(v) for v in g] for g in prepared]
                opts = [[cv(v) for v in o] for o in opts]; N = [[cv(v) for v in w] for w in N]
                L = [[cv(v) for v in r] for r in L]; T = [[cv(v) for v in r] for r in T]
                CHAIN = [cv(v) for v in CHAIN]
                Us = [[cv(v) for v in u] for u in Us]
            else:
                F = lambda t: mp.det(mp.matrix([[a-t*b for a, b in zip(l, tt)] for l, tt in zip(L, T)]))
                pts = [mp.mpf(i) for i in range(n+1)]
                V = mp.matrix([[t**j for j in range(n+1)] for t in pts])
                co = mp.lu_solve(V, mp.matrix([F(t) for t in pts]))
                allr = mp.polyroots([co[j] for j in range(n, -1, -1)], maxsteps=800, extraprec=2*DPS)
                x = mp.findroot(F, center)
                re = [z for z in allr if abs(mp.im(z)) < mp.mpf(10)**(-50)]
                info.update(degree=n, n_real=len(re), real_roots=sorted(mp.nstr(mp.re(z), 10) for z in re),
                            n_complex=len(allr)-len(re), deriv=mp.nstr(mp.diff(F, x), 5),
                            nearest_other=mp.nstr(min([abs(z-x) for z in allr if abs(z-x) > mp.mpf(10)**(-50)]), 4)
                            if n > 1 else None)
            info['root'] = mp.nstr(x, 32); info['dist_center'] = mp.nstr(abs(x-center), 3)
            assert abs(x-center) < mp.mpf('1e-19')
            Mx = mp.matrix([[a-x*b for a, b in zip(l, t)] for l, t in zip(L, T)])
            Uu, S, Vh = mp.svd_r(Mx)
            v = [Vh[n-1, j] for j in range(n)]
            info['sigma_min, next'] = (mp.nstr(S[n-1], 3), mp.nstr(S[n-2], 3) if n > 1 else None)
            w = lincomb(v, N); info['coef_Fm'] = mp.nstr(w[m]/max(abs(t) for t in w), 6)
            assert abs(w[m]) > mp.mpf('1e-40')
            f = lincomb([u/w[m] for u in w], opts)
            info['mult_resid'] = mp.nstr(max(abs(dot(polymul([-x, O()], u), f)) for u in Us), 3)
            info['int_resid'] = mp.nstr(max(abs(dot(polyint(u), f)) for u in Us), 3)
            roots.append(x)
            say(f'   correction pencil m={m}:', info)
        prepared.append(f); rows.append((19, f)); nst += 1
    assert not U(rows, 18)
    base = lincomb([O()]*9, [fun[0][:20]]+prepared)
    rows.append((19, base)); nst += 1
    assert member(rows, 19, [fun[0][:20]])               # rho for psi_0 = F_0
    for i, x in enumerate(CHAIN, 1):
        d19 = len(U(rows, 19))
        if i == 9: assert d19 == 0
        assert member(rows, 19, [fun[i][:20]])           # integration predecessor F_i on P_19
        g = psi[i][:21]
        # multiplication predecessor: psi_i((t-x_i) .) = psi_{i-1} through degree 19
        assert max(abs(a-b) for a, b in zip(ns(g, x), psi[i-1][:20])) <= (0 if EXACT else TOL)
        rows.append((20, g)); nst += 1
        say(f'   chain {i} at x = {mp.nstr(cv(x), 6)}: dim U_19 before = {d19}; F_{i} available')
    assert not U(rows, 19)
    return nst, roots

if __name__ == '__main__':
    say('seed functionals only, dim U_j (j = 10..19):', dims(seed_rows(), 10, 19))
    stages, rows, d = opening(37, True)
    say('[X] opening (Random(37)): 27 stages, every integration and multiplication predecessor in the span of the '
        'previous functionals, later multiplication predecessors equal the previous functional; dim U_j, j = 11..19:', d)
    degs = [k for _, k, _, _ in stages]
    say('   degrees in execution order:', degs, 'counts by degree:', {k: degs.count(k) for k in sorted(set(degs))})
    say('   abscissae of the 27 stages:', sorted(str(x) for x, _, _, _ in stages))
    for s in range(1, GEN+1):
        try:
            _, _, dd = opening(1000+s, False); say(f'   generic seed {1000+s}: all checks pass, dims', dd)
        except AssertionError as e:
            say(f'   generic seed {1000+s}: FAILED', e)
    if OPENING_ONLY: sys.exit(0)
    chart = CHART
    rowsP = [(o, list(f)) for o, f in rows]
    nP, Y = predictor(rowsP)
    say(f'[X] predictor: 48 + 27 + 9 + 10 = {nP} stages; all functionals on P_19 available after the evaluations')
    Y = [Fr(2*i+1, 21) for i in range(10)]            # exact, also when the predictor ran in mpmath
    a = Fr(17, 19); marks = [Fr(0), a]+[a*y for y in Y]
    assert len(set(marks)) == 12
    rowsC = [(o, list(f)) for o, f in rows]
    nC, roots = correction(rowsC, marks, chart['centers'])
    say(f'[X/N] correction: 48 + 27 + 8 + 1 + 9 = {nC} stages; total {nP+nC}')
    say('mpf phase: smallest kept pivot', mp.nstr(STATS['min_kept_pivot'], 5) if STATS['min_kept_pivot'] else None,
        '; largest rejected pivot', mp.nstr(STATS['max_rejected'], 5),
        '; largest relative membership residual', mp.nstr(STATS.get('max_member_resid', 0), 5))
