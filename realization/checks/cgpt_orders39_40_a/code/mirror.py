"""Check A of cgpt/order39-40: functional-level mirror of build.py, own code (nothing from cgpt/ is imported).

The functionals of every stage of the predictor and of the adjoint depend only on the seed's *functionals*
(E_0, E_1 of order 20, int t^k of order 19-k), on the rational nodes and weights written in build.py, on the
index choices archived in chartP.json, and on the pencil roots. They do not depend on the seed's coefficients.
This program recomputes them:
  - predictor (all rational): in exact rational arithmetic (Fraction). Every membership that build.py only checks
    with ball has0 (the unused equations of the overdetermined solves in `express`) is checked here exactly [X];
  - adjoint: exactly up to the first pencil, whose determinant polynomial is computed exactly and whose real roots
    are isolated with SymPy [X]; after that in mpmath with DPS digits [N], all pencil roots recomputed and
    compared with pencil.CENTERS (read from the file as text, not imported).
It consumes the chart in the same order as build.py, so the index choices are the same.
Usage: python3 -I mirror.py ORDER CHART_JSON PENCIL_PY [DPS]
"""
import sys, json, re
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

p = int(sys.argv[1]); CHART = json.load(open(sys.argv[2])); ptext = open(sys.argv[3]).read()
DPS = int(sys.argv[4]) if len(sys.argv) > 4 else 400
mp.mp.dps = DPS
EXACT = True                      # number mode: Fraction (exact) or mpf
TOL = mp.mpf(10)**(-(DPS//2))

def conv(x):
    if EXACT: return x
    if isinstance(x, Fr): return mp.mpf(x.numerator)/x.denominator
    return mp.mpf(x)
def iszero(x): return x == 0 if EXACT else abs(x) < TOL
def dot(a, b):
    n = min(len(a), len(b)); s = conv(Fr(0))
    for i in range(n): s = s + a[i]*b[i]
    return s
def lincomb(w, rows): return [dot(w, col) for col in zip(*rows)]
def unit(i, n): return [conv(Fr(int(i == j))) for j in range(n)]
def pows(x, n):
    r = [conv(Fr(1))]
    for _ in range(n): r.append(r[-1]*x)
    return r
def Jp(f): return [conv(Fr(0))]+[a/(i+1) for i, a in enumerate(f)]        # polynomial integral
def mulp(f, g):
    out = [conv(Fr(0))]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): out[i+j] = out[i+j]+a*b
    return out
def lin(x): return [-x, conv(Fr(1))]
def nJ(nu): return [a/(i+1) for i, a in enumerate(nu[1:])]
def ns(nu, x): return [b-x*a for a, b in zip(nu, nu[1:])]

STATS = {'minpivot': None, 'maxresid': mp.mpf(0)}
def solve(M, B):
    """Gauss elimination; asserts nonsingular (exact) or pivot above TOL (mpf)."""
    n = len(M); m = len(B[0])
    A = [list(M[i])+list(B[i]) for i in range(n)]
    for c in range(n):
        if EXACT: r = next(i for i in range(c, n) if A[i][c] != 0)
        else: r = max(range(c, n), key=lambda i: abs(A[i][c]))
        assert not iszero(A[r][c]), 'singular minor'
        A[c], A[r] = A[r], A[c]
        if not EXACT:
            a = abs(A[c][c]); STATS['minpivot'] = a if STATS['minpivot'] is None else min(STATS['minpivot'], a)
        for i in range(n):
            if i != c and A[i][c] != 0:
                q = A[i][c]/A[c][c]; A[i] = [x-q*y for x, y in zip(A[i], A[c])]
    return [[A[i][n+j]/A[i][i] for j in range(m)] for i in range(n)]
def solve1(M, b): return [r[0] for r in solve(M, [[x] for x in b])]
def det(M):
    M = [list(r) for r in M]; n = len(M); d = conv(Fr(1))
    for c in range(n):
        if EXACT: r = next((i for i in range(c, n) if M[i][c] != 0), None)
        else: r = max(range(c, n), key=lambda i: abs(M[i][c]))
        if r is None: return conv(Fr(0))
        if r != c: M[c], M[r] = M[r], M[c]; d = -d
        d = d*M[c][c]
        for i in range(c+1, n):
            q = M[i][c]/M[c][c]; M[i] = [x-q*y for x, y in zip(M[i], M[c])]
    return d

def piv(M, n):
    ids = CHART.pop(0)
    assert len(ids) == len(set(ids)) == n and all(0 <= i < len(M) for i in ids)
    return ids
def kernel(M, n):
    if not M: return [unit(j, n) for j in range(n)]
    if len(M) > n: M = [M[i] for i in piv(M, n)]
    ids = piv(list(zip(*M)), len(M)); free = [i for i in range(n) if i not in ids]
    mat = [[r[j] for j in ids] for r in M]
    if not free: solve1(mat, [conv(Fr(1))]*len(ids)); return []
    W = solve(mat, [[-r[j] for j in free] for r in M]); out = []
    for j, w in zip(free, zip(*W)):
        u = unit(j, n)
        for i, v in zip(ids, w): u[i] = v
        out.append(u)
    # exact (or numerical) kernel property
    for u in out:
        for r in M + []:
            res = dot(r, u); check_zero(res)
    return out
def check_zero(x):
    if EXACT: assert x == 0
    else:
        assert abs(x) < TOL, x
        STATS['maxresid'] = max(STATS['maxresid'], abs(x))

class Sys:
    def __init__(s):
        q = 20
        s.rows = [(99, pows(conv(Fr(0)), 32)), (q, pows(conv(Fr(1)), q))]
        for k in range(q): s.rows.append((q-1-k, [conv(Fr(1, i+k+1)) for i in range(q-k)]))
        s.log = []
    def to_mpf(s):
        s.rows = [(o, [conv(x) for x in f]) for o, f in s.rows]
    def available(s, k): return [f[:k+1] for o, f in s.rows if o >= k]
    def U(s, k): return kernel(s.available(k), k+1)
    def express(s, k, targets):
        fs = s.available(k)
        if len(fs) > k+1: ids = piv(fs, k+1); fs = [fs[i] for i in ids]
        M = list(zip(*fs)); ids = piv(M, len(fs))
        W = solve([M[i] for i in ids], [[t[i] for t in targets] for i in ids])
        for t, w in zip(targets, zip(*W)):
            for r, v in zip(M, t): check_zero(dot(r, w)-v)      # membership in the span: the ball has0 checks
        return W
    def stage(s, x, k, f, previous=None, evaluation=False):
        if previous is None and not evaluation: s.express(k-1, [nJ(f), ns(f, x)])
        else: s.express(k-1, [nJ(f)])
        s.rows.append((k, f))
    def generic(s, seq):
        for i, k in enumerate(seq):
            x = conv(Fr(3+(37*i) % 89, 97)); U = s.U(k-1)
            N = kernel([v for u in U for v in (Jp(u), mulp(lin(x), u))], k+1)
            w = [conv(Fr(1+((17+i)*(j+1)**2+19*j) % 101, 97)) for j in range(len(N))]
            s.log.append(('generic', k, len(U), len(N)))
            s.stage(x, k, lincomb(w, N))
    def prepare(s, x, k, opts, index):
        U = s.U(k-1); C = [[dot(u, f) for f in opts] for t in U for u in (Jp(t), mulp(lin(x), t))]
        w = [conv(Fr(1))]*len(opts); others = [j for j in range(len(opts)) if j != index]
        assert len(others) >= len(C)
        s.log.append(('prepare', k, len(U), len(opts), len(C)))
        if C:
            ids = [others[i] for i in piv([[r[j] for r in C] for j in others], len(C))]
            fixed = [j for j in range(len(w)) if j not in ids]
            sol = solve1([[r[j] for j in ids] for r in C], [-sum((r[j] for j in fixed), conv(Fr(0))) for r in C])
            for i, v in zip(ids, sol): w[i] = v
        f = lincomb(w, opts)
        for r in C: check_zero(dot(r, w))
        s.stage(x, k, f); return f

def prepnode(m): return Fr(7+(31*m) % 83, 101)
def rank(rows):
    """exact rank (Fraction rows), independent of the chart"""
    A = [list(r) for r in rows]; rk = 0; ncol = len(A[0]) if A else 0
    for c in range(ncol):
        r = next((i for i in range(rk, len(A)) if A[i][c] != 0), None)
        if r is None: continue
        A[rk], A[r] = A[r], A[rk]
        for i in range(len(A)):
            if i != rk and A[i][c] != 0:
                q = A[i][c]/A[rk][c]; A[i] = [x-q*y for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk
def dims(S, lo, hi): return {j: j+1-rank(S.available(j)) for j in range(lo, hi+1)}

def predictor(n, count):
    K = n-1; S = Sys()
    seq = [o for o in range(12, K) for _ in range(o-11)]
    S.generic(seq)
    print('   dim U_j after the generic predictor stages, j = 11..19:', dims(S, 11, 19))
    h = len(S.U(K-1))+1
    nodes = [Fr(2*i+1, 2*count+1) for i in range(count)]
    E = [pows(x, K) for x in nodes]; ints = [nJ(pows(x, K+1)) for x in nodes]
    assert count >= h
    for m in range(h, 0, -1): S.prepare(prepnode(m), K, ints[:m]+E[:m-1], m-1)
    nstages = 48+len(seq)+h
    for i, x in enumerate(nodes):
        if i == h: assert not S.U(K)
        S.stage(x, K+1, pows(x, K+1), evaluation=True); nstages += 1
    S.express(K, [unit(j, K+1) for j in range(K+1)])
    return S, seq, h, nodes, nstages

def poly_exact(L, T, n):
    """exact coefficients of det(L - xT) by interpolation at n+1 integer points"""
    xs = [Fr(i) for i in range(n+1)]
    ys = [det([[a-x*b for a, b in zip(l, t)] for l, t in zip(L, T)]) for x in xs]
    X = sp.symbols('X')
    return sp.Poly(sp.interpolate(list(zip([sp.Rational(x.numerator, x.denominator) for x in xs],
                                          [sp.Rational(y.numerator, y.denominator) for y in ys])), X), X)

def adjoint(e, I, marks, d, centers):
    global EXACT
    S = Sys()
    seq = [o for o in range(12, e) for _ in range(o-11)]
    S.generic(seq)
    W = [Fr(1)]
    for x in marks: W = mulp(W, [1-x, Fr(-1)])
    terminal = [sum((v*Fr(1, j+k+1) for k, v in enumerate(W)), Fr(0))/d**j for j in range(e+I+3)]
    psi = [terminal]; xs = [Fr(i, 23) for i in (3, 5, 8, 12, 15, 18, 21, 10, 16, 11, 7)[:I]]
    for x in xs[::-1]: psi.insert(0, ns(psi[0], x))
    fun = [psi[0]]+[nJ(v) for v in psi[1:]]
    print('   dim U_j after the generic adjoint stages, j = 11..20:', dims(S, 11, 20))
    h = len(S.U(e-1)); assert I >= h
    roots = []; nst = 48+len(seq)
    for m in range(h, 0, -1):
        opts = [v[:e+1] for v in fun[:m+1]+psi[1:m]]
        U = S.U(e-1); n = len(U)
        N = kernel([[dot(Jp(u), f) for f in opts] for u in U], len(opts))
        assert len(N) == n == m, (len(N), n, m)
        G = [lincomb(w, opts) for w in N]
        L = [[dot([conv(Fr(0))]+u, f) for f in G] for u in U]
        T = [[dot(u+[conv(Fr(0))], f) for f in G] for u in U]
        center = mp.mpf(centers[n-1])
        info = {'size': n}
        if EXACT:
            P = poly_exact(L, T, n)
            info['degree'] = P.degree(); info['squarefree'] = sp.gcd(P, P.diff()).degree() == 0
            rr = P.intervals(eps=sp.Rational(1, 10**30))
            q2m = lambda r: mp.mpf(sp.Rational(r).p)/sp.Rational(r).q
            info['real_roots'] = [mp.nstr((q2m(a)+q2m(b))/2, 12) for (a, b), _ in rr]
            (a, b), _ = min(rr, key=lambda t: abs((q2m(t[0][0])+q2m(t[0][1]))/2-center))
            co = [q2m(c) for c in P.all_coeffs()]
            x = mp.findroot(lambda t: mp.polyval(co, t), (q2m(a)+q2m(b))/2)
            others = [t for t in rr if t[0] != (a, b)]
            info['nearest_other_real_root'] = mp.nstr(min([abs((q2m(t[0][0])+q2m(t[0][1]))/2-x) for t in others]), 4) if others else None
            info['exact_first_pencil'] = True
            EXACT = False
            # convert everything to mpf
            S.to_mpf(); fun = [[conv(v) for v in f] for f in fun]; psi = [[conv(v) for v in f] for f in psi]
            N = [[conv(v) for v in w] for w in N]; G = [[conv(v) for v in g] for g in G]
            L = [[conv(v) for v in r] for r in L]; T = [[conv(v) for v in r] for r in T]
            opts = [[conv(v) for v in o] for o in opts]
            xs = [conv(v) for v in xs]
        else:
            # polynomial by interpolation at n+1 points, then all roots
            pts = [mp.mpf(i) for i in range(n+1)]
            vals = [det([[a-t*b for a, b in zip(l, tt)] for l, tt in zip(L, T)]) for t in pts]
            # Newton divided differences -> monomial coefficients
            V = mp.matrix([[t**k for k in range(n+1)] for t in pts]); co = mp.lu_solve(V, mp.matrix(vals))
            coeffs = [co[k] for k in range(n+1)]
            allr = mp.polyroots(coeffs[::-1], maxsteps=500, extraprec=4*DPS)
            info['real_roots'] = sorted(float(mp.re(z)) for z in allr if abs(mp.im(z)) < mp.mpf('1e-30'))
            info['n_complex'] = sum(1 for z in allr if abs(mp.im(z)) >= mp.mpf('1e-30'))
            f = lambda t: det([[a-t*b for a, b in zip(l, tt)] for l, tt in zip(L, T)])
            x = mp.findroot(f, center)
            info['deriv'] = mp.nstr(mp.diff(f, x), 5)
        info['root'] = mp.nstr(x, 30); info['dist_center'] = mp.nstr(abs(x-center), 3)
        assert abs(x-center) < mp.mpf('1e-19')
        roots.append(x)
        Mx = [[a-x*b for a, b in zip(l, t)] for l, t in zip(L, T)]
        col, = CHART.pop(0); cols = [j for j in range(n) if j != col]
        rows = piv([[r[j] for j in cols] for r in Mx], n-1) if n > 1 else []
        v = solve1([[Mx[i][j] for j in cols] for i in rows], [-Mx[i][col] for i in rows]) if rows else []
        v.insert(col, conv(Fr(1)))
        info['nullvec_resid'] = mp.nstr(max([abs(dot(r, v)) for r in Mx]), 3)
        w = lincomb(v, N); info['coef_Fm'] = mp.nstr(w[m], 8)
        assert abs(w[m]) > mp.mpf('1e-50')
        f = lincomb([u/w[m] for u in w], opts)
        S.log.append(('pencil', m, info))
        S.stage(x, e, f); nst += 1
    assert not S.U(e-1)
    S.stage(conv(Fr(61, 103)), e, lincomb([conv(Fr(1))]*(h+1), [fun[0][:e+1]]+[r for o, r in S.rows[-h:]]))
    nst += 1
    S.express(e, [psi[0][:e+1]])
    for i, x in enumerate(xs, 1):
        if i > h: assert not S.U(e)
        S.stage(x, e+1, psi[i][:e+2], previous=True); nst += 1
    S.express(e, [unit(i, e+1) for i in range(e+1)])
    return S, seq, h, roots, nst

if __name__ == '__main__':
    centers = dict((int(k), v.split()) for k, v in re.findall(r'(\d+): """(.*?)"""', ptext, re.S))
    n = 19; e = p-n-2; I = e-10; count = n-1-I
    print(f'order {p}: n = {n}, e = {e}, I = {I}, interior evaluations = {count}')
    S0 = Sys(); print('seed functionals only, dim U_j for j = 10..19:', dims(S0, 10, 19), '(2j-21 expected for j >= 11)')
    CH0 = list(CHART)
    S, seq, h, nodes, nP = predictor(n, count)
    print('[X] predictor: generic degrees', {k: seq.count(k) for k in sorted(set(seq))}, 'preparations h =', h,
          'evaluations', count, 'stages 48 +', len(seq), '+', h, '+', count, '=', nP)
    for l in S.log: print('   ', l)
    print('[X] every express() membership (has0 in build.py) holds exactly; full degree-18 rank after', h, 'evaluations')
    a = Fr(17, 19); d = Fr(23, 25); marks = [Fr(0), a]+[a*x for x in nodes]
    assert len(marks)+I == n+1 and len(set(marks)) == len(marks)
    print('marks', len(marks), '+ chain', I, '=', n+1)
    S2, seq2, h2, roots, nA = adjoint(e, I, marks, d, centers[e])
    print('[X/N] adjoint: generic degrees', {k: seq2.count(k) for k in sorted(set(seq2))}, 'preparations h =', h2,
          'chain I =', I, 'stages 48 +', len(seq2), '+', h2, '+ 1 +', I, '=', nA)
    for l in S2.log:
        if l[0] != 'generic': print('   ', l)
        else: print('   ', l)
    print('total stages', nP, '+', nA, '=', nP+nA, '; classical order n+e+2 =', n+e+2)
    print('chart entries left:', len(CHART))
    print('mpf phase: smallest pivot', mp.nstr(STATS['minpivot'], 5) if STATS['minpivot'] is not None else None,
          'largest membership/kernel residual', mp.nstr(STATS['maxresid'], 5))
