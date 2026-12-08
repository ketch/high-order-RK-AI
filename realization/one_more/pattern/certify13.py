"""Krawczyk test (interval arithmetic) for the symmetric reduced system of order 13 with 22 stages.
Variables: c,x6,x7,x8,s8,x9,x10,x11,s11 (nine).  Equations (seven): the 6th condition for the functional of stage 9 (the first five define it), and
B(U_6,U_6) = 0 (six), B(f,g) = <f(1-t)g(t)>.  Two variables are fixed at rational (60-digit) values.  Only + - * / with fixed pivots.
A functional of a move = N0 + s N1 + (gauge), N = null space basis with fixed free columns.  python3 certify13.py theta13.txt   (theta13.txt: the parameters of build13.left for methods/cat13_s22.txt)"""
import sys, numpy as np, mpmath as mp
from mpmath import iv
mp.mp.dps = 70; iv.dps = 70
class D:
    """value and gradient, entries mpf or interval"""
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __add__(s, o): return D(s.v+o.v, [a+b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v+o, s.g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, [-a for a in s.g])
    def __sub__(s, o): return s+(-o)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o): return D(s.v*o.v, [s.v*b+o.v*a for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v*o, [a*o for a in s.g])
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, D): return D(s.v/o, [a/o for a in s.g])
        q = s.v/o.v; return D(q, [(a-q*b)/o.v for a, b in zip(s.g, o.g)])
FOUND = []; PIV = []          # pivot record: filled in the first (midpoint) run, reused afterwards
class Run:
    def __init__(s, rec): s.rec, s.k = rec, 0
    def null(s, M, n):
        """null space basis of the rows M (full rank assumed; a pivot interval containing 0 raises)"""
        M = [list(r) for r in M]; R = []; piv = []
        for step in range(len(M)):
            if s.rec: i, j = max(((i, j) for i in range(len(M)) for j in range(n) if j not in piv), key=lambda t: abs(val(M[t[0]][t[1]]))); PIV.append((i, j))
            else: i, j = PIV[s.k]; s.k += 1
            r = M.pop(i); p = r[j]; chk(p); r = [x/p for x in r]
            M = [[x-m[j]*y for x, y in zip(m, r)] for m in M]; R = [[x-m[j]*y for x, y in zip(m, r)] for m in R]; R.append(r); piv.append(j)
        out = []
        for j in range(n):
            if j not in piv: out.append([(-R[piv.index(k)][j]) if k in piv else (1 if k == j else 0) for k in range(n)])
        return out
def val(x): x = x.v if isinstance(x, D) else x; return mp.mpf(x.mid) if hasattr(x, 'mid') else mp.mpf(x)
def chk(p):
    p = p.v
    if hasattr(p, 'a') and not isinstance(p, mp.mpf):
        if p.a <= 0 <= p.b: raise ZeroDivisionError('pivot interval contains 0')
    elif p == 0: raise ZeroDivisionError
TARGET = None     # record mode only: known functionals (stage 8, stage 11), from which s8 and s11 are computed
def system(X, rec, Q):
    """Q(a,b): the rational number a/b in the arithmetic used"""
    c, x6, x7, x8, s8, x9, x10, x11, s11 = X; run = Run(rec); F = []
    def pw(x, k): r = x; [r := r*x for _ in range(k-1)]; return r
    F.append((3, [pw(c, i+1)*Q(1, i+1) for i in range(1, 4)])); F.append((4, [pw(c, i) for i in range(1, 5)]))
    def U(j): M = fix([g[:j] for o, g in F if o >= j]); return run.null(M, j) if M else [[1 if a == b else 0 for a in range(j)] for b in range(j)]
    J = lambda v: [0]+[v[i]*Q(1, i+2) for i in range(len(v))]
    def tx(v, x): n = len(v); return [(v[i-1] if i else 0)-(x*v[i] if i < n else 0) for i in range(n+1)]
    def adm(j, x): u = U(j-1); return [J(v) for v in u]+[tx(v, x) for v in u]
    zero = c*0
    fix = lambda M: [[x if isinstance(x, D) else zero+x for x in r] for r in M]
    dt = lambda a, b: sum((x*y for x, y in zip(a, b)), zero)
    def add(j, x, s=None):
        """admissible functionals modulo the old ones of order >= j: the new one is also required to vanish at fixed coordinates (gauge)"""
        M = fix(adm(j, x)); old = [g[:j] for o, g in F if o >= j]; N = run.null(M, j)          # contains span(old)
        # remove old directions: combination of N killing len(old) fixed random linear forms
        if old:
            L = [[int(v) for v in r] for r in np.random.default_rng(j+len(old)).integers(-9, 10, size=(len(old), j))]; co = run.null(fix([[dt(n, l) for n in N] for l in L]), len(N))
            N = [[dt(q, col) for col in zip(*N)] for q in co]
        assert len(N) == (1 if s is None else 2), (j, len(N))
        if rec and s is not None:
            g = TARGET[j]; k0 = len(PIV); u = fix(U(j)); del PIV[k0:]; a0, a1, gt = [[dt(u_, [zero+q if not isinstance(q, D) else q for q in w]).v for u_ in u] for w in (N[0], N[1], g)]
            # gt = k a0 + l a1, s = l/k (least squares, consistent)
            M = mp.matrix([[mp.fsum(x*x for x in a0), mp.fsum(x*y for x, y in zip(a0, a1))], [mp.fsum(x*y for x, y in zip(a0, a1)), mp.fsum(x*x for x in a1)]])
            k = mp.lu_solve(M, mp.matrix([mp.fsum(x*y for x, y in zip(a0, gt)), mp.fsum(x*y for x, y in zip(a1, gt))])); rr = max(abs(g_-k[0]*x-k[1]*y_) for g_, x, y_ in zip(gt, a0, a1)); assert rr < mp.mpf(10)**(-40), rr
            s = zero+k[1]/k[0]; FOUND.append(s.v)
        N = fix(N); F.append((j, N[0] if s is None else [a+s*b for a, b in zip(*N)]))
    eq = []
    add(4, x6); add(5, x7); add(5, x8, s8); M = fix(adm(6, x9)); nu = run.null(M[:5], 6); assert len(nu) == 1; F.append((6, fix(nu)[0])); eq.append(dt(F[-1][1], M[5]))
    add(6, x10); add(6, x11, s11); u = fix(U(6)); assert len(u) == 3; assert U(5) == []      # five independent functionals of order >= 5 on tP_4: pivots exclude 0
    from math import factorial as f
    Gm = [[Q(f(i)*f(j), f(i+j+1)) for j in range(1, 7)] for i in range(1, 7)]; Gu = [[dt(v, r) for r in Gm] for v in u]
    return eq+[dt(u[a], Gu[b]) for a in range(3) for b in range(a+1)]
def evald(x, idx, arith, rec=False):
    if arith == 'mp': Q = lambda a, b: mp.mpf(a)/b; one, z = mp.mpf(1), mp.mpf(0)
    else: Q = lambda a, b: iv.mpf(a)/b; one, z = iv.mpf(1), iv.mpf(0)
    X = [D(v, [one if i == k else z for i in idx]) for k, v in enumerate(x)]; e = system(X, rec, Q); return [q.v for q in e], [q.g for q in e]
if __name__ == '__main__':
    import build13 as B
    th = [mp.mpf(q) for q in open(sys.argv[1]).read().split()]; o = B.left(th); mp.mp.dps = 70; nd = [q for _, q, _ in o.log]
    print('nodes of the half', [mp.nstr(q, 8) for q in nd[1:]]); TARGET = {5: o.log[5][2], 6: o.log[8][2]}
    x = [nd[1], nd[3], nd[4], nd[5], mp.mpf(1), nd[6], nd[7], nd[8], mp.mpf(1)]; v, _ = evald(x, range(9), 'mp', rec=True); x[4], x[8] = FOUND
    print('translated s8, s11', [mp.nstr(q, 8) for q in FOUND]); v, g = evald(x, range(9), 'mp'); print('equations at the translated point: max', mp.nstr(max(map(abs, v)), 3))
    sv = lambda idx: np.linalg.svd(np.array([[float(g[i][j]) for j in idx] for i in range(7)]))[1]
    import itertools
    idx = max(itertools.combinations(range(9), 7), key=lambda q: sv(q)[-1]); print('variables', idx, 'singular values %.2e .. %.2e' % (sv(idx)[0], sv(idx)[-1]))
    x = [mp.mpf(mp.nstr(q, 60)) for q in x]
    for _ in range(3):
        v, g = evald(x, idx, 'mp'); d = mp.lu_solve(mp.matrix(g), -mp.matrix(v))
        for k, i in enumerate(idx): x[i] += d[k]
    # Krawczyk: K = m - Y F(m) + (I - Y F'(X)) (X - m) inside the interior of X
    rad = mp.mpf(10)**(-40); v, g = evald(x, idx, 'mp'); Y = mp.inverse(mp.matrix(g)); ix = [iv.mpf(q) for q in x]; fm, _ = evald(ix, idx, 'iv'); box = [iv.mpf([q-rad, q+rad]) if i in idx else iv.mpf(q) for i, q in enumerate(x)]
    _, gb = evald(box, idx, 'iv'); ok = True; worst = 0
    for a in range(7):
        e = -sum((iv.mpf(Y[a, b])*fm[b] for b in range(7)), iv.mpf(0))
        for k in range(7): e += (iv.mpf(int(a == k))-sum((iv.mpf(Y[a, b])*gb[b][k] for b in range(7)), iv.mpf(0)))*iv.mpf([-rad, rad])
        m = max(abs(mp.mpf(e.a)), abs(mp.mpf(e.b))); worst = max(worst, m); ok = ok and m < rad
    print('Krawczyk: radius', mp.nstr(rad, 3), 'largest |K - m|', mp.nstr(worst, 3), 'CERTIFIED' if ok else 'FAILED'); assert ok
    nodes = [box[i] for i in (0, 1, 2, 3, 5, 6, 7)]+[box[0]/2, iv.mpf(0)]; refl = [1-q for q in nodes]
    dis = lambda p, q: not (p-q).a <= 0 <= (p-q).b
    assert all(dis(p, q) for p in nodes for q in refl), 'common node'; assert all(dis(nodes[i], nodes[j]) for i in range(9) for j in range(i)); print('certified: the nodes of the half are distinct (c counted once) and different from all reflected nodes; dim U_6 = 3, U_5 = 0')
