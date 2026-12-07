"""Structural test of realization/order13/PROOF.md on objects that exist.  Run: python3 structure.py
(1) Order 9, 12 stages, field with 139^2 elements (../order9/tableau_F139sq.txt).  Everything in the proof has an analogue
    there, with all degrees lowered by 1 or 2:
      dim F_4 = dim Fh_4 = 3; V on stages 2..5 (value at x), X on stages 8..11 (value at x');
      y in E_4 (NO multiple of the end column) zero on stages 1..7, polynomial theta*T, T in P_2;  v in Eh_3 zero on 8..12, weight (sigma^2)';
      (E3') <sigma theta T r> = 0 on P_2;  (E1') <sigma^2 theta^2> = 0;  (E2') kernel of P_3 for t(1-t) vanishes at (x,x').
    The elimination is not tested by order 9: there (E2') and (E3') coincide (checked below).
(2) Openings with dim F_6 = 6 (generator typeB of ../../order12/h0_openings.py, own linear algebra): polynomials of the words of
    length <= 5 (<= 4) that vanish on stages 1..8 are exactly (theta^2 P_2)' (exactly multiples of (theta^3)'')."""
import os, io, contextlib, importlib.util
here = os.path.dirname(os.path.abspath(__file__))

class Fld:                                   # F_p[r]/(r^2 - m); elements are pairs
    def __init__(s, p, m): s.p, s.m = p, m; s.z, s.o = (0, 0), (1, 0)
    def i(s, n): return (n % s.p, 0)
    def add(s, a, b): return ((a[0]+b[0]) % s.p, (a[1]+b[1]) % s.p)
    def neg(s, a): return (-a[0] % s.p, -a[1] % s.p)
    def sub(s, a, b): return s.add(a, s.neg(b))
    def mul(s, a, b): return ((a[0]*b[0]+s.m*a[1]*b[1]) % s.p, (a[0]*b[1]+a[1]*b[0]) % s.p)
    def inv(s, a): n = pow(a[0]*a[0]-s.m*a[1]*a[1], -1, s.p); return (a[0]*n % s.p, -a[1]*n % s.p)
    def dot(s, u, v):
        r = s.z
        for a, b in zip(u, v): r = s.add(r, s.mul(a, b))
        return r
    def null(s, M, n):                        # basis of {v : M v = 0}
        M = [list(r) for r in M]; piv = []; k = 0
        for c in range(n):
            i = next((i for i in range(k, len(M)) if M[i][c] != s.z), None)
            if i is None: continue
            M[k], M[i] = M[i], M[k]; w = s.inv(M[k][c]); M[k] = [s.mul(w, a) for a in M[k]]
            for j in range(len(M)):
                if j != k and M[j][c] != s.z:
                    f = M[j][c]; M[j] = [s.sub(a, s.mul(f, b)) for a, b in zip(M[j], M[k])]
            piv.append(c); k += 1
        out = []
        for c in range(n):
            if c in piv: continue
            v = [s.z]*n; v[c] = s.o
            for r, q in zip(M, piv): v[q] = s.neg(r[c])
            out.append(v)
        return out
    def rank(s, M): return len(M[0])-len(s.null(M, len(M[0]))) if M else 0
    def comb(s, co, vecs):
        r = [s.z]*len(vecs[0])
        for a, v in zip(co, vecs): r = [s.add(x, s.mul(a, y)) for x, y in zip(r, v)]
        return r
    # polynomials in t, lists of coefficients
    def pmul(s, f, g):
        r = [s.z]*(len(f)+len(g)-1)
        for i, a in enumerate(f):
            for j, b in enumerate(g): r[i+j] = s.add(r[i+j], s.mul(a, b))
        return r
    def J(s, f): return [s.z]+[s.mul(a, s.inv(s.i(k+1))) for k, a in enumerate(f)]
    def ev(s, f, x):
        r = s.z
        for a in reversed(f): r = s.add(s.mul(r, x), a)
        return r
    def Js(s, f): g = s.J(f); h = [s.neg(a) for a in g]; h[0] = s.add(h[0], s.ev(g, s.o)); return h
    def d(s, f): return [s.mul(s.i(k), a) for k, a in enumerate(f)][1:]
    def I(s, f): return s.ev(s.J(f), s.o)

def allwords(K, act, start, polstart, ops, L):   # all words of length <= L applied to (vector, polynomial)
    lev = [(start, polstart)]; out = list(lev)
    for _ in range(L):
        lev = [(m(v), o(f)) for v, f in lev for m, o in zip(act, ops)]; out += lev
    return out
pad = lambda K, f, n: list(f)+[K.z]*(n-len(f))

def order9():
    K = Fld(139, -5); n, p = 12, 9; assert pow(-5 % 139, 69, 139) == 138
    A = [[K.z]*n for _ in range(n)]; b = [K.z]*n
    for l in open(here+'/../order9/tableau_F139sq.txt'):
        l = l.split()
        if not l or l[0][0] == '#': continue
        if l[0] == 'a': A[int(l[1])-1][int(l[2])-1] = (int(l[3]) % 139, int(l[4]) % 139)
        else: assert l[0] == 'b'; b[int(l[1])-1] = (int(l[2]) % 139, int(l[3]) % 139)
    assert all(A[i][j] == K.z for i in range(n) for j in range(i, n))
    At = [list(c) for c in zip(*A)]; eta = [K.o]*n; c = [K.dot(r, eta) for r in A]
    cA = lambda v: [K.dot(r, v) for r in A]; cC = lambda v: [K.mul(a, x) for a, x in zip(c, v)]
    rA = lambda v: [K.dot(r, v) for r in At]
    mt = lambda f: [K.z]+list(f)
    E = lambda k: allwords(K, (cA, cC), eta, [K.o], (K.J, mt), k)
    Eh = lambda k: allwords(K, (rA, cC), b, [K.o], (K.Js, mt), k)
    for v, f in E(p-1): assert K.dot(b, v) == K.I(f)                      # order conditions, length <= 8
    h = [K.sub(x, K.sub(y, z)) for x, y, z in zip(rA(b), b, cC(b))]; assert all(a == K.z for a in h)
    def defects(W, k):
        co = K.null([[pad(K, f, k+1)[i] for _, f in W] for i in range(k+1)], len(W)); B = [K.comb(a, [v for v, _ in W]) for a in co]
        return B
    F = {k: defects(E(k), k) for k in (2, 3, 4)}; Fh = {k: defects(Eh(k), k) for k in (2, 3, 4)}
    print('order 9: dims F_2..F_4', [K.rank(F[k]) for k in F], ' Fh_2..Fh_4', [K.rank(Fh[k]) for k in Fh])
    assert K.rank([v for v, _ in E(4)]) == 8 and K.rank([v for v, _ in Eh(3)]) == 6
    def on(defs, stages):                                                   # vectors on `stages` orthogonal to defs
        B = K.null([[d_[i] for i in stages] for d_ in defs], len(stages)); out = []
        for w in B:
            v = [K.z]*n
            for i, a in zip(stages, w): v[i] = a
            out.append(v)
        return out
    V, = on(F[4], range(1, 5)); X, = on(Fh[4], range(7, 11)); x, x1 = c[3], c[7]
    assert c[3] == c[4] and c[7] == c[8]
    s0 = K.mul(K.dot(V, cC(eta)), K.inv(x)); V = [K.mul(K.inv(s0), a) for a in V]
    u = [K.sub(a, d_) for a, d_ in zip(b, cC(b))]; s0 = K.mul(K.dot(u, X), K.inv(K.sub(K.o, x1))); X = [K.mul(K.inv(s0), a) for a in X]
    for v, f in E(4):                                                      # (1) on all words with P(0)=0
        if K.ev(f, K.z) == K.z: assert K.dot(V, v) == K.ev(f, x)
    W = Eh(4)
    for co in K.null([[K.ev(f, K.o) for _, f in W]], len(W)):              # (2) on a basis of rows with psi(1)=0
        assert K.dot(K.comb(co, [v for v, _ in W]), X) == K.ev(K.comb(co, [pad(K, f, 5) for _, f in W]), x1)
    def late(W, k, zero):                                                  # vectors in the span of W vanishing at `zero`, with polynomials
        cos = K.null([[v[i] for v, _ in W] for i in zero], len(W))
        pairs = [K.comb(a, [list(v)+pad(K, f, k+1) for v, f in W]) for a in cos]
        piv = []
        for r in pairs:
            if K.rank(piv+[r]) > len(piv): piv.append(r)
        return [(r[:n], r[n:]) for r in piv]
    th = [K.z, K.neg(x), K.o]; sg = [K.neg(x1), K.add(K.o, x1), K.neg(K.o)]
    (y, H), = late(E(4), 4, range(0, 7))                                   # y in E_4 itself, no end column
    assert any(a != K.z for a in H) and H[0] == K.z and K.ev(H, x) == K.z
    print('  y in E_4 on stages', [i+1 for i in range(n) if y[i] != K.z], '(stage 12 allowed)')
    (v, om), = late(Eh(3), 3, range(7, 12)); s2 = K.d(K.pmul(sg, sg)); assert K.rank([om, s2]) == 1 and any(a != K.z for a in om)
    (z, Z), = late(E(3), 3, range(0, 5)); assert K.rank([Z, K.d(K.pmul(th, th))]) == 1
    for (w, f) in ((y, H), (cA(y), K.J(H)), (cC(y), mt(H))): assert K.dot(v, w) == K.z == K.I(K.pmul(om, f))
    assert K.dot(v, cA(cA(y))) == K.z != K.I(K.pmul(om, K.J(K.J(H))))      # control: length 3+2+4 = 9 > p-1, the pairing fails
    # E3': H = theta T, <sigma theta T r> = <sigma H r> = 0
    sH = K.pmul(sg, H); assert all(K.I([K.z]*i+sH) == K.z for i in range(3))
    M = [[K.I([K.z]*(i+j)+K.pmul(sg, th)) for j in range(3)] for i in range(3)]; assert K.rank(M) == 2
    # E1': v A^2 z = 0
    assert K.dot(v, cA(cA(z))) == K.z and K.I(K.pmul(K.pmul(sg, sg), K.pmul(th, th))) == K.z
    # E2': X = x0 + nu e, x0 in E_4, polynomial tQ, Q = (1-x')k(.,x'), k(x,x')=0
    e = [K.z]*(n-1)+[K.o]; W = E(4)
    sol = K.null([[v_[i] for v_, _ in W]+[e[i], K.neg(X[i])] for i in range(n)], len(W)+2); s_ = next(r for r in sol if r[-1] != K.z)
    iv = K.inv(s_[-1]); tQ = K.comb([K.mul(iv, a) for a in s_[:len(W)]], [pad(K, f, 5) for _, f in W]); assert tQ[0] == K.z
    for k in range(4):
        assert K.I(K.pmul(K.pmul([K.o, K.neg(K.o)], tQ), [K.z]*k+[K.o])) == K.mul(K.sub(K.o, x1), K.ev([K.z]*k+[K.o], x1))
    assert K.dot(V, X) == K.z and K.ev(tQ, x) == K.z
    print('  all analogues of Sections 2-4 hold in the field, including (E1), (E2), (E3)')

def coincide9():
    """At order 9 the equations (E2') and (E3') are the same polynomial up to a factor, so order 9 has only two independent equations
    (with common zeros over the algebraic closure of Q) and does not test the elimination of order 13."""
    from sympy import symbols, Matrix, Rational as R, expand, integrate, Poly, groebner
    t, X, Y = symbols('t X Y'); I = lambda f: expand(integrate(expand(f), (t, 0, 1)))
    ph = t*(t-X)*(1-t)*(t-Y); e1 = I(ph**2); e3 = Poly(expand(Matrix(3, 3, lambda i, j: I(ph*t**(i+j))).det()), X, Y)
    Gi = Matrix(4, 4, lambda i, j: R(1, (i+j+2)*(i+j+3))).inv(); e2 = Poly(expand(sum(Gi[i, j]*X**i*Y**j for i in range(4) for j in range(4))), X, Y)
    assert (e2*e3.LC()-e3*e2.LC()).is_zero and groebner([e1, e2.as_expr()], X, Y, order='grevlex').exprs != [1]
    print("order 9: (E2') and (E3') are proportional; with (E1') they have common zeros in characteristic 0")

def openings():
    sp = importlib.util.spec_from_file_location('h0o', here+'/../../order12/h0_openings.py'); m = importlib.util.module_from_spec(sp)
    with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(m)
    got = []; m.test = lambda MA, MC, m1, ranks, name: got.append((MA, MC, m1))
    for _ in range(3): m.typeB()
    K = Fld(m.P, 0)
    for MA, MC, m1 in got:                                                # stages 2..8, x = 1
        A, C = ([[K.i(a) for a in r] for r in M] for M in (MA, MC)); act = [lambda v, M=M: [K.dot(r, v) for r in M] for M in (A, C)]
        for L in (5, 4):
            W = allwords(K, act, [K.i(a) for a in m1], [K.z, K.o], (K.J, lambda f: [K.z]+list(f)), L-1)
            co = K.null([[v[i] for v, _ in W] for i in range(7)], len(W)); pols = [K.comb(a, [pad(K, f, L+1) for _, f in W]) for a in co]
            th = [K.z, K.neg(K.o), K.o]; t2 = K.pmul(th, th)
            want = [K.d([K.z]*i+t2)+[K.z]*(2-i) for i in range(3)] if L == 5 else [K.d(K.d(K.pmul(t2, th)))]
            r = K.rank(pols); assert r == len(want) and K.rank(pols+want) == r
        print('opening with dim F_6 = 6: late words of length <= 5 have polynomials (theta^2 P_2)\', of length <= 4 multiples of (theta^3)\'\'')
order9(); coincide9(); openings(); print('all assertions hold')
