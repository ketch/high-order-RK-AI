"""Exact test modulo a prime of everything in the two halves that is an identity: with random parameters and roots in the prime field every
overdetermined linear system of Lemma A must be solvable, sigma must vanish at equal nodes, and the dimensions and supports must be as claimed.
python3 modp.py  (no arguments)"""
import random, time
from stages import *
t0 = time.time()
def poly_mod(f, g, P):
    f = f[:]
    i = pow(g[-1], -1, P)
    while len(f) >= len(g):
        q = f[-1]*i % P
        if q:
            for k in range(len(g)): f[len(f)-len(g)+k] = (f[len(f)-len(g)+k]-q*g[k]) % P
        f.pop()
    while f and f[-1] == 0: f.pop()
    return f
def gcd(f, g, P):
    while g: f, g = g, poly_mod(f, g, P)
    return f
def mulm(f, g, m, P):
    r = [0]*(len(f)+len(g)-1) if f and g else []
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = (r[i+j]+a*b) % P
    return poly_mod(r, m, P)
def trim(f, P):
    f = [x.v if isinstance(x, El) else x % P for x in f]
    while f and f[-1] == 0: f.pop()
    return f
def roots(f, P):
    """roots in F_P (distinct)"""
    f = trim(f, P)
    if len(f) < 2: return []
    def pwr(b, n, m):
        r = [1]
        while n:
            if n & 1: r = mulm(r, b, m, P)
            b = mulm(b, b, m, P); n >>= 1
        return r
    if len(f) == 2: return [-f[0]*pow(f[1], -1, P) % P]
    x = pwr([0, 1], P, f) if len(f) > 2 else []; x = x+[0]*(2-len(x)); x[1] = (x[1]-1) % P; g = gcd(f, trim(x, P), P) if trim(x, P) else f; out = []
    def split(g):
        if len(g) < 2: return
        if len(g) == 2: out.append(-g[0]*pow(g[1], -1, P) % P); return
        while True:
            a = pwr([random.randrange(P), 1], (P-1)//2, g); a = a+[0]*(1-len(a)); a[0] = (a[0]-1) % P; a = trim(a, P); d = gcd(g, a, P) if a else g
            if 1 < len(d) < len(g): break
        split(d); q = []; r = g[:]; i = pow(d[-1], -1, P)
        while len(r) >= len(d):
            c = r[-1]*i % P; q.append(c)
            for k in range(len(d)): r[len(r)-len(d)+k] = (r[len(r)-len(d)+k]-c*d[k]) % P
            r.pop()
        split(q[::-1])
    split(g); return sorted(set(out))
def sqrt_(K):
    def f(x):
        r = roots([-x, K.num(0), K.num(1)], K.P)
        if not r: raise ArithmeticError('no square root')
        return K.num(r[0])
    return f
def opening_numbers(K, k):
    """e from nu_7(v0) = 0; x8: another root of v0(x)h(1) = h(x)v0(1)"""
    u, h, w = v0_parts(k); n7 = nu7(k, 10); e = -ap(n7, [0, K.num(1)])/ap(n7, w); e2 = (72*k*k*k-108*k*k+12*k+12)/(6*k*k*k*k-10*k*k*k+3*k*k); assert K.is0(e-e2), 'formula for e'
    v = com((1, [K.num(0), K.num(1)]), (e, w)); one = K.num(1); f = com((ev(h, one), v), (-ev(v, one), h)); r = [x for x in roots(f, K.P) if x not in (0, 1, k.v)]; return e, v, [K.num(x) for x in r]
def support(K, F, n): return sorted(i+1 for i in range(n) if any(not K.is0(v[i]) for v in F))
def report(K, H, name, top):
    n = len(H.c); H.words(top); print('  %s: %d stages; dim F_2..F_%d = %s; support of F_2 %s, F_4 %s, F_8 %s' % (name, n, top, [K.rank(H.F[j]) for j in range(2, top+1)], support(K, H.F[2], n), support(K, H.F[4], n), support(K, H.F[8], n)))
    for o, r, f in H.rows:                                                        # every row annihilates the defects of its order
        if 2 <= o <= top: assert all(K.is0(ap(r+[K.num(0)]*(n-len(r)), v)) for v in H.F[o])
def bad_k(P):
    """all k in F_P for which J^2 v0 and J^3 v0 have a common zero other than 0: roots of the resultant, interpolated in k"""
    K = Fp(P); pts = []
    for i in range(2, 60):
        k = K.num(i); u, h, w = v0_parts(k); v = com((6*k*k*k*k-10*k*k*k+3*k*k, [K.num(0), K.num(1)]), (72*k*k*k-108*k*k+12*k+12, w)); f, g = J(J(v))[3:], J(J(J(v)))[4:]; n, m = len(f)-1, len(g)-1
        M = [[0]*i_+f[::-1]+[0]*(m-1-i_) for i_ in range(m)]+[[0]*i_+g[::-1]+[0]*(n-1-i_) for i_ in range(n)]; T = [[K.num(x).v for x in r] for r in M]; d = 1
        for c in range(n+m):
            q = next((r for r in range(c, n+m) if T[r][c]), None)
            if q is None: d = 0; break
            if q != c: T[c], T[q] = T[q], T[c]; d = -d
            d = d*T[c][c] % P; i_ = pow(T[c][c], -1, P)
            for r in range(c+1, n+m): z = T[r][c]*i_ % P; T[r] = [(x-z*y) % P for x, y in zip(T[r], T[c])]
        pts.append((k, K.num(d)))
    C = K.solve([pw(k, len(pts)-1) for k, d in pts], [[d] for k, d in pts]); f = trim([r[0] for r in C], P); assert len(f) < len(pts)-5; return roots(f, P)
def left_T(seed, count=3):
    """order 18: k such that Jom and J^2 om have a common zero x1 != 0; random primes near 2^61"""
    import sympy; random.seed(seed); done = 0; tried = 0
    while done < count:
        P = sympy.nextprime(random.randrange(1 << 60, 1 << 61)); K = Fp(P); rnd = lambda: K.num(random.randrange(2, P)); tried += 1
        for kk in bad_k(P):
            k = K.num(kk)
            try: e, v, x8 = opening_numbers(K, k)
            except ValueError: continue
            j, G = trim(J(J(v))[3:], P), trim(J(J(J(v)))[4:], P); d = gcd(j, G, P); x1 = roots(d, P); x2 = [K.num(x) for x in roots(G, P) if x not in x1]
            if len(d) != 2 or not x2 or not x8: continue
            for _ in range(20):
                try: H = left18(K, k, e, x8[0], rnd(), [K.num(x1[0]), x2[0], rnd(), rnd()], rnd(), sqrt_(K)); break
                except ArithmeticError: continue
            else: continue
            report(K, H, "T' (order 18), prime %d, x1 is c12 or c13: %s" % (P, x1[0] in (H.c[11].v, H.c[12].v)), 8); done += 1; break
    print('  primes tried: %d' % tried)
def left_S(seed, P=(1 << 61)-1, change=0):
    random.seed(seed); K = Fp(P); rnd = lambda: K.num(random.randrange(2, P))
    while True:
        k = rnd(); e, v, x8 = opening_numbers(K, k); G = trim(J(J(J(v))), P); x = [K.num(a) for a in roots(G, P) if a]
        if not x8 or len(x) < 2: continue
        xs = x[:2]+[rnd(), rnd(), rnd()]; om = J(v); D = data19(K, v, om, xs); s = D['s']
        # nu_22 = f(y) + sum rho_j f(x_j) kills JL and (t-y)L, L = p P_3 + <T>
        p = [K.num(0), K.num(1)]
        for a in xs: p = tm(p, a)
        T = [K.num(0)]+[r[0] for r in K.solve([pw(a, 5)[1:] for a in xs], [[a] for a in s])]; L = [T, p, sh(p), sh(p, 2), sh(p, 3)]; M = [[ev(J(f), a) for a in xs] for f in L]
        # rho(y): linear in the values (Jf)(y); the last condition is a polynomial in y, interpolated
        Mi = K.solve(M, [[int(i == j) for j in range(5)] for i in range(5)]); ga = [sum((Mi[a][i]*(xs[a])*s[a] for a in range(5)), K.num(0)) for i in range(5)]; gb = [sum((Mi[a][i]*s[a] for a in range(5)), K.num(0)) for i in range(5)]
        f = com(*[(g, J(l)) for g, l in zip(ga, L)], *[(-g, sh(J(l))) for g, l in zip(gb, L)]); ys = [a for a in roots(f, P) if a and a not in [b.v for b in xs]]
        if not ys: continue
        y = K.num(ys[0]); rho = [-sum((Mi[a][i]*ev(J(L[i]), y) for i in range(5)), K.num(0)) for a in range(5)]
        if change: s[change-1] = s[change-1]+1
        try: H = left19(K, k, e, x8[0], rnd(), rnd(), rnd(), xs, D, sqrt_(K), y, rho)
        except ArithmeticError: continue
        print('  degree of the polynomial for y5 after division by t prod(t-x_j): %d' % (len(trim(f, P))-1-6-(1 if trim(f, P)[1] == 0 else 0)))
        report(K, H, "S'' and stage 22 (order 19), prime 2^61-1", 9); U = [f for o, r, f in H.rows if o >= 9]; print('  kernel of the rows of order >= 9 in P_9: dimension', 10-K.rank([f[:10] for f in U])); return
def right(seed, P=(1 << 61)-1):
    random.seed(seed); K = Fp(P); rnd = lambda: K.num(random.randrange(2, P))
    while True:
        try: H = right17(K, rnd(), [rnd() for _ in range(7)], rnd(), [rnd() for _ in range(3)], [rnd() for _ in range(4)], sqrt_(K)); break
        except ArithmeticError: continue
    report(K, H, "right half 1'..17' with random X, r3, r4", 8); print('  kernel of the rows of order >= 8 in P_8: dimension', 9-K.rank([f[:9] for o, r, f in H.rows if o >= 8]))
    th = rnd(); H.mix45(th); report(K, H, 'the same after mixing 4\' and 5\'', 8)
left_T(1)
for s in (1, 2, 3): left_S(s)
for s in (1, 2, 3): right(s)
for i in (2, 3, 4, 5):
    try: left_S(1, change=i); print('control failed')
    except AssertionError as ex: print('control: s_%d changed by 1: %s' % (i, ex))
print('time %.1f s' % (time.time()-t0))
