"""Claim (B), opening [X]: own exact arithmetic (flint polynomials over Q) in Q[k]/(quintic) [T]/(T^2-disc). All 1023 words, no rank decisions. usage: open21.py OPENING.json"""
import sys, json
from flint import fmpq_poly as P, fmpq, fmpz
m = P([48, -346, 72, 723, -738, 216]); D = json.load(open(sys.argv[1])); q = lambda s: (lambda a, _, b: fmpq(int(a), int(b or 1)))(*s.partition('/')); pol = lambda l: P([q(s) for s in l]); disc = pol(D['disc'][0]); assert not D['disc'][1]
print('quintic irreducible over Q:', len(m.numer().factor()[1]) == 1 and m.numer().factor()[1][0][1] == 1)
class E:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=P([0])): s.a, s.b = a, b
    def __add__(s, o): return E(s.a+o.a, s.b+o.b)
    def __sub__(s, o): return E(s.a-o.a, s.b-o.b)
    def __mul__(s, o): return E((s.a*o.a+(s.b*o.b % m)*disc) % m, (s.a*o.b+s.b*o.a) % m)
    def sc(s, r): return E(s.a*r, s.b*r)
    def zero(s): return s.a == 0 and s.b == 0
conv = lambda t: E(pol(t[0]) % m, pol(t[1]) % m); O = E(P([0])); I = E(P([1]))
A = [[conv(x) for x in r] for r in D['A']]; c = [conv(x) for x in D['c']]; z = [conv(x) for x in D['z']]; rows = [(o, [conv(x) for x in f], [conv(x) for x in r]) for o, f, r in D['rows']]; n = len(c)
def dot(a, b):
    s = O
    for x, y in zip(a, b):
        if not x.zero() and not y.zero(): s = s+x*y
    return s
# norm of disc from Q(k) to Q: determinant of multiplication; if it is not a square, disc is not a square in Q(k)
from flint import fmpq_mat
M = fmpq_mat([[((disc*P([0]*i+[1])) % m)[j] for j in range(5)] for i in range(5)]); N = M.det(); sq = lambda x: x > 0 and fmpz(x.p).is_square() if hasattr(fmpz, 'is_square') else (x > 0 and fmpz(x.p).isqrt()**2 == x.p and fmpz(x.q).isqrt()**2 == x.q)
print('norm of disc is positive:', N > 0, '; a square in Q:', (N > 0 and fmpz(N.p).isqrt()**2 == N.p and fmpz(N.q).isqrt()**2 == N.q), '(not a square => Q(k)[T] is a field)')
print('stages', n, '; strictly lower triangular:', all(A[i][j].zero() for i in range(n) for j in range(i, n)), '; A z = C z:', all((dot(A[i], z)-c[i]*z[i]).zero() for i in range(n)))
print('rows (order):', [o for o, f, r in rows]); W = [(z, fmpq(1))]; ok = True; cnt = 0; nxt = 0
for h in range(10):
    for v, w in W:
        cnt += 1
        for o, f, r in rows:
            if o >= h: ok &= (dot(r, v)-f[h].sc(w)).zero()
    if h < 9: W = [t for v, w in W for t in (([dot(A[i][:i], v) for i in range(n)], w/(h+1)), ([a*b for a, b in zip(c, v)], w))]
    print('  length', h, 'words', 2**h, 'all rows of order >= length exact so far:', ok, flush=True)
print('words tested:', cnt)
# kernels: v0, u, b from the formulas; U(7), U(8), U(9)
k = E(P([0, 1])); R = lambda a, b=1: E(P([fmpq(a, b)]))
def inv(x):
    g = x; nrm = (x.a*x.a-((x.b*x.b) % m)*disc) % m; gg, s, t = nrm.xgcd(m); assert gg == 1; return E(x.a, P([0])-x.b)*E(s % m)
pm = lambda f, g: [sum((f[i]*g[l-i] for i in range(len(f)) if 0 <= l-i < len(g)), O) for l in range(len(f)+len(g)-1)]; J = lambda f: [O]+[x.sc(fmpq(1, i+1)) for i, x in enumerate(f)]; S = lambda f: [O]+f
lin = lambda *s: [sum((cc*f[i] for cc, f in s if i < len(f)), O) for i in range(max(len(f) for _, f in s))]
h = J(pm([O, R(1, 2), R(-3, 2), R(1)], [O-k, R(1)])); k2 = k*k; e = ((k2*k).sc(72)-k2.sc(108)+k.sc(12)+R(12))*inv((k2*k2).sc(6)-(k2*k).sc(10)+k2.sc(3)); v0 = [O, R(1)]+[(e*h[j]).sc(fmpq(1, j-1)) for j in range(2, 6)]
def solve(M_, b):
    T = [list(r)+[x] for r, x in zip(M_, b)]; n_ = len(M_[0]); piv = []
    for j in range(n_):
        i = next((i for i in range(len(piv), len(T)) if not T[i][j].zero()), None)
        if i is None: continue
        r = len(piv); T[r], T[i] = T[i], T[r]; p = inv(T[r][j]); T[r] = [x*p for x in T[r]]
        for l in range(len(T)):
            if l != r and not T[l][j].zero(): f = T[l][j]; T[l] = [x-f*y for x, y in zip(T[l], T[r])]
        piv.append(j)
    return piv, [T[i][-1] for i in range(len(piv))], all(T[i][-1].zero() for i in range(len(piv), len(T)))
om = J(v0); u = J(om); a = lin((R(1), S(v0)), (R(-2), om)); Ls = [S(a), a, u, S(u), J(u)]; tgt = S(S(a)); piv, x, cons = solve([[f[j] if j < len(f) else O for f in Ls] for j in range(9)], [O-(tgt[j] if j < len(tgt) else O) for j in range(9)])
print('s^2 a in <s a, a, u, s u, J u>, a = s v0 - 2 om: rank', len(piv), 'consistent (all 9 coefficients):', cons); g = [x[1], x[0], R(1)]; b = pm(g, v0); L0, L1, L2 = x[0].sc(2)-x[2], R(4)-x[3], R(-4)-x[4]
d_ = lin((R(1), S(b)), (R(-2), J(b)), (O-L0, u), (O-L1, S(u)), (O-L2, J(u))); print('s b - 2 J b = L0 u + L1 s u + L2 J u:', all(t.zero() for t in d_)); P_ = O-x[0]; print('discriminant of g equals disc:', ((P_*P_-x[1].sc(4))-E(disc)).zero())
B8 = [u, S(u), J(u), b, J(b)]
for j, ps in ((7, [u, b]), (8, B8), (9, B8+[J(f) for f in B8]+[S(f) for f in B8])):
    use = [f for o, f, r in rows if o >= j]; kill = all(dot(f[:j+1], p).zero() for f in use for p in ps); rk = len(solve([[f[i] for f in use] for i in range(j+1)], [O]*(j+1))[0]); rp = len(solve([[p[i] if i < len(p) else O for p in ps] for i in range(j+1)], [O]*(j+1))[0])
    print('U(%d): %d rows of order >= %d, rank %d, kernel dimension %d; the listed polynomials are killed: %s, their rank: %d' % (j, len(use), j, rk, j+1-rk, kill, rp))
