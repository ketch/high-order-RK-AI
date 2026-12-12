"""Own test of every statement of realization/order11/PROOF.md used in the count, on explicit realizations.
   python3 realizations.py levels | methods | reflect        (only file loaders are taken from ../lib.py; all linear algebra here is separate)
levels : exact (mod 2^61-1) tableaux with c != A1 and prescribed presence/absence of exceptional rows/columns, weights (1-t)^m, reduced to minimal realizations.
methods: stored methods (high precision), rows b A^m.      reflect: m = 0 reflections (A^T, I-C, b^T), so that the LEFT datum can have type 0."""
import sys, re, glob, random
from fractions import Fraction
import mpmath as mp
sys.path.insert(0, '..')
ROOT = '../../../'

class Mod:
    def __init__(s, P): s.P = P
    def c(s, x): return x.numerator*pow(x.denominator, -1, s.P) % s.P if isinstance(x, Fraction) else int(x) % s.P
    def red(s, x): return x % s.P
    def inv(s, x): return pow(x, -1, s.P)
    def zero(s, x): return x % s.P == 0
    size = staticmethod(lambda x: 1 if x else 0)
class MP:
    def __init__(s, tol): s.tol = mp.mpf(tol); s.lo, s.hi = mp.mpf(10)**9, mp.mpf(0)
    def c(s, x): return mp.mpf(x.numerator)/x.denominator if isinstance(x, Fraction) else mp.mpf(x)
    red = staticmethod(lambda x: x)
    inv = staticmethod(lambda x: 1/x)
    def zero(s, x):
        a = abs(x)
        if a < s.tol: s.hi = max(s.hi, a); return True
        s.lo = min(s.lo, a); return False
    size = staticmethod(abs)

def rref(K, rows, ncol=None):
    """reduced echelon form, pivots in the first ncol columns, full pivoting by size within a column; returns (rows, pivots, rest)"""
    R = [list(r) for r in rows]; piv = []; i = 0
    if not R: return [], [], []
    n = len(R[0]); ncol = n if ncol is None else ncol
    for j in range(ncol):
        if i == len(R): break
        b = max(range(i, len(R)), key=lambda k: K.size(R[k][j]))
        if K.zero(R[b][j]): continue
        R[i], R[b] = R[b], R[i]; v = K.inv(R[i][j]); R[i] = [K.red(v*x) for x in R[i]]
        for k in range(len(R)):
            if k != i and R[k][j] != 0: g = R[k][j]; R[k] = [K.red(x-g*y) for x, y in zip(R[k], R[i])]
        piv.append(j); i += 1
    return R[:i], piv, R[i:]
rank = lambda K, rows: len(rref(K, rows)[1]) if rows else 0
def nonzero(K, rows): return [r for r in rows if not all(K.zero(x) for x in r)]
def matvec(K, A, v): return [K.red(sum(a*x for a, x in zip(r, v) if a != 0)) for r in A]
T = lambda A: [list(r) for r in zip(*A)]
dot = lambda K, u, v: K.red(sum(a*b for a, b in zip(u, v)))

class Datum:
    def __init__(s, K, A, d, z, m):
        s.K, s.A, s.d, s.z, s.m, s.n = K, A, d, z, m, len(z)
        assert all(K.zero(A[i][j]) for i in range(s.n) for j in range(i, s.n))
    def Dv(s, v): return [s.K.red(a*b) for a, b in zip(s.d, v)]
    def closure(s):
        B = rref(s.K, [s.z])[0]
        while True:
            N = rref(s.K, B+[f(v) for v in B for f in (lambda v: matvec(s.K, s.A, v), s.Dv)])[0]
            if len(N) == len(B): return B
            B = N
    def spaces(s, kmax):
        """S_k as list of vectors (v | P), P of length kmax+1; returns f_k, e_k, Z_k = dim{P: (0,P) in S_k} and bases"""
        K, n = s.K, s.n; o = K.c(0); S = [list(s.z)+[K.c(1)]+[o]*kmax]; out = []
        for k in range(kmax+1):
            if k: S = rref(K, S+[matvec(K, s.A, r[:n])+[o]+[K.red(r[n+i]*K.c(Fraction(1, s.m+i+1))) for i in range(kmax)] for r in S]+[s.Dv(r[:n])+[o]+r[n:n+kmax] for r in S])[0]
            E, _, Z = rref(K, S, n); sw = [r[n:]+r[:n] for r in S]; Pp, pv, F = rref(K, sw, kmax+1)
            assert len(pv) == k+1; F = [r[kmax+1:] for r in nonzero(K, F)]; Z = nonzero(K, Z)
            assert len(F) == len(S)-k-1 and len(Z) == len(S)-len(E)
            out.append(dict(S=S, E=[r[:n] for r in E], F=F, f=len(F), e=len(E), z=len(Z), k=k))
        return out
    def exceptional(s):
        """rows lambda with lambda A = 0 = lambda D"""
        M = [list(s.A[i])+[s.d[i] if j == i else s.K.c(0) for j in range(s.n)]+[s.K.c(int(i == j)) for j in range(s.n)] for i in range(s.n)]
        return [r[2*s.n:] for r in rref(s.K, M, 2*s.n)[2]]

def reduce_span(K, A, d, z, b):
    """Section 1, subspace W = span of the w z: a C-eigenbasis of W with distinct first nonzero indices; returns the realization on W"""
    D = Datum(K, A, d, z, 0); W = D.closure(); n = len(z); blocks = []
    for x in d:
        if not any(K.zero(x-y) for y in blocks): blocks.append(x)
    bas = []
    for x in blocks:
        pr = [[v[i] if K.zero(d[i]-x) else K.c(0) for i in range(n)] for v in W]; R, pv, _ = rref(K, pr); bas += [(p, x, r) for p, r in zip(pv, R)]
    assert len(bas) == len(W) and len({p for p, _, _ in bas}) == len(bas)          # W is the sum of its eigenspaces; first indices distinct
    bas.sort(key=lambda t: t[0]); B = [r for _, _, r in bas]; N = len(B)
    def coords(v):
        M = T(B+[v]); R, pv, rest = rref(K, M, N); assert len(pv) == N and all(K.zero(r[N]) for r in rest); return [R[i][N] for i in range(N)]
    A2 = T([coords(matvec(K, A, v)) for v in B]); assert all(K.zero(A2[i][j]) for i in range(N) for j in range(i, N))
    A2 = [[A2[i][j] if j < i else K.c(0) for j in range(N)] for i in range(N)]
    return A2, [x for _, x, _ in bas], coords(z), [dot(K, b, v) for v in B]
flip = lambda A: [r[::-1] for r in T(A)[::-1]]
def minimal(K, A, d, z, b):
    A, d, z, b = reduce_span(K, A, d, z, b); A, d, b, z = reduce_span(K, flip(A), d[::-1], b[::-1], z[::-1])  # on the dual: quotient by W'
    return flip(A), d[::-1], z[::-1], b[::-1]

def conditions(K, A, d, z, b, m, p):
    """all 2^p - 1 word conditions; returns the largest residual"""
    n = len(z); L = [(list(z), 0, Fraction(1))]; worst = 0; fact = lambda k: 1 if k < 2 else k*fact(k-1)
    for l in range(p):
        for v, e, co in L: r = K.red(dot(K, b, v)-K.c(co*Fraction(fact(e), fact(m+e+1)))); worst = max(worst, abs(r))      # int t^e (1-t)^m/m! = e!/(m+e+1)!
        if l < p-1: L = [w for v, e, co in L for w in ((matvec(K, A, v), e+1, co/(e+1)), ([K.red(x*y) for x, y in zip(d, v)], e+1, co))]
    return worst

def check(name, K, A, d, z, b, m, p, red=True):
    s = len(z); r = conditions(K, A, d, z, b, m, p); assert (r == 0 if isinstance(K, Mod) else r < K.tol), r
    if red:
        A, d, z, b = minimal(K, A, d, z, b); r = conditions(K, A, d, z, b, m, p); assert (r == 0 if isinstance(K, Mod) else r < K.tol), r
    n = len(z); one = K.c(1); q = p//2
    L = Datum(K, A, d, z, 0); R = Datum(K, flip(A), [K.red(one-x) for x in d[::-1]], b[::-1], m)
    assert len(L.closure()) == n and len(R.closure()) == n                        # (M1), (M2) together
    km = p-1 if n < 40 else q+1; SL, SR = L.spaces(min(km, q+2)), R.spaces(min(km, q+2)); lam, u = L.exceptional(), R.exceptional(); assert len(lam) <= 1 and len(u) <= 1
    # (1) pairing on spanning sets, including weights
    mom = [[K.c(Fraction(1, 1)*sum(Fraction((-1)**i*_bin(a, i), 1)*_beta(i+c, m) for i in range(a+1))) for c in range(p)] for a in range(p)]       # ell_m((1-t)^a t^c)
    for k in range(len(SR)):
        l = min(p-1-k, len(SL)-1)
        if l < 0: continue
        for x in SR[k]['S']:
            for y in SL[l]['S']: assert K.zero(dot(K, x[:n][::-1], y[:n])-sum(x[n+i]*y[n+j]*mom[i][j] for i in range(k+1) for j in range(l+1)))
    info = []
    for D, S, ex in ((L, SL, lam), (R, SR, u)):
        f = [t['f'] for t in S]; eps = 1-f[1]; info.append((eps, bool(ex), f))
        if eps: e1 = [one]+[K.c(0)]*(n-1); assert K.zero(D.d[0]) and ex and rank(K, [e1, ex[0]]) == 1                          # type 1 => e_1 exceptional
        assert not K.zero(D.z[0])
        sep = max(k for k in range(len(S)) if all(t['z'] == 0 for t in S[:k+1])); assert sep >= (p//2 if ex else (p-1)//2)   # (2)
        for k in range(1, sep+1):
            if k+1 < len(S): assert f[k+1] > f[k]                                                                             # Lemma 1
            assert S[k]['e'] == k+1+f[k]
        if ex:
            lz = dot(K, ex[0], D.z); assert not K.zero(lz)
            for t in S:
                for y in t['S']: assert K.zero(dot(K, ex[0], y[:n])-y[n]*lz)                                                   # (E)
        if (eps or not ex) and sep >= 4+eps and len(f) > 4+eps: assert f[4+eps] >= 5                                          # Theorem 2
        if sep >= 5: assert f[5] >= 5 and (ex or f[5] >= 6)                                                                  # Corollary 3
    both = bool(lam) and bool(u)
    if p % 2:
        cnt = SL[q]['e']+SR[q]['f']+both
        if both: assert rank(K, SL[q]['E']+[u[0][::-1]]) == SL[q]['e']+1 and all(K.zero(dot(K, v, u[0])) for v in SR[q]['F'])   # u not in E_q, killed by F'_q
    else:
        cnt = max(SL[q]['e']+SR[q-1]['f'], SR[q]['e']+SL[q-1]['f']); assert SL[q]['z'] <= 1 and SR[q]['z'] <= 1
        if q >= 5: assert SL[q]['e'] >= 2*q+1
    assert cnt <= n
    low = -(-3*p//2); t1 = info[0][0] and info[1][0]
    if p >= 11: assert cnt >= low
    if p == 10: assert cnt >= 14 and (t1 or cnt >= 15)
    if p == 9: assert cnt >= 12 and (t1 or cnt >= 13)
    ex = f' [largest "zero" {mp.nstr(K.hi,2)}, smallest nonzero {mp.nstr(K.lo,2)}]' if isinstance(K, MP) else ''
    print(f'{name}: p={p} m={m} size {s}->{n} | left type {info[0][0]} lambda {info[0][1]} f {info[0][2]} | right type {info[1][0]} u {info[1][1]} f\' {info[1][2]} | count {cnt} <= {n}{ex}', flush=True)
    return A, d, z, b
def _bin(a, i): return 1 if i in (0, a) else _bin(a-1, i-1)+_bin(a-1, i)
def _beta(a, m):                                                                  # int t^a (1-t)^m / m!
    r = Fraction(1)
    for i in range(1, m+2): r /= (a+i)
    return r

# ---- leveled tableaux: level i has at least i nodes and integrates (interpolation) from level i-1; level 1 has A = 0. Exact for all words of length <= p-1.
def lagrange_weights(nodes, moments):
    """w with sum w_j x_j^a = moments[a]"""
    n = len(nodes); out = []
    for j in range(n):
        c = [Fraction(1)]
        for k in range(n):
            if k != j: g = Fraction(1)/(nodes[j]-nodes[k]); c = [(c[i-1] if i else 0)*g-(c[i]*nodes[k]*g if i < len(c) else 0) for i in range(len(c)+1)]
        out.append(sum(x*y for x, y in zip(c, moments)))
    return out
def leveled(p, m, left, right, rng, pool):
    """left: 'type1' (level 1 = node 0), 'lambda' (level 1 = nodes 0, x: type 0 with lambda), 'none' (no node 0 in level 1). right: 'u' (node 1 in last level) or 'none'"""
    lev = []
    for i in range(1, p+1):
        cnt = i; req = []
        if i == 1: cnt, req = {'type1': (1, [0]), 'lambda': (2, [0]), 'none': (1, [])}[left]
        if i == p and right == 'u': req = [1]
        rest = [x for x in pool if x not in (0, 1)]; lev.append(sorted([Fraction(x) for x in req]+rng.sample(rest, cnt-len(req))))
    c = [x for l in lev for x in l]; s = len(c); A = [[Fraction(0)]*s for _ in range(s)]; off = 0
    for i in range(1, p):
        o2 = off+len(lev[i-1])
        for r, x in enumerate(lev[i]): A[o2+r][off:o2] = lagrange_weights(lev[i-1], [x**(a+1)/Fraction(a+1) for a in range(len(lev[i-1]))])
        off = o2
    b = [Fraction(0)]*off+lagrange_weights(lev[-1], [_beta(a, m) for a in range(len(lev[-1]))]); return A, c, b

def pad(K, A, c, b, rng):
    """same word values, reducible: (i) split stages into two copies with the columns and weights shared at random (shrinks W), (ii) insert unused stages (quotient)"""
    for _ in range(4):
        n = len(b); i = rng.randrange(n); th = K.c(rng.randrange(2, 10**6)); ins = lambda v: v[:i]+[K.red(th*v[i]), K.red((1-th)*v[i])]+v[i+1:]
        A = [ins(r) for r in A]; A = A[:i+1]+[list(A[i])]+A[i+1:]; b = ins(b); c = c[:i+1]+[c[i]]+c[i+1:]
        i = rng.randrange(n+1); z = K.c(0); new = [K.c(rng.randrange(10**6)) for _ in range(i)]+[z]*(len(b)-i+1)
        A = [r[:i]+[z]+r[i:] for r in A]; A.insert(i, new); b = b[:i]+[z]+b[i:]; c = c[:i]+[rng.choice(c)]+c[i:]
    return A, c, b

def load(f, s):
    A = [[mp.mpf(0)]*s for _ in range(s)]; b = [mp.mpf(0)]*s; nums = []
    for l in open(f):
        w = l.split('#')[0].split()
        if not w: continue
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mp.mpf(w[3])
        elif w[0] == 'b': b[int(w[1])-1] = mp.mpf(w[2])
        elif w[0] == 'c': pass
        else: assert len(w) == 1; nums.append(mp.mpf(w[0]))
    if nums:
        assert len(nums) == s*(s-1)//2+s; it = iter(nums)
        for i in range(s):
            for j in range(i): A[i][j] = next(it)
        b = list(it)
    return A, b

def method(name, K, A, b, p, mmax):
    n = len(b); one = [K.c(1)]*n; c = matvec(K, A, one)
    for m in range(mmax+1):
        if m: b = matvec(K, T(A), b)
        k = max(i for i in range(n) if not K.zero(b[i]))+1
        if isinstance(K, MP): K.lo, K.hi = mp.mpf(10)**9, mp.mpf(0)
        check(name, K, [r[:k] for r in A[:k]], c[:k], one[:k], b[:k], m, p-m)

if __name__ == '__main__':
    P = 2**61-1; K = Mod(P)
    if sys.argv[1] == 'levels':
        rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1); pmax = int(sys.argv[3]) if len(sys.argv) > 3 else 11
        for p in range(5, pmax+1):
            few = sorted({Fraction(i, p+1) for i in range(p+2)}); many = sorted({Fraction(i, j) for j in range(1, 14) for i in range(-j, 2*j+1)})
            for left in ('type1', 'lambda', 'none'):
                for right in ('u', 'none'):
                    m = rng.choice([0, 0, 1, 2, 3]); pool = rng.choice([few, many])
                    A, c, b = leveled(p, m, left, right, rng, pool); cv = lambda M: [[K.c(x) for x in r] for r in M]
                    A, c, b = cv(A), [K.c(x) for x in c], [K.c(x) for x in b]; o = [K.c(1)]*len(b)
                    assert (matvec(K, A, o) == c) == (left == 'type1')
                    if p <= 9 or len(sys.argv) > 4:
                        A1, c1, b1 = pad(K, A, c, b, rng); r1 = minimal(K, A1, c1, [K.c(1)]*len(b1), b1); r0 = minimal(K, A, c, o, b); assert len(r1[2]) == len(r0[2]) and len(b1) == len(b)+8 and sorted(r1[1]) == sorted(r0[1])
                        A, c, b = A1, c1, b1; o = [K.c(1)]*len(b)
                    r = check(f'levels {left}/{right} {"few" if pool is few else "many"} nodes', K, A, c, o, b, m, p)
    else:
        from lib import stepanov_mod, exact18_mod
        refl = sys.argv[1] == 'reflect'
        def go(name, K, A, b, p, mm):
            if not refl: return method(name, K, A, b, p, mm)
            A = [[K.c(x) if isinstance(K, Mod) else x for x in r] for r in A]; n = len(b); o = [K.c(1)]*n; c = matvec(K, A, o)
            check('reflected '+name, K, flip(A), [K.red(1-x) for x in c[::-1]], b[::-1], o, 0, p)
        for f in sorted(glob.glob('../points/cat*.txt')):
            p, s = map(int, re.search(r'cat(\d+)_(\d+)', f).groups()); mp.mp.dps = 95; A, b = load(f, s); go(f.split('/')[-1], MP('1e-50'), A, b, p, 0)
        Q, A, b = stepanov_mod(ROOT+'data/stepanov15_order10.txt'); KQ = Mod(Q); go('Stepanov', KQ, [[KQ.c(x) for x in r] for r in A], [KQ.c(x) for x in b], 10, 3)
        Q, A, b = exact18_mod(ROOT+'analysis/certify18/s18_p11_exact_lob18_k156A.txt'); KQ = Mod(Q); go('(11,18) exact', KQ, [[KQ.c(x) for x in r] for r in A], [KQ.c(x) for x in b], 11, 3)  # s18_p11_exact_lob18_k156A.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        for f, s, p, dps, tol in (('search/solutions/s17_p11_zhang_rkresearch.txt', 17, 11, 40, '1e-20'), ('data/zhang16_order10_A1.txt', 16, 10, 70, '1e-40'), ('data/zhang16_order10_A2.txt', 16, 10, 70, '1e-40'),  # data/zhang16_order10_A1.txt, A2.txt removed 2026-12-12; see realization/cleanup/METHODS.md
                          ('search/solutions/s13_p9_typeA_fixed_mp1500.txt', 13, 9, 200, '1e-60'), ('search/solutions/s13_p9_reduced_seed2_57_mp150.txt', 13, 9, 150, '1e-60'),
                          ('search/solutions/s20_p11_rad20_k10_hp130.txt', 20, 11, 130, '1e-60'), ('search/solutions/s21_p11_rad21_k23_hp130.txt', 21, 11, 130, '1e-60')):  # s20_p11_rad20_k10_hp130.txt, s21_p11_rad21_k23_hp130.txt removed 2026-12-12; see realization/cleanup/METHODS.md
            mp.mp.dps = dps; A, b = load(ROOT+f, s); go(f.split('/')[-1], MP(tol), A, b, p, 2)
    print('ALL ASSERTIONS PASSED', *sys.argv[1:])
