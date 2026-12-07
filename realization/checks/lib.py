"""Word spaces of an explicit tableau, written from the definitions (independent of the rest of the project).

Two arithmetics: Mod (exact, integers modulo a prime P) and MP (mpmath numbers with a rank tolerance;
every rank decision records the smallest accepted and the largest rejected pivot).

S_k = span{(w 1, what 1) : |w| <= k} in K^s + K[t]_{<=k}.   Stages are 0-based in the code.
E_k = first components; F_k = {v : (v,0) in S_k}; N_k = {P : (0,P) in S_k} (separation through k <=> N_k = 0).
V_0 = <h1>, V_{j+1} = V_j + V_j A + V_j Y + <h2>.
"""
from fractions import Fraction
import mpmath as mp


class Mod:
    def __init__(self, P): self.P = P
    def conv(self, x):
        f = Fraction(x); return f.numerator * pow(f.denominator, -1, self.P) % self.P
    def red(self, x): return x % self.P
    def inv(self, x): return pow(x, -1, self.P)
    def size(self, x): return 1 if x % self.P else 0
    def iszero(self, x): return x % self.P == 0
    def accept(self, p): return p > 0
    info = ''


class MP:
    """tol: pivots with absolute value <= tol count as zero."""
    def __init__(self, tol):
        self.tol = mp.mpf(tol); self.reset()
    def reset(self): self.minacc = mp.inf; self.maxrej = mp.mpf(0)
    def conv(self, x):
        if isinstance(x, (int, Fraction)): f = Fraction(x); return mp.mpf(f.numerator) / f.denominator
        return x
    def red(self, x): return x
    def inv(self, x): return 1 / x
    def size(self, x): return abs(x)
    def iszero(self, x): return abs(x) <= self.tol
    def accept(self, p):
        if p > self.tol:
            self.minacc = min(self.minacc, p); return True
        self.maxrej = max(self.maxrej, p); return False
    @property
    def info(self): return f'min accepted pivot {mp.nstr(self.minacc,3)}, max rejected {mp.nstr(self.maxrej,3)}'


def elim(K, rows, groups):
    """Gaussian elimination with full pivoting inside each column group, groups in order.
    Returns [basis_0, basis_1, ...]: basis_g = rows whose pivot lies in group g (zero in earlier groups)."""
    R = [list(r) for r in rows]; out = []
    for cols in groups:
        B = []
        while R:
            best, bi, bj = None, -1, -1
            for i, r in enumerate(R):
                for j in cols:
                    z = K.size(r[j])
                    if best is None or z > best: best, bi, bj = z, i, j
                    if isinstance(K, Mod) and z: break
                if isinstance(K, Mod) and best: break
            if best is None or not K.accept(best): break
            piv = R.pop(bi); iv = K.inv(piv[bj]); piv = [K.red(x * iv) for x in piv]; piv[bj] = K.conv(1)
            B.append(piv)
            for i, r in enumerate(R):
                f = r[bj]
                if K.size(f): R[i] = [K.red(x - f * y) for x, y in zip(r, piv)]; R[i][bj] = K.conv(0)
        for r in R:
            for j in cols: r[j] = K.conv(0)
        out.append(B)
    return out


def rank(K, rows):
    rows = [r for r in rows]
    return len(elim(K, rows, [range(len(rows[0]))])[0]) if rows else 0


def basis(K, rows):
    return elim(K, rows, [range(len(rows[0]))])[0] if rows else []


class Tab:
    def __init__(self, K, A, L=None, m=0):
        self.K, self.s, self.m = K, len(A), m
        s = self.s
        self.A = [[K.conv(x) for x in r] for r in A]
        for i in range(s):
            for j in range(i, s): assert K.iszero(self.A[i][j]), 'not strictly lower triangular'
        self.c = [K.red(sum(r, K.conv(0))) for r in self.A]
        self.L = None if L is None else [K.conv(x) for x in L]

    def mulA(self, v): return [self.K.red(sum((self.A[i][j] * v[j] for j in range(i)), self.K.conv(0))) for i in range(self.s)]
    def mulC(self, v): return [self.K.red(x * y) for x, y in zip(self.c, v)]
    def rowA(self, u): return [self.K.red(sum((u[i] * self.A[i][j] for i in range(j + 1, self.s)), self.K.conv(0))) for j in range(self.s)]
    def rowC(self, u): return self.mulC(u)
    def rowY(self, u): return [self.K.red(x - y) for x, y in zip(u, self.mulC(u))]
    def dot(self, u, v): return self.K.red(sum((x * y for x, y in zip(u, v)), self.K.conv(0)))

    def words(self, kmax):
        """levels[k] = list of (vector, coefficient): w 1 = vector, what 1 = coefficient*t^k, |w| = k
        (length >= 1 words end in A1 = C1 = c, listed once)."""
        K = self.K; one = K.conv(1)
        lev = [[([one] * self.s, one)]]
        if kmax >= 1: lev.append([(self.c[:], one)])
        for k in range(2, kmax + 1):
            L = []
            for v, l in lev[-1]:
                L.append((self.mulA(v), K.red(l * K.conv(Fraction(1, k)))))
                L.append((self.mulC(v), l))
            lev.append(L)
        return lev

    def residual(self, p):
        """max |L w 1 - ell_m(what 1)| over words of length <= p-1 (Mod: 0 or 1), and the number of conditions"""
        K = self.K; worst = 0; n = 0; f = mp.factorial
        fac = [1]
        for i in range(1, self.m + p + 3): fac.append(fac[-1] * i)
        for k, lv in enumerate(self.words(p - 1)):
            ex = K.conv(Fraction(fac[k], fac[self.m + k + 1]))
            for v, l in lv:
                worst = max(worst, K.size(K.red(self.dot(self.L, v) - l * ex))); n += 1
        assert n == 2 ** (p - 1)
        return worst

    def S(self, kmax):
        """bases of S_k, k=0..kmax, as rows (v | coefficients of 1..t^kmax), built by S_{k+1}=S_k+(A,J)S_k+(C,t)S_k"""
        K = self.K; s = self.s; z = K.conv(0); out = []
        cur = [[K.conv(1)] * s + [K.conv(1)] + [z] * kmax]; out.append(cur)
        for k in range(kmax):
            new = list(cur)
            for r in cur:
                v, f = r[:s], r[s:]
                new.append(self.mulA(v) + [z] + [K.red(f[i] * K.conv(Fraction(1, i + 1))) for i in range(kmax)])
                new.append(self.mulC(v) + [z] + f[:kmax])
            cur = basis(K, new); out.append(cur)
        return out

    def EFN(self, kmax):
        K = self.K; s = self.s; st = range(s); po = range(s, s + kmax + 1)
        E, F, N = [], [], []
        for B in self.S(kmax):
            a, b = elim(K, B, [st, po]); E.append([r[:s] for r in a]); N.append([r[s:] for r in b])
            a, b = elim(K, B, [po, st]); F.append([r[:s] for r in b])
        return E, F, N

    def h12(self):
        K = self.K; m = self.m; L = self.L; LY = self.rowY(L)
        h1 = [K.red((m + 1) * x - y) for x, y in zip(self.rowA(L), LY)]
        h2 = [K.red((m + 2) * x - y) for x, y in zip(self.rowA(LY), self.rowY(LY))]
        return h1, h2

    def V(self, jmax):
        K = self.K; h1, h2 = self.h12(); out = [basis(K, [h1])]
        for j in range(jmax):
            B = out[-1]; out.append(basis(K, B + [self.rowA(r) for r in B] + [self.rowY(r) for r in B] + [h2]))
        return out

    def contains(self, B, v): return rank(self.K, list(B) + [v]) == len(basis(self.K, B)) if B else all(self.K.iszero(x) for x in v)

    def irreducible(self):
        K = self.K; cur = basis(K, [self.c]) if self.s > 1 else []
        while True:
            new = basis(K, cur + [self.mulA(v) for v in cur] + [self.mulC(v) for v in cur]) if cur else []
            if len(new) == len(cur): return len(cur) == self.s - 1
            cur = new


# ------------------------------------------------------------- data
def tri(vals, s):
    n = s * (s - 1) // 2; assert len(vals) == n + s, (len(vals), s)
    A = [[0] * s for _ in range(s)]; k = 0
    for i in range(s):
        for j in range(i): A[i][j] = vals[k]; k += 1
    return A, vals[k:]


def load(path, s):
    lines = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    if len(lines[0]) == 1: return tri([mp.mpf(l[0]) for l in lines], s)
    A = [[mp.mpf(0)] * s for _ in range(s)]; b = [mp.mpf(0)] * s
    for l in lines:
        if l[0] == 'a': A[int(l[1]) - 1][int(l[2]) - 1] = mp.mpf(l[3])
        elif l[0] == 'b': b[int(l[1]) - 1] = mp.mpf(l[2])
        else: assert l[0] == 'c', l
    return A, b


def butcher56():
    F = Fraction
    A = [[0]*6, [F(1,4)], [F(1,8), F(1,8)], [0, F(-1,2), 1], [F(3,16), 0, 0, F(9,16)], [F(-3,7), F(2,7), F(12,7), F(-12,7), F(8,7)]]
    return [list(r) + [0] * (6 - len(r)) for r in A], [F(7,90), 0, F(32,90), F(12,90), F(32,90), F(7,90)]


def butcher67():
    F = Fraction
    A = [[], [F(1,3)], [0, F(2,3)], [F(1,12), F(1,3), F(-1,12)], [F(-1,16), F(9,8), F(-3,16), F(-3,8)],
         [0, F(9,8), F(-3,8), F(-3,4), F(1,2)], [F(9,44), F(-9,11), F(63,44), F(18,11), 0, F(-16,11)]]
    return [list(r) + [0] * (7 - len(r)) for r in A], [F(11,120), 0, F(27,40), F(27,40), F(-4,15), F(-4,15), F(11,120)]


def cooper_verner(r, q):
    """(8,11); r = sqrt(21), q(n,d) = n/d in the field"""
    e = lambda a, b, d: q(a, d) + q(b, d) * r
    A = [[0] * 11 for _ in range(11)]
    def put(i, d):
        for j, v in d.items(): A[i - 1][j - 1] = v
    put(2, {1: q(1,2)}); put(3, {1: q(1,4), 2: q(1,4)})
    put(4, {1: q(1,7), 2: e(-7,-3,98), 3: e(21,5,49)})
    put(5, {1: e(11,1,84), 3: e(18,4,63), 4: e(21,-1,252)})
    put(6, {1: e(5,1,48), 3: e(9,1,36), 4: e(-231,14,360), 5: e(63,-7,80)})
    put(7, {1: e(10,-1,42), 3: e(-432,92,315), 4: e(633,-145,90), 5: e(-504,115,70), 6: e(63,-13,35)})
    put(8, {1: q(1,14), 5: e(14,-3,126), 6: e(13,-3,63), 7: q(1,9)})
    put(9, {1: q(1,32), 5: e(91,-21,576), 6: q(11,72), 7: e(-385,-75,1152), 8: e(63,13,128)})
    put(10, {1: q(1,14), 5: q(1,9), 6: e(-733,-147,2205), 7: e(515,111,504), 8: e(-51,-11,56), 9: e(132,28,245)})
    put(11, {5: e(-42,7,18), 6: e(-18,28,45), 7: e(-273,-53,72), 8: e(301,53,72), 9: e(28,-28,45), 10: e(49,-7,18)})
    return A, [q(1,20)] + [0] * 6 + [q(49,180), q(16,45), q(49,180), q(1,20)]


def sqrt_mod(a, P):
    """Tonelli not needed: P = 3 mod 4"""
    assert P % 4 == 3; r = pow(a, (P + 1) // 4, P)
    return r if r * r % P == a % P else None


def stepanov_mod(path):
    """exact (10,15) method of Stepanov reduced modulo a prime where sqrt3, sqrt7, alpha, beta exist"""
    P = 2 ** 61 - 1
    while True:
        P -= 4
        if P % 4 != 3 or pow(2, P - 1, P) != 1 or not mp.libmp.isprime(P): continue
        r3, r7 = sqrt_mod(3, P), sqrt_mod(7, P)
        if r3 is None or r7 is None: continue
        al = sqrt_mod((7 + 2 * r7) * pow(21, -1, P), P); be = sqrt_mod((7 - 2 * r7) * pow(21, -1, P), P)
        if al is None or be is None: continue
        # sign convention: alpha*beta = sqrt21/21 (all positive reals)
        if (al * be * 21 - r3 * r7) % P: be = P - be
        assert (al * be * 21 - r3 * r7) % P == 0
        break
    g = [1, r3, r7, r3 * r7, al, be, r7 * al, r7 * be]
    v = [sum(int(x) * y for x, y in zip(l.split()[:8], g)) * pow(int(l.split()[8]), -1, P) % P for l in open(path) if l.strip()]
    c, b, a = v[:15], v[15:30], v[30:]; assert len(a) == 105
    A, b = tri(a + b, 15)
    assert all(sum(r) % P == x for r, x in zip(A, c))
    return P, A, b


def poly_roots_mod(f, P):
    """one root in F_P of the polynomial f (coefficients constant first), or None"""
    import random
    def trim(a):
        while a and a[-1] % P == 0: a.pop()
        return a
    def mod(a, b):
        a = a[:]; iv = pow(b[-1], -1, P)
        while len(a) >= len(b):
            q = a[-1] * iv % P; d = len(a) - len(b)
            for i, x in enumerate(b): a[d + i] = (a[d + i] - q * x) % P
            a.pop()
        return trim(a)
    def mul(a, b, m):
        r = [0] * (len(a) + len(b) - 1) if a and b else []
        for i, x in enumerate(a):
            for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % P
        return mod(trim(r), m)
    def pw(a, e, m):
        r = [1]
        while e:
            if e & 1: r = mul(r, a, m)
            a = mul(a, a, m); e >>= 1
        return r
    def gcd(a, b):
        while b: a, b = b, mod(a, b)
        return a
    f = trim([x % P for x in f]); x = pw([0, 1], P, f)
    x = x + [0] * (2 - len(x)); x[1] = (x[1] - 1) % P
    g = gcd(f, trim(x))
    if len(g) < 2: return None
    rng = random.Random(1)
    while len(g) > 2:
        h = pw([rng.randrange(P), 1], (P - 1) // 2, g); h = h + [0] * (1 - len(h)); h[0] = (h[0] - 1) % P
        d = gcd(g, trim(h))
        if 1 < len(d) < len(g): g = d if len(d) <= len(g) - len(d) + 1 else d
    return -g[0] * pow(g[1], -1, P) % P


def exact18_mod(path):
    """exact (11,18) tableau over a degree-8 number field, reduced modulo a prime with a root of the field polynomial"""
    L = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    fp = [Fraction(x) for x in next(l for l in L if l[0] == 'field')[1:]]
    P = 2 ** 61 - 1
    while True:
        P -= 2
        if not mp.libmp.isprime(P): continue
        K = Mod(P); g = poly_roots_mod([K.conv(x) for x in fp], P)
        if g is not None: break
    ev = lambda t: sum(K.conv(x) * pow(g, i, P) for i, x in enumerate(t)) % P
    A = [[0] * 18 for _ in range(18)]; b = [0] * 18
    for l in L:
        if l[0] == 'a': A[int(l[1]) - 1][int(l[2]) - 1] = ev(l[3:])
        elif l[0] == 'b': b[int(l[1]) - 1] = ev(l[2:])
        else: assert l[0] in ('field', 'root', 'c'), l[0]
    return P, A, b
