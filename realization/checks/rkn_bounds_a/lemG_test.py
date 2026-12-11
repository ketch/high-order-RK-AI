"""Checker A of realization/rkn/bounds/NOTES.md: test Lemma G (and Lemmas 1, 2) on actual RKN tableaux.

Independent of ../../rkn/cutspaces.py.  For a tableau (A = abar, c, d = y' weights, b = y weights, eta = 1):
  1. reduce it to a realization in which the columns w eta span and the rows d w, b w span (as in lem:min):
     U = span{w eta}, K0 = {x in U : all rows vanish on x}; the reduced tableau lives on U/K0.  All numbers below
     are for the reduced tableau (they are basis-free, so no triangular basis is constructed):
       d_k  = dim of the image of F_k in U/K0 = rank(F_k . Rall^T)   (Rall = basis of all rows)
       dh_k = dim of Fhat_k restricted to U   = rank(Fhat_k . Ubasis^T)
     START (reduced) iff H' = span{w eta : |w| >= 1} has codimension 1 in U/K0;
     END   (reduced) iff Hhat' = span{d w(A, I-C) : |w| >= 1} + span{b w} has codimension 1 (equivalently some x != 0
     in U/K0 has Ax = 0, Cx = x, bx = 0).
  2. positive control of the order: d is orthogonal to F_(p-1), b to F_(p-2), d C^l eta = 1/(l+1) (l <= p-1),
     b C^l eta = 1/((l+1)(l+2)) (l <= p-2); together these are the linear (caterpillar) conditions of order p.
  3. Lemma G: d_(k+2) >= d_k + 2 for j0+3 <= k <= p-4 (j0 = [START]); the same for dh with j0 = [END].
     Also printed: the increments at k = j0+1, j0+2 (not covered by Lemma G).
Recursions (vectors stored as rows; a column x is the row x^T, so A x is x^T A^T):
  F_l    = span{nu_j eta : j <= l-2} + C F_(l-1) + A F_(l-2),     nu_j = A C^j - C^(j+2)/((j+1)(j+2))
  Fhat_k = span{rho_j : j <= k-2} + span{bhat} + Fhat_(k-1) C + Fhat_(k-2) A   (k >= 1),
           rho_j = d C^j A - d p_j(C), p_j(t) = [(1-t) - (1-t^(j+2))/(j+2)]/(j+1), bhat = b - d (I - C).
Backends: 'modp' (exact arithmetic modulo a prime, numpy int64, prime < 2^31) and 'mp' (mpmath, ranks from singular
values, smallest kept / largest dropped singular value recorded).
"""
import sys
from fractions import Fraction
import numpy as np

# ---------------------------------------------------------------- backends

class ModP:
    def __init__(self, P):
        assert 2 ** 20 < P < 2 ** 31
        self.P = P
        self.label = f'mod {P}'

    def scal(self, x):
        x = Fraction(x)
        return (x.numerator % self.P) * pow(x.denominator % self.P, -1, self.P) % self.P

    def arr(self, M):
        return np.array([[self.scal(x) for x in row] for row in M], dtype=np.int64)

    def mul(self, X, Y):
        P = self.P
        X = np.asarray(X, dtype=np.int64) % P; Y = np.asarray(Y, dtype=np.int64) % P
        assert X.shape[1] < 2 ** 15
        Y1 = Y & 0xFFFF; Y2 = Y >> 16            # entries of X < 2^31, of Y1, Y2 < 2^16: no overflow in int64
        return ((X @ Y1) % P + ((X @ Y2) % P) * 65536 % P) % P

    def basis(self, M):
        """rows forming a basis of the row space of M (reduced echelon form)"""
        P = self.P
        M = np.array(M, dtype=np.int64) % P
        if M.size == 0:
            return M.reshape(0, M.shape[1] if M.ndim == 2 else 0)
        r = 0
        nr, nc = M.shape
        for col in range(nc):
            if r == nr:
                break
            nz = np.nonzero(M[r:, col])[0]
            if len(nz) == 0:
                continue
            i = r + nz[0]
            if i != r:
                M[[r, i]] = M[[i, r]]
            M[r] = M[r] * pow(int(M[r, col]), -1, P) % P
            f = M[:, col].copy(); f[r] = 0
            M = (M - np.outer(f, M[r]) % P) % P
            r += 1
        return M[:r]

    def rank(self, M):
        return self.basis(M).shape[0]

    def zero(self, M):
        return not np.any(np.asarray(M) % self.P)

    def eq(self, x, y):
        return (int(x) - self.scal(y)) % self.P == 0

    def stack(self, blocks, n):
        blocks = [np.asarray(b, dtype=np.int64).reshape(-1, n) for b in blocks if b is not None and len(b)]
        return np.vstack(blocks) if blocks else np.zeros((0, n), dtype=np.int64)


class MP:
    def __init__(self, dps=60, tol=1e-12):
        import mpmath
        self.mp = mpmath
        mpmath.mp.dps = dps
        self.tol = mpmath.mpf(tol)
        self.label = f'mpmath {dps} digits, absolute rank tolerance {tol}'
        self.gaps = []        # (smallest kept / largest)  and (largest dropped / largest)

    def scal(self, x):
        if isinstance(x, str):
            if '/' in x:
                a, b = x.split('/')
                return self.mp.mpf(int(a)) / int(b)
            return self.mp.mpf(x)
        if isinstance(x, Fraction):
            return self.mp.mpf(x.numerator) / x.denominator
        return self.mp.mpf(x)

    def arr(self, M):
        return [[self.scal(x) for x in row] for row in M]

    def mul(self, X, Y):
        if len(X) == 0 or len(Y) == 0:
            return []
        X = self.mp.matrix(X); Y = self.mp.matrix(Y)
        Z = X * Y
        return [[Z[i, j] for j in range(Z.cols)] for i in range(Z.rows)]

    def basis(self, M):
        if len(M) == 0:
            return []
        mp = self.mp
        A = mp.matrix(M)
        U, S, V = mp.svd_r(A)
        s = [abs(S[i]) for i in range(len(S))]
        # absolute tolerance: the stacked vectors are orthonormal basis vectors times A or C, or nu/rho vectors,
        # all of size O(1) before cancellation
        keep = [i for i in range(len(s)) if s[i] > self.tol]
        drop = [s[i] for i in range(len(s)) if s[i] <= self.tol]
        self.gaps.append((min([s[i] for i in keep], default=None), max(drop, default=None)))
        return [[V[i, j] for j in range(V.cols)] for i in keep]

    def rank(self, M):
        return len(self.basis(M))

    def zero(self, M, tol=1e-10):
        return all(abs(x) < tol for row in M for x in row)

    def eq(self, x, y, tol=1e-12):
        return abs(x - self.scal(y)) < tol

    def stack(self, blocks, n):
        out = []
        for b in blocks:
            if b is None:
                continue
            out += [list(r) for r in b]
        return out

# ---------------------------------------------------------------- linear algebra helpers (backend-generic)

def T(F, X):
    if isinstance(X, np.ndarray):
        return X.T.copy()
    return [list(r) for r in zip(*X)] if X else []


def nrows(X):
    return X.shape[0] if isinstance(X, np.ndarray) else len(X)


def closure(F, gens, mats, n):
    """basis of the smallest space containing gens (rows) and closed under right multiplication by mats"""
    B = F.basis(F.stack([gens], n))
    while True:
        new = F.basis(F.stack([B] + [F.mul(B, M) for M in mats], n))
        if nrows(new) == nrows(B):
            return new
        B = new


def pair_rank(F, X, Y):
    if nrows(X) == 0 or nrows(Y) == 0:
        return 0
    return F.rank(F.mul(X, T(F, Y)))

# ---------------------------------------------------------------- the test

def analyze(F, A, c, d, b, p, kmax=None, verbose=True):
    n = len(c)
    kmax = p if kmax is None else kmax
    Am = F.arr(A)
    At = T(F, Am)
    Cm = F.arr([[c[i] if i == j else 0 for j in range(n)] for i in range(n)])
    ImC = F.arr([[(F.scal(1) - F.scal(c[i])) if i == j else 0 for j in range(n)] for i in range(n)])
    eta = F.arr([[1] * n])
    dv = F.arr([d]); bv = F.arr([b])
    one = F.scal(1)

    def colC(X, k=1):
        for _ in range(k):
            X = F.mul(X, Cm)          # C diagonal: (C x)^T = x^T C
        return X

    def colA(X):
        return F.mul(X, At)

    def lin(F_, terms, n):
        # sum of coef * row for 1-row arrays
        out = None
        for co, r in terms:
            v = F.mul(F.arr([[co]]), r)
            out = v if out is None else (np.asarray(out) + np.asarray(v)) % F.P if isinstance(F, ModP) else \
                [[x + y for x, y in zip(out[0], v[0])]]
        return out

    # nu_j eta
    def nu(j):
        return lin(F, [(1, colA(colC(eta, j))), (Fraction(-1, (j + 1) * (j + 2)), colC(eta, j + 2))], n)

    # rho_j = d C^j A - d p_j(C);  p_j(t) = [ (1-t) - (1-t^(j+2))/(j+2) ]/(j+1)
    def rho(j):
        co0 = Fraction(1, j + 1) - Fraction(1, (j + 1) * (j + 2))
        terms = [(1, F.mul(colC(dv, j), Am)), (-co0, dv), (Fraction(1, j + 1), colC(dv, 1)),
                 (Fraction(-1, (j + 1) * (j + 2)), colC(dv, j + 2))]
        return lin(F, terms, n)

    bhat = lin(F, [(1, bv), (-1, dv), (1, colC(dv, 1))], n)

    Fc = {0: F.basis(F.stack([], n)), 1: F.basis(F.stack([], n))}
    for l in range(2, kmax + 3):
        Fc[l] = F.basis(F.stack([nu(j) for j in range(l - 1)] + [colC(Fc[l - 1]), colA(Fc[l - 2])], n))
    Fh = {0: F.basis(F.stack([], n)), 1: F.basis(F.stack([bhat], n))}
    for k in range(2, kmax + 3):
        Fh[k] = F.basis(F.stack([rho(j) for j in range(k - 1)] + [bhat, F.mul(Fh[k - 1], Cm), F.mul(Fh[k - 2], Am)], n))

    # positive control of the order (linear conditions of order p)
    ok = True
    if verbose and isinstance(F, MP):
        import mpmath
        r1 = F.mul(dv, T(F, Fc[p - 1])) if nrows(Fc[p - 1]) else [[0]]
        r2 = F.mul(bv, T(F, Fc[p - 2])) if nrows(Fc[p - 2]) else [[0]]
        print('  max |d . F_(p-1)|', mpmath.nstr(max(abs(x) for x in r1[0]), 3), ' max |b . F_(p-2)|',
              mpmath.nstr(max(abs(x) for x in r2[0]), 3))
    ok &= nrows(Fc[p - 1]) == 0 or F.zero(F.mul(dv, T(F, Fc[p - 1])))
    ok &= nrows(Fc[p - 2]) == 0 or F.zero(F.mul(bv, T(F, Fc[p - 2])))
    for l in range(p):
        ok &= F.eq(F.mul(dv, T(F, colC(eta, l)))[0][0], Fraction(1, l + 1))
    for l in range(p - 1):
        ok &= F.eq(F.mul(bv, T(F, colC(eta, l)))[0][0], Fraction(1, (l + 1) * (l + 2)))
    # order p+1 (to see whether p is exact; informative only)
    okp1 = F.eq(F.mul(dv, T(F, colC(eta, p)))[0][0], Fraction(1, p + 1)) and \
        (nrows(Fc[p]) == 0 or F.zero(F.mul(dv, T(F, Fc[p]))))

    # reduction
    U = closure(F, eta, [At, Cm], n)                 # columns as rows; right mult by A^T = left mult by A
    Rall = closure(F, F.stack([dv, bv], n), [Am, Cm], n)
    nU, nR = nrows(U), nrows(Rall)
    nred = pair_rank(F, U, Rall)
    Hp = closure(F, F.stack([colC(eta), colA(eta)], n), [At, Cm], n)
    start = pair_rank(F, Hp, Rall) < nred
    Hh = closure(F, F.stack([F.mul(dv, ImC), F.mul(dv, Am), bv], n), [Am, Cm], n)
    end = pair_rank(F, Hh, U) < nred
    dk = [pair_rank(F, Fc[k], Rall) for k in range(kmax + 3)]
    dhk = [pair_rank(F, Fh[k], U) for k in range(kmax + 3)]
    dk_raw = [nrows(Fc[k]) for k in range(kmax + 3)]
    dhk_raw = [nrows(Fh[k]) for k in range(kmax + 3)]

    res = dict(n=n, nU=nU, nR=nR, nred=nred, start=start, end=end, order_ok=bool(ok), order_p1=bool(okp1),
               d=dk, dh=dhk, d_raw=dk_raw, dh_raw=dhk_raw)
    # Lemma 1: d_(j+2) > d_j for 1 <= j <= p-1; Lemma 2
    res['lemma1'] = all(dk[j + 2] > dk[j] for j in range(1, p)) and all(dhk[j + 2] > dhk[j] for j in range(1, p))
    res['lemma2'] = (start or dk[2] >= 1) and (end or dhk[2] >= 1)
    viol, margins, outside = [], [], []
    for name, seq, j0 in (('d', dk, int(start)), ('dh', dhk, int(end))):
        for k in range(0, p - 3):
            inc = seq[k + 2] - seq[k]
            if j0 + 3 <= k <= p - 4:
                margins.append(inc - 2)
                if inc < 2:
                    viol.append((name, k, seq[k], seq[k + 2]))
            elif k in (j0 + 1, j0 + 2):
                outside.append((name, k - j0, inc))
    res['G_viol'] = viol
    res['G_min_margin'] = min(margins) if margins else None
    res['G_ncases'] = len(margins)
    res['outside'] = outside     # (space, k - j0, d_(k+2) - d_k) at k = j0+1, j0+2
    if verbose:
        print(f"  backend {F.label}; n={n}, dim U={nU}, dim rows={nR}, reduced n={nred}, START={start}, END={end}, "
              f"order-{p} linear conditions {'hold' if ok else 'FAIL'}, order {p+1}: {'holds' if okp1 else 'fails'}")
        print(f"  d  = {dk[:p+1]}   (unreduced {dk_raw[:p+1]})")
        print(f"  dh = {dhk[:p+1]}   (unreduced {dhk_raw[:p+1]})")
        print(f"  Lemma 1 {'ok' if res['lemma1'] else 'FAILS'}, Lemma 2 {'ok' if res['lemma2'] else 'FAILS'}; "
              f"Lemma G: {res['G_ncases']} cases, min margin {res['G_min_margin']}, violations {viol}; "
              f"increments at k = j0+1, j0+2: {outside}")
    return res

# ---------------------------------------------------------------- readers

def read_rkn(fn):
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = f[3]
        else:
            {'c': c, 'd': d, 'b': b}[f[0]][int(f[1]) - 1] = f[2]
    s = len(c)
    Am = [[A.get((i, j), '0') for j in range(s)] for i in range(s)]
    return Am, [c[i] for i in range(s)], [d.get(i, '0') for i in range(s)], [b.get(i, '0') for i in range(s)]


def exactify(M):
    return [[Fraction(x) for x in r] for r in M] if isinstance(M[0], list) else [Fraction(x) for x in M]


def rk_to_rkn(A, bw):
    """RK (A, b) -> RKN abar = A^2, c = A 1, d = b, bbar = b A (HNW (14.5)); Fractions"""
    s = len(bw)
    A2 = [[sum(A[i][k] * A[k][j] for k in range(s)) for j in range(s)] for i in range(s)]
    c = [sum(A[i]) for i in range(s)]
    bb = [sum(bw[i] * A[i][j] for i in range(s)) for j in range(s)]
    return A2, c, list(bw), bb


def read_rk(fn):
    A, b = {}, {}
    s = 0
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = Fraction(f[3]); s = max(s, int(f[1]))
        elif f[0] == 'b':
            b[int(f[1]) - 1] = Fraction(f[2]); s = max(s, int(f[1]))
    return [[A.get((i, j), Fraction(0)) for j in range(s)] for i in range(s)], [b.get(i, Fraction(0)) for i in range(s)]


if __name__ == '__main__':
    fn, p = sys.argv[1], int(sys.argv[2])
    mode = sys.argv[3] if len(sys.argv) > 3 else 'modp'
    A, c, d, b = read_rkn(fn)
    if mode == 'mp':
        F = MP()
        analyze(F, A, c, d, b, p)
        kept = [g[0] for g in F.gaps if g[0] is not None]; dropped = [g[1] for g in F.gaps if g[1] is not None]
        import mpmath
        print('  smallest kept singular value', mpmath.nstr(min(kept), 3), ' largest dropped', mpmath.nstr(max(dropped), 3) if dropped else None)
    else:
        analyze(ModP(int(mode) if mode.isdigit() else 2147483629), exactify(A), exactify(c), exactify(d), exactify(b), p)
