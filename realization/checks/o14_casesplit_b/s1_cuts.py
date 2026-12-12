"""Positive control of the Section 1 cut formulas and of the end classification on stored tableaux (own code).

Usage: python3 s1_cuts.py FILE ORDER   (FILE in the 'a i j value' / 'b i value' layout)
Works in mpmath with 120 digits; numerical rank threshold 1e-50 (the stored tableaux are within 1e-100 or so of
exact methods; the gap between 'zero' and 'nonzero' singular directions is reported).

For order p = 2q and n stages it checks, at both ends (the right end via the reflected generalized tableau
A' = P A^T P, C' = I - P C P, start column P b^T: rows b w(A,C) read backwards):
  d_k = dim F_k, pivots of F_k, dim E_k;
  dim T_q(s) = dim E_q - s + #{i in Piv F'_{q-1}: i > n-s}, and
  dim T_{q-1}(s) = dim E_{q-1} - s + #{i in Piv F'_q : i > n-s}   (README Section 1 with 17, 14 replaced)
  whenever n = dim E_q + d'_{q-1}; and the dimensions of T_{q-2}(s) for the A/B classification.
"""
import sys
import mpmath as mp

mp.mp.dps = 120
TOL = mp.mpf('1e-50')

def load(fn):
    A, b = {}, {}
    n = 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            A[(int(s[1]), int(s[2]))] = mp.mpf(s[3]); n = max(n, int(s[1]))
        elif s[0] == 'b':
            b[int(s[1])] = mp.mpf(s[2]); n = max(n, int(s[1]))
    Am = mp.zeros(n, n)
    for (i, j), v in A.items():
        Am[i - 1, j - 1] = v
    bv = [b.get(i, mp.mpf(0)) for i in range(1, n + 1)]
    return Am, bv, n

def matvec(M, x):
    n = len(x)
    return [mp.fsum(M[i, j] * x[j] for j in range(n)) for i in range(n)]

def words(A, C, n, k, eta=None):
    """columns w(A,C) 1 for all words of length <= k, with polynomial = w(J,t) 1 as coefficient vector."""
    cols = [(list(eta) if eta is not None else [mp.mpf(1)] * n, {0: mp.mpf(1)})]
    layer = list(cols)
    for _ in range(k):
        new = []
        for x, p in layer:
            xa = matvec(A, x)
            pa = {e + 1: v / (e + 1) for e, v in p.items()}
            xc = [C[i] * x[i] for i in range(n)]
            pc = {e + 1: v for e, v in p.items()}
            new += [(xa, pa), (xc, pc)]
        cols += new
        layer = new
    return cols

def echelon(vecs, n, start=0):
    """row-reduce a list of length-n vectors (as rows); return basis rows in echelon form w.r.t. first nonzero index."""
    rows = [list(v) for v in vecs]
    basis = []
    piv = []
    for col in range(n):
        best, bi = TOL, None
        for r_i, r in enumerate(rows):
            if abs(r[col]) > best:
                best, bi = abs(r[col]), r_i
        if bi is None:
            continue
        pr = rows.pop(bi)
        pr = [v / pr[col] for v in pr]
        for r in rows:
            f = r[col]
            if f != 0:
                for j in range(n):
                    r[j] -= f * pr[j]
        basis.append(pr); piv.append(col + 1)
    return basis, piv

def spaces(A, C, n, k, eta=None):
    cols = words(A, C, n, k, eta)
    m = k + 1
    # augmented vectors: stage part, then polynomial coefficients (scaled); kernel of projection = F_k
    aug = [x + [p.get(e, mp.mpf(0)) for e in range(m)] for x, p in cols]
    # E_k basis
    Eb, Epiv = echelon([v[:n] for v in aug], n)
    # F_k: eliminate on polynomial part first, i.e. put poly coords first
    aug2 = [v[n:] + v[:n] for v in aug]
    bas, piv = echelon(aug2, n + m)
    F = [v[m:] for v, pv in zip(bas, piv) if pv > m]
    Fb, Fpiv = echelon(F, n)
    return Eb, Epiv, Fb, Fpiv

def Tdim(Eb, n, s):
    """dim of {x in E: x_1..x_s = 0}: count echelon basis vectors whose pivot > s."""
    _, piv = echelon(Eb, n)
    return sum(1 for p in piv if p > s)

def main():
    fn, p = sys.argv[1], int(sys.argv[2])
    q = p // 2
    A, b, n = load(fn)
    C = [mp.fsum(A[i, j] for j in range(n)) for i in range(n)]
    # linear order conditions sanity: b w 1 = int w(J,t)1 for |w| <= p-1
    cols = words(A, C, n, p - 1)
    err = max(abs(mp.fsum(b[i] * x[i] for i in range(n)) - mp.fsum(v / (e + 1) for e, v in pp.items())) for x, pp in cols)
    print(f'{fn.split("/")[-1]}: n = {n}, order {p}; max linear-condition residual {mp.nstr(err, 3)}')
    hres = max(abs(mp.fsum(b[i] * A[i, j] for i in range(n)) - b[j] * (1 - C[j])) for j in range(n))
    print(f'  h = bA - b(1-C): max {mp.nstr(hres, 3)}')
    # reflected tableau
    Ar = mp.zeros(n, n)
    for i in range(n):
        for j in range(n):
            Ar[n - 1 - i, n - 1 - j] = A[j, i]
    Cr = [1 - C[n - 1 - i] for i in range(n)]
    ends = {}
    etar = [b[n - 1 - i] for i in range(n)]
    for name, (AA, CC, ET) in (('left', (A, C, None)), ('right', (Ar, Cr, etar))):
        ends[name] = {}
        for k in range(1, q + 1):
            Eb, Epiv, Fb, Fpiv = spaces(AA, CC, n, k, ET)
            ends[name][k] = (Eb, Epiv, Fb, Fpiv)
        print(f'  {name}: d_k (k=1..{q}) =', [len(ends[name][k][2]) for k in range(1, q + 1)],
              ' dim E_k =', [len(ends[name][k][0]) for k in range(1, q + 1)])
        for k in (q - 2, q - 1, q):
            print(f'    Piv F_{k} =', ends[name][k][3])
    for name, other in (('left', 'right'), ('right', 'left')):
        Eq = ends[name][q][0]; Eq1 = ends[name][q - 1][0]
        tight = len(Eq) + len(ends[other][q - 1][2]) == n
        bad1 = bad2 = 0
        tq, tq1, tq2 = [], [], []
        for s in range(1, n):
            f1 = len(Eq) - s + sum(1 for i in ends[other][q - 1][3] if i > n - s)
            f2 = len(Eq1) - s + sum(1 for i in ends[other][q][3] if i > n - s)
            d1, d2 = Tdim(Eq, n, s), Tdim(Eq1, n, s)
            tq.append(d1); tq1.append(d2); tq2.append(Tdim(ends[name][q - 2][0], n, s))
            bad1 += (max(f1, 0) != d1); bad2 += (max(f2, 0) != d2)
        print(f'  {name}: n = dim E_{q} + d\'_{q-1}: {tight};  formula for T_{q}(s) fails at {bad1} cuts, for T_{q-1}(s) at {bad2} cuts')
        print(f'    dim T_{q}(s), s=1..{n-1}:', tq)
        print(f'    dim T_{q-1}(s):', tq1)
        print(f'    dim T_{q-2}(s):', tq2)

main()
