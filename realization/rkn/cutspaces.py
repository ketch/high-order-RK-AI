"""Dimensions of the cut spaces of an RKN tableau (NOTES.md Section 3).

Columns: E_l = span{w 1 : deg w <= l}, deg A = 2, deg C = 1 (A = abar).  F_l = span{u nu_j 1 : deg u + j + 2 <= l},
nu_j = A C^j - C^(j+2)/((j+1)(j+2)).  Rows: Ehat_k = span{d u : deg u <= k} + span{b u : deg u <= k-1};
Fhat_k = span{rho_j u : j + 2 + deg u <= k} + span{bhat u : 1 + deg u <= k}, rho_j = d C^j A - d p_j(C),
p_j = (J*)^2 t^j, bhat = b - d (I - C).
Usage: python3 cutspaces.py methodfile [lmax] [tol_exponent]
Ranks from singular values in mpmath (60 digits); the smallest singular value kept and the largest dropped are
printed, so the gap can be inspected.
"""
import sys
import mpmath as mp
from fractions import Fraction

mp.mp.dps = 60


def num(x):
    if '/' in x:
        a, b = x.split('/')
        return mp.mpf(int(a)) / int(b)
    return mp.mpf(x)


def read_raw(fn):
    import re
    lines = open(fn).read().splitlines()
    m = re.search(r's=(\d+)', lines[0]); s = int(m[1])
    x = [mp.mpf(v) for v in lines[1].split()]
    A = [[mp.mpf(0)] * s for _ in range(s)]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = x[q]; q += 1
    return A, x[q:q + s], x[q + s:q + 2 * s], x[q + 2 * s:q + 3 * s]


def read_method(fn):
    if open(fn).readline().startswith('# raw'):
        return read_raw(fn)
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = num(f[3])
        else:
            {'c': c, 'd': d, 'b': b}[f[0]][int(f[1]) - 1] = num(f[2])
    s = len(c)
    Am = [[A.get((i, j), mp.mpf(0)) for j in range(s)] for i in range(s)]
    return Am, [c[i] for i in range(s)], [d[i] for i in range(s)], [b.get(i, mp.mpf(0)) for i in range(s)]


def words(maxdeg):
    out = {0: ['']}
    for n in range(1, maxdeg + 1):
        out[n] = ['C' + w for w in out[n - 1]] + (['A' + w for w in out[n - 2]] if n >= 2 else [])
    return out


def colapply(w, x, A, c):
    s = len(c)
    for L in reversed(w):
        if L == 'C':
            x = [c[i] * x[i] for i in range(s)]
        else:
            x = [mp.fsum(A[i][j] * x[j] for j in range(i)) for i in range(s)]
    return x


def rowapply(r, w, A, c):
    s = len(c)
    for L in w:
        if L == 'C':
            r = [r[i] * c[i] for i in range(s)]
        else:
            r = [mp.fsum(r[i] * A[i][j] for i in range(j + 1, s)) for j in range(s)]
    return r


def pj_coeffs(j):
    # (J*)^2 t^j = [ (1-t) - (1-t^(j+2))/(j+2) ] / (j+1)
    co = [Fraction(0)] * (j + 3)
    co[0] += Fraction(1, j + 1) - Fraction(1, (j + 1) * (j + 2))
    co[1] += -Fraction(1, j + 1)
    co[j + 2] += Fraction(1, (j + 1) * (j + 2))
    return co


def rank(vecs, tol):
    if not vecs:
        return 0, None, None
    M = mp.matrix(vecs)
    S = mp.svd_r(M, compute_uv=False)
    S = sorted([abs(x) for x in S], reverse=True)
    r = sum(1 for x in S if x > tol)
    return r, (S[r - 1] if r > 0 else None), (S[r] if r < len(S) else None)


def main():
    fn = sys.argv[1]
    lmax = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    tol = mp.mpf(10) ** (-int(sys.argv[3]) if len(sys.argv) > 3 else -30)
    A, c, d, b = read_method(fn)
    s = len(c)
    one = [mp.mpf(1)] * s
    W = words(lmax)
    bhat = [b[i] - d[i] * (1 - c[i]) for i in range(s)]
    print(f'{fn}: s={s}')
    print(' l  dimE_l dimF_l | dimEhat_l dimFhat_l   (smallest kept / largest dropped singular values)')
    for l in range(0, lmax + 1):
        E = [colapply(w, one, A, c) for n in range(l + 1) for w in W[n]]
        Fv = []
        for j in range(0, l - 1):
            nu = [x - y / ((j + 1) * (j + 2)) for x, y in zip(colapply('A' + 'C' * j, one, A, c), colapply('C' * (j + 2), one, A, c))]
            for n in range(0, l - j - 2 + 1):
                for u in W[n]:
                    Fv.append(colapply(u, nu, A, c))
        Eh = [rowapply(d, w, A, c) for n in range(l + 1) for w in W[n]] + \
             [rowapply(b, w, A, c) for n in range(l) for w in W[n]]
        Fh = []
        for j in range(0, l - 1):
            co = pj_coeffs(j)
            r1 = rowapply(d, 'C' * j + 'A', A, c)
            r2 = [d[i] * mp.fsum(mp.mpf(a.numerator) / a.denominator * c[i] ** m for m, a in enumerate(co)) for i in range(s)]
            rj = [x - y for x, y in zip(r1, r2)]
            for n in range(0, l - j - 2 + 1):
                for u in W[n]:
                    Fh.append(rowapply(rj, u, A, c))
        for n in range(0, l):
            for u in W[n]:
                Fh.append(rowapply(bhat, u, A, c))
        rE, kE, dE = rank(E, tol); rF, kF, dF = rank(Fv, tol)
        rEh, kEh, dEh = rank(Eh, tol); rFh, kFh, dFh = rank(Fh, tol)
        fmt = lambda x: 'none' if x is None else mp.nstr(x, 2)
        print(f'{l:2d}  {rE:4d}  {rF:4d}  | {rEh:4d}  {rFh:4d}    E {fmt(kE)}/{fmt(dE)} F {fmt(kF)}/{fmt(dF)} Eh {fmt(kEh)}/{fmt(dEh)} Fh {fmt(kFh)}/{fmt(dFh)}')


if __name__ == '__main__':
    main()
