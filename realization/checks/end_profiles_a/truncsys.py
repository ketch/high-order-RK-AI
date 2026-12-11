"""Checker A, end profiles: the first m stages of the reflected method as a system (A~, C~, eta~), and its
admissibility at k (realization/growth_measure/NOTES.md, Section 1), numerically.

Reflection (short_proofs.tex, eq. (reflection)): A~ = P A^T P, C~ = P (I - C) P, eta~ = P b^T (P reverses the
stages). Stage i' of the reflected method is stage n+1-i of the original. Truncation to the first m reflected
stages = the last m stages of the original method.
A word w gives the column w(A~, C~) eta~ and the polynomial w(J, t) 1. The system is admissible at k iff the
polynomial map is well defined on E_k, i.e. rank [V; P] = rank V, where V = the columns of all words of
length <= k and P = their polynomials (coefficients). Both ranks from the eigenvalues of Gram matrices of the
normalized stacked columns (each column (v_w; p_w) divided by |v_w|), cut at the largest gap (endsvd.cut_position,
with a sentinel 1e-dps appended so that all values can be kept).
Usage: python3 truncsys.py FILE m k [dps=150]
"""
import sys
import mpmath as mp
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from endsvd import setup, norm, cut_position

def main():
    fn, m, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    dps = 150
    for a in sys.argv[4:]:
        if a.startswith('dps='): dps = int(a[4:])
    mp.mp.dps = 2 * dps
    n, A, b, c, info = setup(fn)
    # reflected, truncated: reflected index i (0-based) <-> original n-1-i
    At = [[A[n - 1 - j][n - 1 - i] if j < i else mp.mpf(0) for j in range(m)] for i in range(m)]
    ct = [1 - c[n - 1 - i] for i in range(m)]
    eta = [b[n - 1 - i] for i in range(m)]
    # sanity: A~ eta~ = C~ eta~ on the truncation (D(1) of the original, rows n-m+1..n)
    h = max(abs(mp.fsum(At[i][j] * eta[j] for j in range(i)) - ct[i] * eta[i]) for i in range(m))
    opA = lambda v: [mp.fsum(At[i][j] * v[j] for j in range(i)) for i in range(m)]
    opC = lambda v: [ct[i] * v[i] for i in range(m)]
    J = lambda q: [mp.mpf(0)] + [q[i] / (i + 1) for i in range(len(q) - 1)]   # degree <= k kept (len k+1)
    T = lambda q: [mp.mpf(0)] + q[:-1]
    level = [(eta, [mp.mpf(1)] + [mp.mpf(0)] * k)]
    cols = list(level)
    for L in range(1, k + 1):
        nxt = []
        for v, q in level:
            nxt.append((opA(v), J(q))); nxt.append((opC(v), T(q)))
        level = nxt; cols += nxt
    def spectrum(withP):
        dim = m + (k + 1 if withP else 0)
        G = mp.matrix(dim, dim)
        for v, q in cols:
            nv = norm(v)
            if nv == 0:
                raise SystemExit('zero column for a word: the system is not admissible (polynomial nonzero?)')
            x = [t / nv for t in v] + ([t / nv for t in q] if withP else [])
            for i in range(dim):
                if x[i] == 0: continue
                for j in range(i, dim):
                    G[i, j] += x[i] * x[j]
        for i in range(dim):
            for j in range(i):
                G[i, j] = G[j, i]
        E = mp.eigsy(G, eigvals_only=True)
        ev = sorted([max(E[i], mp.mpf(0)) for i in range(dim)], reverse=True)
        s = [mp.sqrt(x / ev[0]) for x in ev]
        return s
    sV = spectrum(False); sVP = spectrum(True)
    # a sentinel at the arithmetic noise level lets the rule keep all values when the smallest one is far above it
    sentinel = mp.mpf(10) ** (-dps)
    with mp.workdps(dps):
        rV = min(cut_position(sV + [sentinel]), len(sV)); rVP = min(cut_position(sVP + [sentinel]), len(sVP))
    f = lambda x: mp.nstr(x, 2)
    print('file %s: last %d stages (reflected stages 1..%d), k=%d, %d words, max|A~eta~ - C~eta~| = %s' % (
        fn.split('/')[-1], m, m, k, len(cols), f(h)))
    print('  rank V = %d (s_%d = %s, s_%d = %s)' % (rV, rV, f(sV[rV - 1]), rV + 1, f(sV[rV]) if rV < len(sV) else '-'))
    print('  rank [V; P] = %d (s_%d = %s, s_%d = %s)' % (rVP, rVP, f(sVP[rVP - 1]), rVP + 1, f(sVP[rVP]) if rVP < len(sVP) else '-'))
    print('  dim E_%d = %d, d_%d = %d, admissible at %d: %s' % (k, rV, k, rV - k - 1, k, rV == rVP))

if __name__ == '__main__':
    main()
