"""Search for beta != 0 whose conjugate gamma = beta*e*beta^(-1) has the classical Hankel profile
r(j,k) = min(j,k)+1 for all j + k <= p-1 (numerical, float64 + scipy least_squares).

Classical profile <=> for each maximal block (j, p-1-j), q = min(j, p-1-j): the Schur complement of the stability
block S = (gamma(A^(i+m)))_{i,m<=q} = (1/(i+m+1)!) vanishes:
   gamma(t_{uv}) - sum_{i,m<=q} gamma(t_{u A^m}) (S^-1)_{m,i} gamma(t_{A^i v}) = 0   for all rows u, columns v.
(S is invertible; every smaller block lies in a maximal one whose classical rank equals its own; see NOTES.md.)
We add |beta|^2 = eps^2 and solve from random starts.  A solution with residual ~1e-14 for eps not small means the
classical-profile locus is not just beta = 0.  Usage: python3 classical_curve.py <p> <eps> <nstarts> [seed] [kind]
(kind = generic or H: restrict beta to the D(1) relations).
"""
import sys, random, math
import numpy as np
from scipy.optimize import least_squares
import catlib as L
from profiles import sampler
from catlib import Mod


def setup(p, kind):
    unk = [t for n in range(2, p) for t in L.cats_of_order(n)]
    if kind == 'generic':
        B = np.eye(len(unk))
    else:
        # basis of the D(1) subspace over Q (relations beta(Aw) = -beta(Cw)): free = C-words
        idx = {t: i for i, t in enumerate(unk)}
        cols = []
        for t in unk:
            pass
        # build via words: free values on C-leading trees; A-leading of order <= p-1 set to minus
        free = []
        for n in range(2, p):
            for w in L.words(n - 1):
                if len(w) == n - 1 and w[0] == 'C':
                    free.append(w)
        B = np.zeros((len(unk), len(free)))
        for jf, w in enumerate(free):
            B[idx[L.word_tree(w)], jf] += 1.0
            B[idx[L.word_tree('A' + w[1:])], jf] -= 1.0
        # dedupe identical trees (word ending ambiguity) by rank check
    blocks = []
    for j in range(p):
        k = p - 1 - j
        q = min(j, k)
        rows = L.words(j)
        cols = [v for v in L.words(k) if not v.endswith('C')]
        S = np.array([[1.0 / math.factorial(i + m + 1) for i in range(q + 1)] for m in range(q + 1)])
        Sinv = np.linalg.inv(S)          # (S^-1)_{m,i}, S symmetric
        blocks.append((rows, cols, q, Sinv))
    return unk, B, blocks


def gamma_of(x, p, unk, B):
    bv = B @ x
    beta = {t: 0.0 for t in L.all_cats(p)}
    for t, v in zip(unk, bv):
        beta[t] = float(v)
    return L.conjugate(beta, p, one=1.0, zero=0.0)


def residual(x, p, unk, B, blocks, eps):
    g = gamma_of(x, p, unk, B)
    res = []
    for rows, cols, q, Sinv in blocks:
        Ua = np.array([[g[L.word_tree(u + 'A' * m)] for m in range(q + 1)] for u in rows])
        Va = np.array([[g[L.word_tree('A' * i + v)] for v in cols] for i in range(q + 1)])
        H = np.array([[g[L.word_tree(u + v)] for v in cols] for u in rows])
        res.append((H - Ua @ Sinv @ Va).ravel())
    res.append(np.array([(x @ x - eps ** 2) / eps]))
    return np.concatenate(res)


def main():
    p = int(sys.argv[1]); eps = float(sys.argv[2]); ns = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    kind = sys.argv[5] if len(sys.argv) > 5 else 'generic'
    unk, B, blocks = setup(p, kind)
    rng = np.random.default_rng(seed)
    print('p=%d eps=%g kind=%s: %d parameters, %d residuals' % (p, eps, kind, B.shape[1],
          len(residual(np.ones(B.shape[1]) * 0.01, p, unk, B, blocks, eps))))
    best = None
    for st in range(ns):
        x0 = rng.standard_normal(B.shape[1]); x0 *= eps / np.linalg.norm(x0)
        sol = least_squares(residual, x0, args=(p, unk, B, blocks, eps), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
        r = np.max(np.abs(sol.fun))
        print('start %d: max|res| = %.2e, |beta| = %.3e, max|beta| = %.3e' % (st, r, np.linalg.norm(sol.x), np.max(np.abs(B @ sol.x))))
        if best is None or r < best[0]:
            best = (r, sol.x)
    np.save('classical_curve_best_p%d_%s.npy' % (p, kind), best[1])



def local_dim(p, kind='generic'):
    """Numerical dimension of the solution set at the stored best point: parameters minus Jacobian rank
    (residuals without the norm equation)."""
    unk, B, blocks = setup(p, kind)
    x = np.load('classical_curve_best_p%d_%s.npy' % (p, kind))
    f = lambda y: residual(y, p, unk, B, blocks, 1.0)[:-1]
    h = 1e-6
    J = np.array([(f(x + h * ei) - f(x - h * ei)) / (2 * h) for ei in np.eye(len(x))]).T
    sv = np.linalg.svd(J, compute_uv=False)
    return len(x), sv


if __name__ == '__main__':
    main()
