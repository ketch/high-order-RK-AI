"""k9_stored.py (check B): the role of K9 (dirk/order18_30/NOTES.md, Prop. 1(c)) on stored DIRK methods. [N]

For each tableau (A, b, c = A1, eta = 1) and its reflection: S_9 = span of pairs (w eta, w(J,t)1), |w| <= 9.
 (i)  distance of the last unit column e = e_n from the vector part E_9 (relative least-squares residual);
 (ii) if e is in E_9: its polynomial, compared with 90 b_n K9;
 (iii) R = rows supported on the stages 2..n-1 orthogonal to F_9 = {x: (x,0) in S_9}; the largest |r P(C)1| over an
      orthonormal basis of R, divided by |P(C)1|, for P = K9 and for control polynomials.
Prop. 1(c) needs E_9 = Ann(Fh_8), i.e. n = dim E_9 + dh_8 (true for the 32-stage order-18 methods if the dims of
stored_methods.log are right); for p >= 19 the statement is not claimed and serves as a control.
Usage: python3 k9_stored.py DPS files..."""
import sys, os, re
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stored_methods import load, order_of

K9c = [0, 1, -44, 616, -4004, 14014, -28028, 32032, -19448, 4862]

def s9(A, Cd, eta, kmax, tol):
    n = A.rows; P = kmax + 1
    basis = []; pairs = []
    def add(x, f):
        v = [x[i] for i in range(n)] + list(f); nv = mp.sqrt(mp.fsum(c * c for c in v)); w = list(v)
        for _ in range(2):
            for q in basis:
                d = mp.fsum(q[i] * w[i] for i in range(len(w))); w = [w[i] - d * q[i] for i in range(len(w))]
        nw = mp.sqrt(mp.fsum(c * c for c in w))
        if nw / nv > tol: basis.append([c / nw for c in w]); return True
        return False
    f0 = [mp.mpf(1)] + [mp.mpf(0)] * (P - 1); add(eta, f0); new = [(eta, f0)]
    for k in range(1, kmax + 1):
        cand = []
        for (x, f) in new:
            g = [mp.mpf(0)] + [f[j] / (j + 1) for j in range(P - 1)]; cand.append((A * x, g))
            g = [mp.mpf(0)] + [f[j] for j in range(P - 1)]; cand.append((mp.matrix([Cd[i] * x[i] for i in range(n)]), g))
        new = [(x, f) for (x, f) in cand if add(x, f)]
    X = mp.matrix(n, len(basis)); Fm = mp.matrix(P, len(basis))
    for j, q in enumerate(basis):
        for i in range(n): X[i, j] = q[i]
        for i in range(P): Fm[i, j] = q[n + i]
    return X, Fm

def nullspace(M, tol):
    """orthonormal basis (columns) of the null space of M (rows x cols), via SVD of M"""
    U, S, V = mp.svd_r(M, full_matrices=True)
    r = sum(1 for i in range(len(S)) if S[i] > tol)
    cols = M.cols
    N = mp.matrix(cols, cols - r)
    for j in range(r, cols):
        for i in range(cols): N[i, j - r] = V[j, i]
    return N, [S[i] for i in range(len(S))]

def run(fn, dps):
    mp.mp.dps = dps
    A, b, n, _ = load(fn); p = order_of(fn)
    c = [mp.fsum(A[i, j] for j in range(n)) for i in range(n)]
    tol = mp.mpf(10) ** (-dps // 3)
    print('=== %s (n = %d, p = %d)' % (fn, n, p))
    for side in ('left', 'right'):
        if side == 'left': AA, Cd, et, bn = A, c, mp.matrix([1] * n), b[0, n - 1]
        else:
            AA = mp.matrix(n, n)
            for i in range(n):
                for j in range(n): AA[i, j] = A[n-1-j, n-1-i]
            Cd = [1 - c[n-1-i] for i in range(n)]; et = mp.matrix([b[0, n-1-i] for i in range(n)]); bn = mp.mpf(1)
            # reflected tableau: weights are eta^T reversed = ones, so "b_n" of the reflected tableau is 1 (eta_1 of the original = 1)
        X, Fm = s9(AA, Cd, et, 9, tol)
        r = X.cols
        # (i) e_n in E_9?
        e = mp.matrix([0] * (n - 1) + [1])
        # least squares X alpha = e via normal equations on orthonormalized columns of X
        Ux, Sx, Vx = mp.svd_r(X)
        rk = sum(1 for i in range(len(Sx)) if Sx[i] > tol)
        alpha = mp.matrix(r, 1)
        for k in range(rk):
            coef = mp.fsum(Ux[i, k] * e[i] for i in range(n)) / Sx[k]
            for j in range(r): alpha[j] += coef * Vx[k, j]
        res = X * alpha - e; resn = mp.sqrt(mp.fsum(res[i]**2 for i in range(n)))
        poly = Fm * alpha
        target = [90 * bn * K9c[j] for j in range(10)]
        dpoly = max(abs(poly[j] - target[j]) for j in range(10)) / max(abs(t) for t in target)
        # (iii) rows on 2..n-1 orthogonal to F_9
        NF, svF = nullspace(Fm, tol)              # alpha with zero polynomial
        F9 = X * NF                                # n x d9
        d9 = F9.cols
        # rows r supported on 1..n-1 with r_1 = 0 ... restrict to coordinates 2..n-1 (indices 1..n-2)
        M = mp.matrix(d9, n - 2)
        for i in range(d9):
            for j in range(n - 2): M[i, j] = F9[j + 1, i]
        NR, svR = nullspace(M, tol)
        def test(polyc):
            v = [mp.fsum(polyc[j] * Cd[i]**j for j in range(len(polyc))) * et[i] for i in range(n)]
            vn = mp.sqrt(mp.fsum(x * x for x in v))
            return max(abs(mp.fsum(NR[j, k] * v[j + 1] for j in range(n - 2))) for k in range(NR.cols)) / vn
        legendre9 = [mp.mpf(x) for x in [-1, 90, -1980, 18480, -90090, 252252, -420420, 411840, -218790, 48620]]  # shifted P9
        controls = {'K9': K9c, 't^9': [0]*9 + [1], 't^2 L... (K9 shifted: t*K9 truncated)': [0] + K9c[:9],
                    'shifted Legendre P9': legendre9, 'K9 + t^9': [K9c[j] + (1 if j == 9 else 0) for j in range(10)]}
        print(' %s end: dim S_9 = %d, d_9 = %d, rows on 2..n-1 orthogonal to F_9: %d' % (side, r, d9, NR.cols))
        print('   (i) |X alpha - e_n| = %s   (ii) relative difference of the polynomial of e_n from 90 b_n K9: %s   (b_n = %s)' % (
            mp.nstr(resn, 3), mp.nstr(dpoly, 3), mp.nstr(bn, 8)))
        print('   (iii) ' + '; '.join('%s: %s' % (k, mp.nstr(test(v), 3)) for k, v in controls.items()))
    sys.stdout.flush()

if __name__ == '__main__':
    dps = int(sys.argv[1])
    for fn in sys.argv[2:]: run(fn, dps)
