"""Numerical checks of the right-cut proof (NOTES Sec. 10) on numerical Sp_n(7,9) points (proof checker).
usage: python check_rightcut_num.py <folder with sol_p7_s9_n*_*.npy>
Per point: irreducibility; c_9; dim of P W_4(A_{1:5}) (Lemma W step 1 says <= 2); the right-cut space
{y in C^7 : v_{2:5} = 0} and the polynomials h it produces (step 1: some h != 0); the word identities
b^T A^j v = L(J^j h) (j<=3), b^T A^j C v = L(J^j(t h)) (j<=2), b^T A^j C A v = L(J^j(t J h)) (j<=1);
dim K and dim rho(K) (case (Z) when c_9 = 1); delta."""
import sys, glob, os, re, math, itertools
import numpy as np
from numpy.polynomial import polynomial as Pn
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_red_rank import unpack, words, rank, null, wstar

def img(w):
    p = np.array([0.0, 1.0])
    for z in reversed(w):
        p = Pn.polyint(p) if z == "A" else Pn.polymulx(p)
    return p
def Lf(f, n):  # int (1-t)^n f / n!
    return sum(co * math.factorial(a) / math.factorial(n + a + 1) for a, co in enumerate(f))
def wv(w, A, c, v):
    for z in reversed(w):
        v = A @ v if z == "A" else c * v
    return v
def pad(p, d=8):
    q = np.zeros(d); q[:len(p)] = p; return q

folder = sys.argv[1]
for f in sorted(glob.glob(os.path.join(folder, "sol_p7_s9_n*_*.npy"))):
    n = int(re.search(r"_n(\d+)_", f).group(1))
    A, b, c = unpack(np.load(f), 9)
    om = np.array([math.comb(n, i) * (-1) ** i / math.factorial(n) for i in range(n + 1)])
    W7 = list(words(2))
    V = np.array([wv(w, A, c, c.copy()) for w in W7]).T            # 9 x 7
    Hp = np.array([pad(img(w), 4) for w in W7]).T                   # coefficients of h, 4 x 7
    irr = rank(np.array([wv(w, A, c, c.copy())[1:] for w in words(7)]), 1e-9)
    # P W_4(A_{1:5}): u on stages 2..5 orthogonal to (wc/lam_w - C^|w| c) for non-pure-C |w| <= 2
    cons = []
    for w in W7:
        if "A" in w:
            lam = img(w)[len(w) + 1]
            cons.append((wv(w, A, c, c.copy()) / lam - c ** (len(w) + 1))[1:5])
    dimW4 = 4 - rank(np.array(cons), 1e-9)
    Y = null(V[1:5], 1e-10)                                         # right-cut space
    hs = Hp @ Y
    rk_h = rank(hs, 1e-8)
    # word identities for the first right-cut combination with h != 0
    y = Y[:, np.argmax(np.linalg.norm(hs, axis=0))]
    v = V @ y; h = Hp @ y
    e1 = max(abs(b @ np.linalg.matrix_power(A, j) @ v - Lf(Pn.polyint(h, j) if j else h, n)) for j in range(4))
    th = Pn.polymulx(h)
    e2 = max(abs(b @ np.linalg.matrix_power(A, j) @ (c * v) - Lf(Pn.polyint(th, j) if j else th, n)) for j in range(3))
    tJh = Pn.polymulx(Pn.polyint(h))
    e3 = max(abs(b @ np.linalg.matrix_power(A, j) @ (c * (A @ v)) - Lf(Pn.polyint(tJh, j) if j else tJh, n)) for j in range(2))
    # left cut: K (stages 6..9 killed), rho(K)
    U = np.array([np.linalg.multi_dot([b] + [A if z == "A" else np.diag(c) for z in w] + [np.eye(9)]) if w else b
                  for w in W7]).T
    Rm = np.zeros((n + 4, 7))
    for k, w in enumerate(W7):
        ws = wstar(w, om); Rm[:len(ws), k] = ws
    K = null(U[5:], 1e-9)
    delta = A.T @ b - (1 - c) * b / (n + 1)
    print(f"{os.path.basename(f)}: n={n} irr.rank={irr}/8 c9={c[8]:.12f} dimPW4(A1:5)={dimW4} "
          f"dim right-cut={Y.shape[1]} rank(h)={rk_h} v_{{2:5}}max={np.max(abs(v[1:5])):.1e} "
          f"word-id errs {e1:.1e} {e2:.1e} {e3:.1e} b^TA^3v={b @ np.linalg.matrix_power(A,3) @ v:.2e} "
          f"dimK={K.shape[1]} dim rho(K)={rank(Rm @ K, 1e-8)} |Pdelta|={np.max(abs(delta[1:])):.1e}")
