"""Numerical test of HAND.md Sec. 5 (extension) on genuine points (proof checker): points u of Sp_N(5,6)
(N = 1, 2; from ~/rk_lowerbound/cs_out, c_s free) are extended by the Sec. 5 formulas to (b, A) with 7 stages;
check c_7 = 1, D(1)_{N-1} on stages 2..7, all spine conditions of Sp_{N-1}(6,7) (words of length <= 4).
usage: python check_extension_num.py <folder>"""
import sys, glob, os, math
import numpy as np
from numpy.polynomial import polynomial as Pn
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_red_rank import unpack, words
def img(w):
    p = np.array([0.0, 1.0])
    for z in reversed(w):
        p = Pn.polyint(p) if z == "A" else Pn.polymulx(p)
    return p
def Lm(m, f):  # int (1-t)^m/m! f
    return sum(co * math.factorial(a) / math.factorial(m + a + 1) for a, co in enumerate(f))
def wv(w, A, c):
    v = c.copy()
    for z in reversed(w):
        v = A @ v if z == "A" else c * v
    return v
for N in (1, 2):
    n = N - 1
    worst = 0.0; cnt = 0; mins = []
    for f in sorted(glob.glob(os.path.join(sys.argv[1], f"sol_p5_s6_n{N}_csfree_*.npy"))):
        A, u, c = unpack(np.load(f), 6)
        if np.min(np.abs(1 - c[1:])) < 1e-6:
            continue
        b = np.zeros(7); b[1:6] = N * u[1:6] / (1 - c[1:6])
        b12 = Lm(n, [0, 1]) - b[:6] @ c
        A2 = np.zeros((7, 7)); A2[:6, :6] = A
        for i in range(1, 6):
            A2[6, i] = (u[i] - sum(b[j] * A[j, i] for j in range(i + 1, 6))) / b12
        A2[6, 0] = 1 - A2[6, 1:6].sum()
        b[6] = b12; c2 = A2.sum(1)
        d1 = np.max(np.abs((A2.T @ b - (1 - c2) * b / N)[1:]))
        res = max(abs(b @ wv(w, A2, c2) - Lm(n, img(w))) for w in words(4))
        worst = max(worst, res, d1); cnt += 1; mins.append(abs(b12))
    print(f"Sp_{N}(5,6) -> Sp_{n}(6,7): {cnt} points extended; max(spine residual, |P(D(1) defect)|) = {worst:.1e}; "
          f"min |b_7| = {min(mins):.2e}")
