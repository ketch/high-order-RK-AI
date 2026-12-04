"""Numerical tests of the c_11-independent steps of cgpt/right-cut-proof-A.md on numerical Sp_n(8,11) points
(all have c_11 = 1), proof checker. Per point: irreducibility; (i) the row space S of the 7 left words of length
<= 2 (on stages 2..11): dim S, and injectivity of restriction to stages 7..11; (ii) right combinations of length
<= 2 vanishing on stages 2..5 with h != 0 exist (Lemma W, as in A'); (iii) for u in S with u_{8:11} = 0 (if
dim S = 5 this is the u of Sec. 2) and each such v: u^T (CA - AC - A^2) v = 0.
usage: python check_A_num.py <folder>"""
import sys, glob, os, re
import numpy as np
from numpy.polynomial import polynomial as Pn
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_red_rank import unpack, words, rank, null
def img(w):
    p = np.array([0.0, 1.0])
    for z in reversed(w):
        p = Pn.polyint(p) if z == "A" else Pn.polymulx(p)
    return p
def wv(w, A, c):
    v = c.copy()
    for z in reversed(w):
        v = A @ v if z == "A" else c * v
    return v
for f in sorted(glob.glob(os.path.join(sys.argv[1], "sol_p8_s11_n*_*.npy"))):
    A, b, c = unpack(np.load(f), 11)
    irr = rank(np.array([wv(w, A, c)[1:] for w in words(9)]), 1e-9)
    W2 = list(words(2))
    Rows = np.array([np.linalg.multi_dot([b] + [A if z == "A" else np.diag(c) for z in w] + [np.eye(11)]) if w else b
                     for w in W2])                     # 7 x 11
    dS = rank(Rows[:, 1:], 1e-9); dS7 = rank(Rows[:, 6:], 1e-9)
    V = np.array([wv(w, A, c) for w in W2]).T
    Hc = np.array([np.r_[img(w), np.zeros(4 - len(img(w)))] for w in W2]).T
    Y = null(V[1:5], 1e-10); hs = Hc @ Y
    rk_h = rank(hs, 1e-8)
    Ku = null(Rows[:, 7:].T, 1e-9)                    # combinations x with (x^T Rows) vanishing on 8..11
    comm = 0.0
    for x in Ku.T:
        u = x @ Rows
        for yv in Y.T:
            v = V @ yv
            comm = max(comm, abs(u @ ((np.diag(c) @ A - A @ np.diag(c) - A @ A) @ v)))
    print(f"{os.path.basename(f)}: irr {irr}/10 c11={c[10]:.3f} dim S={dS} dim S|7..11={dS7} "
          f"right-cut (v_2:5=0) dim={Y.shape[1]} rank h={rk_h} max|u^T(CA-AC-A^2)v|={comm:.1e}")
