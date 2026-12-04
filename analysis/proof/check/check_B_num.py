"""Numerical tests of the machinery of cgpt/right-cut-proof-B.md on genuine order-9 methods (proof checker).
A 13-stage order-9 RK method is a point of Sp_0(9,13). Killing stages 7..13 (j = 7) with left words of
length <= 3 lands, as in the B proof, on the leading six stages at order 6 (Lemma Rank needs 9-3 >= 13-7).
Per method: irreducibility; dim K, dim rho(K), moment supports (m1..m5) of rho(K) (Sec. 8: {1,2} or {1,5});
c_6; dim P W_5(A_{1:6}) (<= 2); the right-cut space E (exact polynomials of right combinations of words of
length <= 3 vanishing on stages 2..6), dim E >= 2 and E vs the table; the pairing identities
b^T A^j C A^i v = L(J^j(t J^i h)) (i+j <= 3), H_j = b^T A^j v (j <= 4); delta^T w v = 0 (|w| <= 3)."""
import sys, glob, os, math, itertools
import numpy as np
from numpy.polynomial import polynomial as Pn
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_red_rank import words, rank, null, wstar

def load(f):
    A = {}; b = {}
    for line in open(f):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if p[0] == "a":
            A[(int(p[1]), int(p[2]))] = float(p[3])
        elif p[0] == "b":
            b[int(p[1])] = float(p[2])
    s = max(b)
    Am = np.zeros((s, s)); bv = np.zeros(s)
    for (i, j), v in A.items():
        Am[i - 1, j - 1] = v
    for i, v in b.items():
        bv[i - 1] = v
    return Am, bv, Am.sum(1)

def img(w):
    p = np.array([0.0, 1.0])
    for z in reversed(w):
        p = Pn.polyint(p) if z == "A" else Pn.polymulx(p)
    return p
def pad(p, d):
    q = np.zeros(d); q[:len(p)] = p; return q
def wv(w, A, c, v):
    for z in reversed(w):
        v = A @ v if z == "A" else c * v
    return v
Lf = lambda f: sum(co * math.factorial(a) / math.factorial(a + 1) for a, co in enumerate(f))  # n = 0

files = [f for f in sorted(glob.glob(sys.argv[1] + "/s13_p9_*.txt")) if any(l.startswith("a ") for l in open(f))][:int(sys.argv[2]) if len(sys.argv) > 2 else 12]
for f in files:
    A, b, c = load(f); s = len(c)
    irr = rank(np.array([wv(w, A, c, c.copy())[1:] for w in words(s - 2)]), 1e-9)
    L3 = list(words(3))
    U = np.array([np.linalg.multi_dot([b] + [A if z == "A" else np.diag(c) for z in w] + [np.eye(s)]) if w else b
                  for w in L3]).T
    om = np.array([1.0])
    Rm = np.zeros((6, len(L3)))
    for k, w in enumerate(L3):
        ws = wstar(w, om); Rm[:len(ws), k] = ws
    K = null(U[6:], 1e-9)
    RK = Rm @ K
    drho = rank(RK, 1e-8)
    # moments m1..m5 of rho(K) elements
    mom = np.array([[Lf(Pn.polymulx(pad(np.zeros(k), 1)) if False else Pn.polymul(col, np.r_[np.zeros(kk), 1.0])) for kk in range(1, 6)]
                    for col in RK.T])
    Mm = mom.T  # 5 x dimK
    sv = np.linalg.svd(Mm, compute_uv=False)
    supp = None
    if drho:
        Ub, S, Vt = np.linalg.svd(Mm)
        basis = Ub[:, :drho]
        supp = [k + 1 for k in range(5) if np.max(np.abs(basis[k])) > 1e-8 * np.max(np.abs(basis))]
    # P W_5(A_{1:6})
    cons = []
    for w in L3:
        if "A" in w:
            lam = img(w)[len(w) + 1]
            cons.append((wv(w, A, c, c.copy()) / lam - c ** (len(w) + 1))[1:6])
    dW5 = 5 - rank(np.array(cons), 1e-9)
    # right cut E
    V = np.array([wv(w, A, c, c.copy()) for w in L3]).T
    Hp = np.array([pad(img(w), 5) for w in L3]).T          # coefficients t^0..t^4
    Y = null(V[1:6], 1e-10)
    Eh = Hp @ Y
    dE = rank(Eh, 1e-8)
    Ub2, S2, _ = np.linalg.svd(Eh)
    Ebasis = Ub2[:, :dE]
    Esupp = [k for k in range(5) if np.max(np.abs(Ebasis[k])) > 1e-7]
    # identities for each right-cut combination
    e_id = 0.0; e_delta = 0.0
    delta = A.T @ b - (1 - c) * b
    for y in Y.T:
        v = V @ y; h = Hp @ y
        for j in range(5):
            e_id = max(e_id, abs(b @ np.linalg.matrix_power(A, j) @ v - Lf(Pn.polyint(h, j) if j else h)))
        for i in range(4):
            for j in range(4 - i):
                lhs = b @ np.linalg.matrix_power(A, j) @ (c * (np.linalg.matrix_power(A, i) @ v))
                g = Pn.polymulx(Pn.polyint(h, i) if i else h)
                e_id = max(e_id, abs(lhs - Lf(Pn.polyint(g, j) if j else g)))
        for w in words(3):
            e_delta = max(e_delta, abs(delta @ wv(w, A, c, v)))
    print(f"{os.path.basename(f)[:40]:40s} irr {irr}/{s-1} c6={c[5]:+.3e} dimK={K.shape[1]} dim rho(K)={drho} "
          f"supp(m) of rho(K)={supp} dimPW5(A1:6)={dW5} dimE={dE} E monomials={Esupp} "
          f"id.err={e_id:.1e} delta^T wv err={e_delta:.1e}")
