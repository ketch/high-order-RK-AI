"""Extra: does al (Riemann-Liouville order of the stage-5 row) vary along Zhang's DIRK(10,11) family?
Uses the kernel saved by `t4_tangent.py zhang 10 keepO fixzeros savekernel` (explicit stages kept explicit,
a_nn = 0, c_n = 1). Central differences with h = 1e-30 along each orthonormal kernel vector.
Usage: python3 t6_alphavar.py"""
import sys, os, pickle
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
import rkb, t3_rl

mp.mp.dps = 150
d = pickle.load(open(os.path.join(os.path.dirname(__file__), "logs/kernel_zhang_fixzeros_keepO.pkl"), "rb"))
U, ker = d["U"], [[mp.mpf(x) for x in v] for v in d["ker"]]
A0, b0, *_ = rkb.zhang_exact()
n = len(b0)


def al5(A, b):
    out = []
    for tri in (rkb.left_triple, rkb.right_triple):
        Ar, Dr, zr = tri(A, b)
        P = rkb.profile(Ar, Dr, zr, 6, mp.mpf(10) ** -40)
        co = rkb.combined_orders(P["piv"], n)
        f = t3_rl.row_fit(Ar, Dr, zr, P, co, 5)
        assert f["dimrow"] == 1
        out.append(f["al"])
    return out


h = mp.mpf(10) ** -30
print("al(5) at the point: left %s, right %s" % tuple(mp.nstr(x, 12) for x in al5(A0, b0)))
D = []
for v in ker:
    vals = []
    for s in (1, -1):
        A, b = A0.copy(), b0.copy()
        for u, t in enumerate(U):
            if t[0] == "a":
                A[t[1], t[2]] += s * h * v[u]
            else:
                b[t[1]] += s * h * v[u]
        vals.append(al5(A, b))
    der = [(vals[0][i] - vals[1][i]) / (2 * h) for i in range(2)]
    D.append(der)
    print("d al/d eps: left %s, right %s, ratio right/left %s" % (mp.nstr(der[0], 6), mp.nstr(der[1], 6), mp.nstr(der[1] / der[0], 8) if der[0] != 0 else "-"))
M = mp.matrix([[x[0] for x in D], [x[1] for x in D]])
U2, S, V = mp.svd_r(M)
print("singular values of the 2 x %d derivative matrix: %s" % (len(D), [mp.nstr(S[i], 4) for i in range(2)]))
