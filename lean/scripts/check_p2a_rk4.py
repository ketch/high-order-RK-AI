#!/usr/bin/env python3
"""Sharp case of cor:Wdim / lem:rightcut: the classical RK4 tableau (a point of Cat_0(4,4)) as the leading
block A_{1:4} of a random 7-stage tableau, so P W_4(A_{1:4}) != 0 and the bound of lem:rightcut is attained.
Exact fractions; same formulas as check_p2a_cuts.py."""
import random
from fractions import Fraction as Fr
from check_p2a_linalg import *
random.seed(5)
fails = 0
def chk(name, ok):
    global fails
    if not ok:
        fails += 1; print("FAIL", name)
def rnd(): return Fr(random.randint(-5, 5), random.randint(1, 3))
def Vdims(A, kmax):
    s = len(A); return [rank([wvec(A, w)[1:] for w in words(k)], s - 1) for k in range(kmax + 1)]
def PW(A, q):
    r = len(A); rows = []
    for w in words(q - 2):
        v = wvec(A, w); vc = wvec(A, 'C' * len(w))
        rows.append([v[i] - lam(w) * vc[i] for i in range(r)])
    B = [u[1:] for u in nullspace(rows, r)]
    return B, rank(B, r - 1)
def rightcut_dims(A, kp, r):
    W = list(words(kp))
    Y0 = nullspace([[wvec(A, w)[i] for w in W] for i in range(1, r)], len(W))
    H = [[sum(y[a] * (lam(w) if len(w) + 1 == d else 0) for a, w in enumerate(W)) for d in range(1, kp + 2)] for y in Y0]
    Ar = [row[:r] for row in A[:r]]
    S, dS = PW(Ar, kp + 2); c = nodes(Ar)
    phi = [[sum(u[i - 1] * c[i] ** (j + 1) for i in range(1, r)) for j in range(kp + 1)] for u in S]
    return rank(H, kp + 1), dS, rank(phi, kp + 1)
h = Fr(1, 2)
rk4 = [[0, 0, 0, 0], [h, 0, 0, 0], [0, h, 0, 0], [0, 0, 1, 0]]
for trial in range(3):
    s = 7
    A = [[rnd() if j < i else Fr(0) for j in range(s)] for i in range(s)]
    for i in range(4):
        for j in range(4):
            A[i][j] = Fr(rk4[i][j])
    A4 = [r[:4] for r in A[:4]]
    b4 = [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)]
    chk("RK4 b in W_4", all(dot(b4, wvec(A4, w)) == lam(w) * dot(b4, wvec(A4, 'C' * len(w))) for w in words(2)))
    irr = Vdims(A, s)[-1] == s - 1
    S, dS = PW(A4, 4)
    chk("cor:Wdim attained", dS == 1)
    dimE, dS2, dphi = rightcut_dims(A, 2, 4)
    chk("rightcut identity/bound", 3 - dimE == dphi <= dS2 <= 1)
    print(f"RK4 block in 7-stage tableau (irreducible={irr}): dim P W_4(A_1:4)={dS}; "
          f"k'=2, r=4: dim T=3, dim E={dimE}, dim phi(S)={dphi}")
print("FAILURES:", fails)
