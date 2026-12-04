#!/usr/bin/env python3
"""Independent checks of the stage-cut tools in lean/notes/p2a_tools_blueprint.md:
lem:irr (a) strong form (node 41), lem:W (64), cor:Wdim (65/66), lem:rightcut (68, with the exact
identity dim T - dim E = dim phi(S)), lem:rank (b) (55) and lem:orbit (b) (58) plus U_k(delta) <= D_k (59)
on exactly constructed points of Cat_n(p,s), and the instantiation side conditions of section 3.
All arithmetic exact (fractions). Different method from p2a_checks.py: points of Cat_n(p,s) are built by
solving the (linear in b) order conditions for a random tableau with s = 2^(p-1) stages.
"""
import random, math
from fractions import Fraction as Fr
from check_p2a_linalg import *

random.seed(77)
fails = 0
def chk(name, ok):
    global fails
    if not ok:
        fails += 1; print("FAIL", name)
def rnd(): return Fr(random.randint(-5, 5), random.randint(1, 3))
def random_tab(s): return [[rnd() if j < i else Fr(0) for j in range(s)] for i in range(s)]
def catMom(n, k): return Fr(math.factorial(k), math.factorial(n + k + 1))
def Vdims(A, kmax):
    """dims of V_0..V_kmax via the recursion V_{k+1} = K Pc + A V_k + C V_k (lem:irr(a)), on vectors with
    x_1 = 0 (exact; avoids enumerating 2^k words). Cross-checked against word enumeration for k <= 6 below."""
    s = len(A); c = nodes(A)
    basis = [c]; dims = []
    for k in range(kmax + 1):
        R, _ = rref([v[1:] for v in basis], s - 1)
        basis = [[Fr(0)] + r for r in R]
        dims.append(len(basis))
        basis = [c] + [mulA(A, v) for v in basis] + [[ci * vi for ci, vi in zip(c, v)] for v in basis]
    return dims
def Vdims_words(A, kmax):
    s = len(A); return [rank([wvec(A, w)[1:] for w in words(k)], s - 1) for k in range(kmax + 1)]

# ---- lem:irr (a) strong form: strict increase until stabilization ------------------------------
for trial in range(30):
    s = random.randint(3, 8)
    A = random_tab(s)
    if trial % 3 == 1:                 # force structure: equal nodes on two stages
        g = rnd()
        for l in (1, 2): A[l][0] = g - sum(A[l][j] for j in range(1, l))
    if trial % 3 == 2: A[2][0] = -sum(A[2][j] for j in range(1, 2))   # c_3 = 0
    d = Vdims(A, s + 1)
    chk("Vdims recursion = word enumeration", d[:7] == Vdims_words(A, min(6, s + 1)))
    dimM = d[-1]
    k0 = next(k for k in range(len(d) - 1) if d[k + 1] == d[k])
    chk("strict increase then constant", all(d[k + 1] > d[k] for k in range(k0)) and all(d[k] == dimM for k in range(k0, len(d))))
    for a0 in range(len(d)):
        for k in range(a0, len(d)):
            chk("node 41", min(d[a0] + (k - a0), dimM) <= d[k])
    if s >= 2: chk("V_{s-2}=M", d[s - 2] == dimM)
print("lem:irr(a): 30 tableaux s<=8, strict increase until stabilization; node 41 inequality for all k0<=k")
# the 7-stage use (thm:A Step 2(c)): dim V_1 = 3 on an irreducible 7-stage block => V_4 = K^6
cnt = 0
for trial in range(10):
    A = random_tab(7); d = Vdims(A, 6)
    if d[-1] == 6 and d[1] == 3:
        chk("V_4 = K^6", d[4] == 6); cnt += 1
print(f"  thm:A Step 2(c) form: {cnt} irreducible 7-stage tableaux with dim V_1 = 3 have V_4 = K^6")

# ---- weight spaces ---------------------------------------------------------------------------
def Wbasis(A, q):
    """basis of W_q(A) = {u : u.wc = lam_w u.C^{|w|}c for |w| <= q-2}"""
    r = len(A); rows = []
    for w in words(q - 2):
        v = wvec(A, w); vc = wvec(A, 'C' * len(w))
        rows.append([v[i] - lam(w) * vc[i] for i in range(r)])
    return nullspace(rows, r)
def PW(A, q):
    B = [u[1:] for u in Wbasis(A, q)]
    return B, rank(B, len(A) - 1)

n_irr = n_red_viol = 0
for trial in range(40):
    r = random.randint(2, 7)
    A = random_tab(r)
    if trial % 4 == 3:                 # reducible: duplicate stage r-1 into r (equal rows)
        if r < 3: continue
        A[r - 1] = A[r - 2][:]
    irr = Vdims(A, r)[-1] == r - 1
    B, dPW = PW(A, r + 1)
    if irr:
        n_irr += 1
        chk("lem:W", dPW == 0)
        for q in range(2, r + 1):
            Bq, dq = PW(A, q)
            chk("cor:Wdim bound", dq <= r - q + 1)
            # injectivity of P u -> (u_q..u_r) = indices q-1..r-1
            chk("cor:Wdim inj", rank([u[q - 2:] for u in Bq], r - q + 1) == dq)
    else:
        n_red_viol += dPW > 0
print(f"lem:W, cor:Wdim: {n_irr} irreducible tableaux (r<=7) pass; reducible tableaux with P W_(r+1) != 0: {n_red_viol}")

# ---- lem:rightcut: dim T - dim E = dim phi(S) <= dim P W_{k'+2}(A_{1:r}) <= r-k'-1 -----------
def rightcut_dims(A, kp, r):
    W = list(words(kp))
    # v_y restricted to indices 1..r-1 ; h_y coefficients in degrees 1..kp+1
    Vrows = [[wvec(A, w)[i] for w in W] for i in range(1, r)]      # (r-1) x |W| ; y in nullspace
    Y0 = nullspace(Vrows, len(W))
    H = [[sum(y[a] * (lam(w) if len(w) + 1 == d else 0) for a, w in enumerate(W)) for d in range(1, kp + 2)] for y in Y0]
    dimE = rank(H, kp + 1)
    Ar = [row[:r] for row in A[:r]]
    S, dS = PW(Ar, kp + 2)
    c = nodes(Ar)
    phi = [[sum(u[i - 1] * c[i] ** (j + 1) for i in range(1, r)) for j in range(kp + 1)] for u in S]
    return dimE, dS, rank(phi, kp + 1)
for (s, kp, r) in [(12, 3, 6), (12, 2, 5), (12, 3, 7), (11, 2, 5), (9, 2, 5), (8, 1, 4), (8, 2, 4), (8, 4, 7)]:
    for trial in range(3):
        A = random_tab(s)
        if Vdims(A, s)[-1] != s - 1: continue
        dimE, dS, dphi = rightcut_dims(A, kp, r)
        chk(f"rightcut identity {(s,kp,r)}", kp + 1 - dimE == dphi)
        chk(f"rightcut bound {(s,kp,r)}", dphi <= dS <= r - kp - 1)
        print(f"  rightcut s={s} k'={kp} r={r}: dim T={kp+1} dim E={dimE} dim phi(S)={dphi} dim PW={dS} bound r-k'-1={r-kp-1}")

# ---- points of Cat_n(p,s): lem:rank(b), lem:orbit(b), U_k(delta) <= D_k --------------------
def point(n, p, s):
    while True:
        A = random_tab(s)
        W = list(words(p - 2))
        rows = [wvec(A, w) + [lam(w) * catMom(n, len(w) + 1)] for w in W]
        R, piv = rref(rows, s + 1)
        if s in piv: continue                       # inconsistent
        free = [j for j in range(s) if j not in piv]
        b = [Fr(0)] * s
        for f in free: b[f] = rnd()
        for i, cpos in enumerate(piv):
            b[cpos] = R[i][s] - sum(R[i][f] * b[f] for f in free)
        if all(dot(b, wvec(A, w)) == lam(w) * catMom(n, len(w) + 1) for w in W):
            return A, b
def momvec(n, N=24): return [catMom(n, k) for k in range(N)]
def adj(w, m):
    for Z in w:
        m = [m[k + 1] / (k + 1) for k in range(len(m) - 1)] if Z == 'A' else m[1:]
    return m
for (n, p, s) in [(0, 5, 16), (2, 5, 16), (1, 6, 32)]:
    A, b = point(n, p, s)
    irr = Vdims(A, s)[-1] == s - 1
    c = nodes(A)
    delta = [ui - (1 - ci) * bi / (n + 1) for ui, ci, bi in zip(lvec(A, 'A', b), c, b)]
    # eq:deltazero
    chk("deltazero", all(dot(delta, wvec(A, w)) == 0 for w in words(p - 3)))
    # orbit(b), k0 = 1: dim U_k(delta) >= k for 1 <= k <= p-2
    for k in range(1, p - 1):
        U = [lvec(A, w, delta)[1:] for w in words(k - 1)]
        chk(f"orbit(b) k={k}", rank(U, s - 1) >= k)
    for k in range(0, p - 1):
        W = list(words(k)); N = len(W)
        ux = [lvec(A, w, b) for w in W]                    # columns of x -> u_x
        rx = [adj(w, momvec(n))[:12] for w in W]           # moments of r_x (12 suffice: deg <= n+k)
        rho_rows = [[rx[a][m] for a in range(N)] for m in range(12)]
        kerrho = nullspace(rho_rows, N)
        dimR = rank([rx[a] for a in range(N)], 12)
        chk(f"lem:Rk dim (n={n},k={k})", dimR == k + 1)
        Dk = [[sum(x[a] * ux[a][i] for a in range(N)) for i in range(1, s)] for x in kerrho]
        dimD = rank(Dk, s - 1)
        if k >= 1:   # U_k(delta) <= D_k
            U = [lvec(A, w, delta)[1:] for w in words(k - 1)]
            chk("U_k(delta) <= D_k", rank(Dk + U, s - 1) == dimD)
        for j in range(s):
            if not (s - j <= p - k): continue
            tau_rows = [[ux[a][i] for a in range(N)] for i in range(s - j, s)]
            Kc = nullspace(tau_rows, N)
            rhoKc = rank([[sum(x[a] * rx[a][m] for a in range(N)) for m in range(12)] for x in Kc], 12)
            chk(f"rank(b) n={n} p={p} s={s} k={k} j={j}", (not irr) or dimD <= j + rhoKc - dimR)
    print(f"  point of Cat_{n}({p},{s}), irreducible={irr}: deltazero, orbit(b), lem:Rk, U_k(delta)<=D_k, rank(b) checked")

# ---- section 3 instantiation side conditions (Lean Nat arithmetic) ----------------------------
def leftcut_ok(p, s, k, j):   # node 60 hypotheses
    return 2 <= s and 1 <= k and k + 2 <= p and j < s and j <= 2 * k and s - j + k <= p
for (p, s, k, j, blk, order) in [(9, 12, 3, 6, 6, 6), (8, 11, 3, 6, 5, 5), (7, 9, 2, 4, 5, 5)]:
    chk(f"leftcut inst {(p,s,k,j)}", leftcut_ok(p, s, k, j) and s - j == blk and p - k == order)
def rank_ok(p, s, k, j): return k + 2 <= p and j < s and s - j + k <= p
for (p, s, k, j, blk, order) in [(8, 11, 2, 5, 6, 6), (6, 7, 1, 2, 5, 5)]:
    chk(f"rank inst {(p,s,k,j)}", rank_ok(p, s, k, j) and s - j == blk and p - k == order)
# lem:66(b): dim D_1 <= j + dim rho(Kc) - dim R_1 = 2 + 0 - 2
chk("66b count", 2 + 0 - (1 + 1) == 0)
# thm:A 2(b): orbit_b with k0 = 1, k = 2 needs k + 1 + k0 <= p
chk("A2b orbit", 2 + 1 + 1 <= 8)
def rightcut_ok(s, kp, r): return 2 <= r <= s and kp + 2 <= r
for (s, kp, r, Ebound) in [(12, 3, 6, 2), (11, 2, 5, 1), (9, 2, 5, 1), (12, 3, 7, 1)]:
    chk(f"rightcut inst {(s,kp,r)}", rightcut_ok(s, kp, r) and (kp + 1) - (r - kp - 1) == Ebound)
# leftid_right budgets k + k' + 2 <= p
for (k, kp, p) in [(3, 4, 9), (3, 3, 8), (2, 4, 8), (0, 4, 9)]:
    chk(f"budget {(k,kp,p)}", k + kp + 2 <= p)
print("section 3 instantiations: all side conditions hold")
print("FAILURES:", fails)
