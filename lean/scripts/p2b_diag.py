"""Phase II part b: exact checks for proof.tex Sec. 5.4 (prop:cut, prop:geom, prop:supp).

1. Residual identities behind prop:cut(b) on a generic symbolic r-stage tableau (r = 4, 5, 6):
     R_w(u) := u^T w c - lam_w m_{|w|+1}(u),  m_k(u) = sum_i u_i c_i^k,
     R_w(A^T b)       = R_{Aw}(b) - lam_w R_{A C^{|w|}}(b)
     R_w((C-g I) b)   = R_{Cw}(b) - g R_w(b)
   (sums over all r stages; (A^T b)_r = 0 and ((C - c_r I) b)_r = 0, so restriction to the leading
   r-1 stages changes nothing).  Also the moment formulas m_j(A^T b) = m_{j+1}(b)/(j+1) + residual.
2. The word A^{r-2}: b^T A^{r-2} c = b_r a_{r,r-1} ... a_{32} c_2 (generic r = 4..7).
3. Scalar Groebner checks of prop:geom and prop:supp (r = 5, 6, 7), from the relations the
   proof derives (eq:cut for b, for u = A^T b, for A^T u; the stage relations; prop:cut(a) as
   'tm_j = U kappa_j').  Every support pattern S of (m_1..m_{r-1}) is tested.
4. Sanity: classical RK4 (r = 4) satisfies eq:cut with the lambda computed from the vector relation.
Run: python3 p2b_diag.py   (laptop, < 1 min)
"""
import itertools, sys
import sympy as sp

FAIL = 0
def ok(name, cond):
    global FAIL
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        FAIL += 1

def words(maxlen):
    out = [()]
    for l in range(1, maxlen + 1):
        out += list(itertools.product("AC", repeat=l))
    return out

def lam(w):
    # w = (Z1,...,Zl) acting as Z1(Z2(...Zl t)); eq:lambda
    val = sp.Integer(1); length = 0
    for Z in reversed(w):
        if Z == "A":
            val = val / (length + 2)
        length += 1
    return val

def tableau(r, name="a"):
    A = sp.zeros(r, r)
    for i in range(r):
        for j in range(i):
            A[i, j] = sp.Symbol(f"{name}{i+1}{j+1}")
    c = A * sp.ones(r, 1)
    return A, c

def act(A, C, w, v):
    for Z in reversed(w):
        v = (A if Z == "A" else C) * v
    return v

# ---------- 1. residual identities ----------
for r in (4, 5, 6):
    A, c = tableau(r)
    C = sp.diag(*c)
    b = sp.Matrix(sp.symbols(f"b1:{r+1}"))
    g = sp.Symbol("g")
    def mom(u, k):
        return sum(u[i] * c[i]**k for i in range(r))
    def R(w, u):
        return sp.expand((u.T * act(A, C, w, c))[0] - lam(w) * mom(u, len(w) + 1))
    allok1 = allok2 = True
    for w in words(r - 3):           # Wt_{r-1}: words of length <= r-3
        lhs = R(w, A.T * b)
        rhs = R(("A",) + w, b) - lam(w) * R(("A",) + ("C",) * len(w), b)
        allok1 &= sp.expand(lhs - rhs) == 0
        lhs2 = R(w, (C - g * sp.eye(r)) * b)
        rhs2 = R(("C",) + w, b) - g * R(w, b)
        allok2 &= sp.expand(lhs2 - rhs2) == 0
    ok(f"r={r}: R_w(A^T b) = R_Aw(b) - lam_w R_(A C^|w|)(b), |w|<=r-3", allok1)
    ok(f"r={r}: R_w((C-gI)b) = R_Cw(b) - g R_w(b), |w|<=r-3", allok2)
    ok(f"r={r}: (A^T b)_r = 0", (A.T * b)[r - 1] == 0)
    # moments of A^T b: m_j(A^T b) = b^T A C^{j-1} c = lam_{AC^{j-1}} m_{j+1}(b) + R_{AC^{j-1}}(b)
    okm = all(sp.expand(mom(A.T * b, j) - (mom(b, j + 1) / (j + 1) + R(("A",) + ("C",) * (j - 1), b))) == 0
              for j in range(1, r - 1))
    ok(f"r={r}: m_j(A^T b) = m_(j+1)(b)/(j+1) + R_(AC^(j-1))(b), j=1..r-2", okm)
    # pairing of the vector relation with C^{j-1}c: stage 1 contributes 0 (c_1 = 0)
    ok(f"r={r}: c_1 = 0", c[0] == 0)

# ---------- 2. the word A^{r-2} ----------
for r in range(4, 8):
    A, c = tableau(r)
    b = sp.Matrix(sp.symbols(f"b1:{r+1}"))
    v = c
    for _ in range(r - 2):
        v = A * v
    prod = b[r - 1] * c[1]
    for i in range(2, r):
        prod *= A[i, i - 1]
    ok(f"r={r}: b^T A^(r-2) c = b_r a_(r,r-1)...a_32 c_2", sp.expand((b.T * v)[0] - prod) == 0)
    ok(f"r={r}: lam(A^(r-2)) = 1/(r-1)!", lam(("A",) * (r - 2)) == sp.Rational(1, sp.factorial(r - 1)))

# ---------- 3. scalar Groebner checks ----------
def inconsistent(eqs, gens):
    G = sp.groebner(eqs, *gens, order="grevlex")
    return list(G.exprs) == [1]

def supp_system(r, S):
    """Relations the proofs of prop:geom / prop:supp use, for the support pattern S."""
    m = {j: sp.Symbol(f"m{j}") for j in range(1, r)}
    x, y, z = sp.symbols("x y z")            # c_r, c_{r-1}, c_{r-2}
    lam0, lam1, lam2 = sp.symbols("l0 l1 l2")  # lambda, tilde lambda, lambda of A^T u
    B, U, U2, V, W = sp.symbols("B U U2 V W")  # b_{r-1}, u_{r-1}=(A^Tb)_{r-1}=b_r a_{r,r-1}, u_{r-2}, (A^Tu)_{r-2}, (A^T b)_{r-2}
    kA, kA2, arr = sp.symbols("kA kA2 arr")   # a_{r-1,r-2}..c_2, a_{r-2,r-3}..c_2, a_{r-1,r-2}
    kap = {j: sp.Symbol(f"k{j}") for j in range(1, r)}
    kap2 = {j: sp.Symbol(f"kk{j}") for j in range(1, r)}
    tm = {j: m[j + 1] / (j + 1) for j in range(1, r - 1)}            # moments of u (r-1 stages)
    ttm = {j: tm[j + 1] / (j + 1) for j in range(1, r - 2)}           # moments of A^T u (r-2 stages)
    eqs = []
    nz = []
    for j in range(1, r):
        if j in S:
            nz.append(m[j])
        else:
            eqs.append(m[j])
    # prop:cut(a) on the blocks A_{1:r-1} and A_{1:r-2} (coordinate = last entry)
    eqs += [sp.numer(sp.together(tm[j] - U * kap[j])) for j in tm]
    eqs += [sp.numer(sp.together(ttm[j] - V * kap2[j])) for j in ttm]
    # V = (A^T u)_{r-2} = u_{r-1} a_{r-1,r-2}
    eqs.append(V - U * arr)
    # word A^{r-2} for b and A^{r-3} for u:  U*kA = m_{r-1}/(r-1)!, kA = arr*kA2
    eqs.append(U * kA - m[r - 1] / sp.factorial(r - 1))
    eqs.append(kA - arr * kA2)
    # eq:cut for b if some m_j != 0, 2 <= j <= r-1
    if any(j in S for j in range(2, r)):
        eqs += [(j + 1) * x * m[j] - (j + 1 - lam0) * m[j + 1] for j in range(1, r - 1)]
        eqs.append((y - x) * B - lam0 * U)
    # eq:cut for u (r-1 stages) if some tm_j != 0, 2 <= j <= r-2  <=> S meets [3, r-1]
    if r - 1 >= 3 and any(j in S for j in range(3, r)):
        eqs += [sp.numer(sp.together((j + 1) * y * tm[j] - (j + 1 - lam1) * tm[j + 1])) for j in range(1, r - 2)]
        eqs.append((z - y) * U2 - lam1 * V)
    # eq:cut for A^T u (r-2 stages) if some ttm_j != 0, 2 <= j <= r-3 <=> S meets [4, r-1]
    if r - 2 >= 3 and any(j in S for j in range(4, r)):
        w2 = sp.Symbol("c_rm3")
        eqs += [sp.numer(sp.together((j + 1) * z * ttm[j] - (j + 1 - lam2) * ttm[j + 1])) for j in range(1, r - 3)]
    gens = sorted({s for e in eqs + nz for s in sp.sympify(e).free_symbols} | {x}, key=str)
    return eqs, nz, gens, m, x

t_ = sp.Symbol("t_")
for r in (5, 6, 7):
    bad = []
    for k in range(0, r):
        for S in itertools.combinations(range(1, r), k):
            S = set(S)
            eqs, nz, gens, m, x = supp_system(r, S)
            Z = sp.Symbol("Zinv")
            prodnz = sp.Mul(*nz) if nz else sp.Integer(1)
            base = eqs + [Z * prodnz - 1]
            allowed = S <= {1, 2} or S <= {1, r - 1}
            incons = inconsistent(base, gens + [Z])
            if allowed:
                continue  # prop:supp allows (i)/(ii); nothing to check
            if r == 5 and S == {1, 2, 3, 4}:
                # (iii): consistent, and m_{j+1} = x m_j, x != 0 follow
                W = sp.Symbol("Winv")
                concl = [m[j + 1] - x * m[j] for j in range(1, 4)]
                good = not incons
                for g in concl:
                    good &= inconsistent(base + [W * g - 1], gens + [Z, W])
                good &= inconsistent(base + [x], gens + [Z])
                if not good:
                    bad.append(S)
                print(f"   r=5 S={{1,2,3,4}}: consistent={not incons}, geometric moments and x!=0 forced: {good}")
            else:
                if not incons:
                    bad.append(S)
    ok(f"prop:supp r={r}: every support pattern outside (i),(ii),(iii) is inconsistent", not bad)
    if bad:
        print("   offending patterns:", bad)

# prop:geom as stated (all moments nonzero): r=5 gives lambda = 0; r>=6 impossible -- covered above.

# ---------- 4. RK4 sanity check of eq:cut ----------
R = sp.Rational
A = sp.Matrix([[0, 0, 0, 0], [R(1, 2), 0, 0, 0], [0, R(1, 2), 0, 0], [0, 0, 1, 0]])
b = sp.Matrix([R(1, 6), R(1, 3), R(1, 3), R(1, 6)])
c = A * sp.ones(4, 1)
C = sp.diag(*c)
r = 4
Atb = A.T * b
lhs = (C - c[3] * sp.eye(4)) * b
lamv = lhs[2] / Atb[2]
ok("RK4: (C - c_4 I) b = lambda A^T b on stages 2..4", all(sp.simplify(lhs[i] - lamv * Atb[i]) == 0 for i in range(1, 4)))
mm = {j: sum(b[i] * c[i]**j for i in range(4)) for j in range(1, 4)}
ok(f"RK4: eq:cut moment relations (lambda={lamv})",
   all((j + 1) * c[3] * mm[j] - (j + 1 - lamv) * mm[j + 1] == 0 for j in range(1, 3)))

print("FAILURES:", FAIL)
sys.exit(1 if FAIL else 0)
