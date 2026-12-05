"""Phase II part b: exact checks for proof.tex Sec. 5.5 (prop:weights, lem:hforms, lem:66).

Moments are written with M(nu,k) := catMom nu k = k!/(nu+k+1)!  (Lean's catMom; the moments of
(1-t)^nu/nu!).  A polynomial weight (1-t)^nu q, q = sum_i q_i t^i, has moments
  m_k = sum_i q_i M(nu, k+i)   (Lean: momP nu d q k).
nu is a symbol throughout (rising factorials), so every identity holds for all nu >= 0.
Run: python3 p2b_weights.py   (laptop, a few seconds)
"""
import sys, itertools
import sympy as sp

FAIL = 0
def ok(name, cond):
    global FAIL
    print(("PASS " if cond else "FAIL ") + name, flush=True)
    if not cond:
        FAIL += 1

nu, x, t = sp.symbols("nu x t")
def M(k, a=nu):
    # k!/(a+k+1)! = 1/(a+1)! * k!/((a+2)...(a+k+1))
    return sp.factorial(k) / sp.rf(a + 1, k + 1) / sp.gamma(a + 1)
def momP(q, k, a=nu):
    return sum(qi * M(k + i, a) for i, qi in enumerate(q))
def zero(e):
    return sp.simplify(sp.gammasimp(sp.together(e))) == 0

# ---- P_nu: coefficients, orthogonality in catMom form (weight t (1-t)^nu) ----
P = [-24, 36*(nu+5), -12*(nu+5)*(nu+6), (nu+5)*(nu+6)*(nu+7)]
for i in range(3):
    ok(f"sum_k P_k M(nu, k+1+i) = 0, i={i}", zero(sum(P[k] * M(k + 1 + i) for k in range(4))))
ok("leading coefficient of P_nu is (nu+5)(nu+6)(nu+7) (nonzero for nu>=0)", sp.expand(P[3]-(nu+5)*(nu+6)*(nu+7))==0)
# Lean-friendly ratio form: M(k+1) = M(k) (k+1)/(nu+k+2)  (catMom_succ')
ok("catMom_succ': M(k+1) = M(k)(k+1)/(nu+k+2), k=0..6",
   all(zero(M(k + 1) - M(k) * (k + 1) / (nu + k + 2)) for k in range(7)))

# ---- prop:weights (d)(iii): the identity m_1 P(x) = sum_k P_k m_{k+1} = sum_i q_i sum_k P_k M(k+1+i)
q = sp.symbols("q0:3")
m1 = sp.Symbol("m1")
# if m_{k+1}(q) = m1 x^k for k=0..3 then m1 P(x) = 0: check the linear identity
lhs = sum(P[k] * momP(q, k + 1) for k in range(4))
ok("(d)(iii): sum_k P_k m_(k+1) = 0 identically for deg q <= 2", zero(lhs))
# consistency: the 4x4 matrix [M(1+k+i) (i<3) | x^k] has determinant = const(nu) * P_nu(x)
Mat = sp.Matrix(4, 4, lambda k, i: M(1 + k + i) if i < 3 else x**k)
d = sp.factor(sp.gammasimp(Mat.det()))
Px = sum(P[k] * x**k for k in range(4))
ratio = sp.simplify(sp.gammasimp(d / Px))
ok(f"(d)(iii): det[M(1+k+i) | x^k] / P_nu(x) is free of x: {ratio}", not ratio.has(x))
ok("(d)(iii): that ratio is nonzero", ratio != 0)

# ---- prop:weights (c), point-mass case: g = (t-x) q, deg q <= 1, coefficients (-x q0, q0 - x q1, q1)
q0, q1 = sp.symbols("q0 q1")
g = [-x*q0, q0 - x*q1, q1]
for i in range(3):
    ok(f"(c): sum_j g_j M(1+i+j) = m_(i+2) - x m_(i+1), i={i}",
       zero(sum(g[j] * M(1 + i + j) for j in range(3)) - (momP([q0, q1], i + 2) - x * momP([q0, q1], i + 1))))
ok("(c): g = 0 forces q = 0", sp.solve(g, [q0, q1], dict=True) == [{q0: 0, q1: 0}])

# ---- Hankel steps (cor:hankel(a)): consecutive vanishing moments m_a..m_{a+k-1}, deg q <= k-1 ----
for (a, k) in [(3, 3), (2, 3), (2, 4), (1, 4), (3, 2), (2, 2), (1, 3)]:
    H = sp.Matrix(k, k, lambda i, j: M(a + i + j))
    ok(f"Hankel det a={a}, k={k} nonzero (symbolic nu)", sp.simplify(sp.gammasimp(H.det())) != 0)

# ---- lem:hforms: solve the three linear conditions in each case ----
al, be, ga = sp.symbols("alpha beta gamma")
def conds(m):
    return [al*m[1] + be*m[2] + ga*m[3], al*m[2] + be*m[3] + ga*m[4],
            al*m[2]/2 + be*m[3]/3 + ga*m[4]/4]
mm = sp.symbols("mm1:5")
def sol(m, nz):
    S = sp.solve(conds(m), [al, be, ga], dict=True)
    return S
# S subset {1,2}, m2 != 0
m = {1: mm[0], 2: mm[1], 3: 0, 4: 0}
S = sol(m, None); ok(f"hforms S<={{1,2}}, m2!=0: alpha=beta=0 ({S})", S == [{al: 0, be: 0}])
m = {1: mm[0], 2: 0, 3: 0, 4: 0}
S = sol(m, None); ok(f"hforms S={{1}}: alpha=0 ({S})", S == [{al: 0}])
m = {1: mm[0], 2: 0, 3: 0, 4: mm[3]}
S = sol(m, None); ok(f"hforms S<={{1,4}}, m1 m4!=0: alpha=gamma=0 ({S})", S == [{al: 0, ga: 0}])
m = {1: 0, 2: 0, 3: 0, 4: mm[3]}
S = sol(m, None); ok(f"hforms S={{4}}: gamma=0 ({S})", S == [{ga: 0}])
m = {j: m1 * x**(j - 1) for j in range(1, 5)}
S = sol(m, None)
h = sp.expand((al*t + be*t**2 + ga*t**3).subs(S[0]))
ok(f"hforms point mass: h = gamma t(t-x)(t-x/2) ({S})", sp.expand(h - ga*t*(t - x)*(t - x/2)) == 0)
minor = sp.Matrix([[x, x**2, x**3], [x**2/2, x**3/3, x**4/4]])
ok("hforms point mass: the two conditions have rank 2 iff x != 0 (2x2 minor -x^4/6)",
   sp.expand(minor[:, :2].det() + x**4/6) == 0)
# point-mass representation: m_k = (m1/x) x^k, so int r f = (m1/x) f(x) for f in span{t..t^4}
ok("point-mass moments m_k = (m1/x) x^k for k=1..4", all(sp.simplify(m[k] - m1/x*x**k) == 0 for k in range(1, 5)))

# ---- lem:66(b): the left combinations of words of length <= 1 ----
# u_x = x0 b + xA A^T b + xC C b has weight x0 w_n + xA w_{n+1} + xC t w_n = (1-t)^n q_x / n!-normalized:
# moments: x0 M(n,k) + xA M(n+1,k) + xC M(n,k+1) = momP(n, [x0 + xA/(n+1), xC - xA/(n+1)], k)
n = sp.Symbol("n")
x0, xA, xC = sp.symbols("x0 xA xC")
okk = all(zero(x0*M(k, n) + xA*M(k, n + 1) + xC*M(k + 1, n)
               - momP([x0 + xA/(n + 1), xC - xA/(n + 1)], k, n)) for k in range(0, 6))
ok("lem:66(b): weight of u_x is (1-t)^n q_x with q_x = (x0 + xA/(n+1), xC - xA/(n+1)) (moments k=0..5)", okk)
S = sp.solve([x0 + xA/(n + 1), xC - xA/(n + 1)], [x0, xC], dict=True)
ok(f"lem:66(b): q_x = 0 iff x = xA*(-1/(n+1), 1, 1/(n+1)) (delta's coefficients) {S}",
   S == [{x0: -xA/(n + 1), xC: xA/(n + 1)}])
# delta_s = (A^T b)_s - (1 - c_s) b_s/(n+1) = -(1-c_s) b_s/(n+1)
A7 = sp.Matrix(7, 7, lambda i, j: sp.Symbol(f"a{i+1}{j+1}") if j < i else 0)
c7 = A7 * sp.ones(7, 1); b7 = sp.Matrix(sp.symbols("b1:8"))
ux = x0*b7 + xA*A7.T*b7 + xC*sp.diag(*c7)*b7
ok("lem:66(b): the stage-7 entry of u_x is b_7 (x0 + xC c_7) (A^T b vanishes at the last stage)",
   sp.expand(ux[6] - b7[6]*(x0 + xC*c7[6])) == 0)
dl = A7.T*b7 - (sp.eye(7) - sp.diag(*c7))*b7/(n + 1)
ok("eq:delta: delta_7 = -(1-c_7) b_7/(n+1)", sp.simplify(dl[6] + (1 - c7[6])*b7[6]/(n + 1)) == 0)
# eq:deltazero in catMom form: lam_{Aw} M(n,k+1) - lam_w (M(n,k) - M(n,k+1))/(n+1) = 0 with lam_{Aw} = lam_w/(k+1), k=|w|+1
k = sp.Symbol("k", integer=True, nonnegative=True)
for kk in range(1, 8):
    ok(f"eq:deltazero: M(n,k+1)/(k+1) = (M(n,k)-M(n,k+1))/(n+1), k={kk}",
       zero(M(kk + 1, n)/(kk + 1) - (M(kk, n) - M(kk + 1, n))/(n + 1)))

print("FAILURES:", FAIL)
sys.exit(1 if FAIL else 0)
