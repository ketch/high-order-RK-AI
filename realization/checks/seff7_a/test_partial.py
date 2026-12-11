"""Checker A, part (b): how c_2 enters the elementary weights in the partial chart (exact, sympy sparse polynomials).

Unknowns of the partial chart (s = 7): c_2, ..., c_7; at_i = c_2 a_i2 (i >= 3); bt = c_2 b_2; a_ij (i >= 3, 3 <= j < i);
b_3..b_7.  The (A, b) tableau is a_21 = c_2, a_i2 = at_i / c_2, a_i1 = c_i - a_i2 - sum_{j>=3} a_ij, b_2 = bt / c_2,
b_1 = 1 - b_2 - sum_{j>=3} b_j.

Direct: the weights of this tableau, computed in Q[..., c_2, w] with w standing for 1/c_2, then reduced modulo
c_2 w - 1 (canonical form: no monomial contains both c_2 and w).  Claim checked: (i) w does not occur (the weights
are polynomials in the chart unknowns); (ii) alpha(t) = Q_t(S_2, ..., S_6, other unknowns) with S_m = c_2^(m-1), where
Q_t is computed by my closed form (below) and contains no c_2, and every monomial of Q_t containing some S_m also
contains at_i or bt (so c_2 appears only through at_i c_2^(m-1) = a_i2 c_2^m and bt c_2^(m-1) = b_2 c_2^m, m >= 2).

Closed form (my derivation): a stage vector is (u0, u1, x_3..x_7) with x_1 = u0, x_2 = u0 + c_2 u1.  A maps
(u0, u1, x) to (0, u0, y), y_i = (c_i - sum_{j>=3} a_ij) u0 + at_i u1 + sum_{3<=j<i} a_ij x_j.  Hence the pair part of
Phi(t) is (1, 0) for t = ., (0, c_2^(m-1)) for the bushy tree with m leaves, (0, 0) otherwise; and
alpha = (1 - sum_{j>=3} b_j) u0 + bt u1 + sum_{j>=3} b_j x_j.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chk_lib import all_trees, order, leaves
from sympy import QQ
from sympy.polys.rings import ring

s, p = 7, 7
names = ["c2", "w"] + [f"c{i}" for i in range(3, s + 1)] + [f"at{i}" for i in range(3, s + 1)] + ["bt"] + \
        [f"a{i}_{j}" for i in range(3, s + 1) for j in range(3, i)] + [f"b{j}" for j in range(3, s + 1)] + \
        [f"S{m}" for m in range(2, 7)]
R, *gens = ring(",".join(names), QQ)
V = dict(zip(names, gens))
O, Z = R.one, R.zero
ic2, iw = names.index("c2"), names.index("w")
T = all_trees(p)

def reduce_cw(P):
    out = R.zero
    terms = {}
    for mon, cf in P.terms():
        m = list(mon); k = min(m[ic2], m[iw]); m[ic2] -= k; m[iw] -= k
        terms[tuple(m)] = terms.get(tuple(m), QQ(0)) + cf
    return R.from_dict({m: c for m, c in terms.items() if c != 0})

# direct
c = [Z, V["c2"]] + [V[f"c{i}"] for i in range(3, s + 1)]
A = [[Z] * s for _ in range(s)]
A[1][0] = V["c2"]
for i in range(3, s + 1):
    for j in range(3, i): A[i-1][j-1] = V[f"a{i}_{j}"]
    A[i-1][1] = V["w"] * V[f"at{i}"]
    A[i-1][0] = c[i-1] - A[i-1][1] - sum((A[i-1][j-1] for j in range(3, i)), Z)
b = [Z] * s
for j in range(3, s + 1): b[j-1] = V[f"b{j}"]
b[1] = V["w"] * V["bt"]
b[0] = O - b[1] - sum(b[2:], Z)
t0 = time.time()
APhi, al = {}, {}
for t in T:
    Phi = [O] * s
    for ch in t:
        Phi = [Phi[i] * APhi[ch][i] for i in range(s)]
    Phi = [reduce_cw(x) for x in Phi]
    APhi[t] = [reduce_cw(sum((A[i][j] * Phi[j] for j in range(i)), Z)) for i in range(s)]
    al[t] = reduce_cw(sum((b[i] * Phi[i] for i in range(s)), Z))
print(f"direct weights computed ({time.time() - t0:.1f} s)")

# closed form
def is_bushy(t): return all(ch == () for ch in t)
Sm = {1: O}
for m in range(2, 7): Sm[m] = V[f"S{m}"]
APx, alQ = {}, {}
for t in T:
    if t == ():
        u0, u1 = O, Z
    elif is_bushy(t):
        u0, u1 = Z, Sm[len(t)]
    else:
        u0, u1 = Z, Z
    x = {i: O for i in range(3, s + 1)}
    for ch in t:
        for i in range(3, s + 1): x[i] = x[i] * APx[ch][i]
    APx[t] = {i: (c[i-1] - sum((V[f"a{i}_{j}"] for j in range(3, i)), Z)) * u0 + V[f"at{i}"] * u1 +
                 sum((V[f"a{i}_{j}"] * x[j] for j in range(3, i)), Z) for i in range(3, s + 1)}
    alQ[t] = (O - sum((V[f"b{j}"] for j in range(3, s + 1)), Z)) * u0 + V["bt"] * u1 + \
             sum((V[f"b{j}"] * x[j] for j in range(3, s + 1)), Z)

sub = {V[f"S{m}"]: V["c2"] ** (m - 1) for m in range(2, 7)}
iS = [names.index(f"S{m}") for m in range(2, 7)]
iAT = [names.index(f"at{i}") for i in range(3, s + 1)] + [names.index("bt")]
nw = nc2Q = nbad = neq = 0
maxterms = 0
for t in T:
    D = al[t]
    maxterms = max(maxterms, len(D.terms()))
    if any(mon[iw] for mon, _ in D.terms()): nw += 1
    Q = alQ[t]
    if any(mon[ic2] for mon, _ in Q.terms()): nc2Q += 1
    for mon, _ in Q.terms():
        if any(mon[k] for k in iS) and not any(mon[k] for k in iAT): nbad += 1
    Qs = Q
    for m in range(2, 7):
        Qs = Qs.compose(V[f"S{m}"], V["c2"] ** (m - 1))
    if Qs != D: neq += 1
# also: entries of A Phi(t) (stages 3..7) agree with the closed form
nst = 0
for t in T:
    Phi_x = {i: APhi[t][i-1] for i in range(3, s + 1)}
    for i in range(3, s + 1):
        Q = APx[t][i]
        for m in range(2, 7): Q = Q.compose(V[f"S{m}"], V["c2"] ** (m - 1))
        if Q != Phi_x[i]: nst += 1
print(f"trees: {len(T)}; largest weight: {maxterms} terms")
print(f"(i)  weights containing w = 1/c_2 after reduction: {nw}  (claim: 0)")
print(f"(ii) closed form differs from direct weight: {neq} trees; stage entries (A Phi)_i, i >= 3, differing: {nst}")
print(f"     closed-form weights containing c_2 explicitly: {nc2Q}; monomials with S_m but no at_i/bt: {nbad}")
# which S_m actually occur, per order
occ = {}
for t in T:
    for mon, _ in alQ[t].terms():
        for m, k in zip(range(2, 7), iS):
            if mon[k]: occ.setdefault(m, set()).add(order(t))
print("     S_m occurring (m: orders of trees where it occurs):", {m: sorted(v) for m, v in sorted(occ.items())})
assert nw == 0 and neq == 0 and nst == 0 and nc2Q == 0 and nbad == 0
print("part (b): OK")
