# Checker B, round 7: msolve inputs (over F_p, p = 1000003) for the scale-zero systems, own derivation.
# Unknowns k, X, D, T, s (beta eliminated by the case equation), saturation variable z.
#   case A: n_1 != 0, beta = 6 - 2s, rows rho_2..rho_6 at c = 0;
#   case B: n_1 = 0, n_2 != 0, beta = 12 - 3s, rows rho_3..rho_6;
#   case C: n_1 = n_2 = 0, n_3 != 0, beta = 20 - 4s, rows rho_4..rho_6.
# rho_j at c = 0 (code/d2_derive.py): j(j-1) D T n_{j-2} + j D s n_{j-1} - j(j+1)(D+T) n_{j-1}
#   - beta n_j - (j+1) s n_j + (j+1)(j+2) n_j, with n_0 = 0.
# n_j(k, X): II-beta opening moments (code/iib7.jl iib_moments), made primitive.
# Saturation: z * k (k-1) X D T n_lead n_6 - 1 (n_lead = n_1, n_2, n_3 in cases A, B, C).
import sys
import sympy as sp

p = 1000003
k, X, D, T, s, z = sp.symbols("k X D T s z")
phi = 6 * k**2 - 15 * k + 10
a = [sp.Integer(1)]
b = [sp.Integer(0)]
for i in range(1, 6):
    Fi = k**i - k**3 * phi
    a.append(sp.expand(X * a[-1]))
    b.append(sp.expand(X * b[-1] + Fi))
L = lambda v: sp.expand(4 * v[5] - (9 + 6 * k) * v[4] + (5 + 15 * k) * v[3] - 10 * k * v[2])
La, Lb = L(a), L(b)
n = [sp.expand(a[j] * Lb - b[j] * La) for j in range(6)]   # n[0] = n_1, ..., n[5] = n_6
g = n[0]
for x in n[1:]:
    g = sp.gcd(g, x)
print("content of (n_1..n_6):", sp.factor(g))
n = [sp.cancel(x / g) for x in n]
nn = {0: 0}
nn.update({j: n[j - 1] for j in range(1, 7)})
print("total degrees of primitive n_j:", [sp.Poly(x, k, X).total_degree() for x in n])

def rho0(j, beta):
    return sp.expand(j * (j - 1) * D * T * nn[j - 2] + j * D * s * nn[j - 1] - j * (j + 1) * (D + T) * nn[j - 1]
                     - beta * nn[j] - (j + 1) * s * nn[j] + (j + 1) * (j + 2) * nn[j])

cases = {
    "A": ([rho0(j, 6 - 2 * s) for j in range(2, 7)], nn[1]),
    "B": ([nn[1]] + [rho0(j, 12 - 3 * s) for j in range(3, 7)], nn[2]),
    "C": ([nn[1], nn[2]] + [rho0(j, 20 - 4 * s) for j in range(4, 7)], nn[3]),
}
gens = (z, T, s, D, X, k)
def fmt(e):
    P = sp.Poly(sp.expand(e), *gens)
    terms = []
    for mon, cf in P.terms():
        cf = int(cf) % p
        if cf == 0:
            continue
        m = "*".join(f"{v}^{e}" if e > 1 else str(v) for v, e in zip(gens, mon) if e > 0)
        terms.append(str(cf) + ("*" + m if m else ""))
    out = "+".join(terms) if terms else "0"
    assert "(" not in out and ")" not in out
    return out
# affine pivot of rows 4-6 in (T, s, beta) and the pure opening divisor delta (extra saturation, variant "p")
piv = sp.Matrix([[j * (j - 1) * D * nn[j - 2] - j * (j + 1) * nn[j - 1], j * D * nn[j - 1] - (j + 1) * nn[j], -nn[j]] for j in (4, 5, 6)]).det()
piv = sp.expand(piv)
delta = 6 * k * X**2 - 15 * k * X + 10 * k - 4 * X**3 + 9 * X**2 - 5 * X
variant = sys.argv[2] if len(sys.argv) > 2 else ""
for name, (eqs, lead) in cases.items():
    extra = piv * delta if variant == "p" else (piv * delta * (X - k) if variant == "q" else (piv * delta * (D - T) if variant == "r" else 1))
    sat = sp.expand(z * k * (k - 1) * X * D * T * lead * nn[6] * extra - 1)
    with open(sys.argv[1] + f"/scalezero_{name}{variant}.ms", "x") as f:
        f.write(",".join(str(v) for v in gens) + "\n" + str(p) + "\n")
        f.write(",\n".join(fmt(e) for e in eqs + [sat]) + "\n")
    print("case", name, ": equations of total degree", [sp.Poly(e, *gens).total_degree() for e in eqs + [sat]])
