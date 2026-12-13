# Lower bound over Q for the points at Y = infinity (chart z = 1/Y):
# find b(z), c(z) in K[z]/(z^N), K = Q(beta) the field of the bad points (W = lc_Y D = lc_Y E = 0),
# with W, Dz, Ez, R1z all = 0 mod z^N.  Then Q[z,c,b]/(W,Dz,Ez,R1z,z^N) maps onto K[z]/(z^N) (dim_Q = N deg K).
include("parse.jl")
using Groebner
const N = parse(Int, ARGS[1])
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
lcY(f) = (d = degree(f, 1); sum((cc * monomial(R, [0, e[2], e[3]]) for (cc, e) in zip(coefficients(f), exponent_vectors(f)) if e[1] == d)))
LD, LE = lcY(D), lcY(E)
# candidate bad-point description from a (probabilistic) lex basis; everything is re-verified exactly below
S, (cs, bs) = polynomial_ring(QQ, ["c", "b"]; internal_ordering=:lex)
tocb(f) = sum(QQ(co) * cs^e[2] * bs^e[3] for (co, e) in zip(coefficients(f), exponent_vectors(f)))
G = groebner([tocb(W), tocb(LD), tocb(LE)], ordering=Lex())
println("lex basis: ", length(G), " elements, leading monomials ", [leading_monomial(g) for g in G])
uni = only([g for g in G if degree(g, 1) == 0])
lin = only([g for g in G if degree(g, 1) == 1])
Qb, x = polynomial_ring(QQ, "x")
mu = sum(coeff(uni, [0, k]) * x^k for k in 0:degree(uni, 2))
fa = factor(mu)
println("bad-point polynomial in b: degree ", degree(mu), ", irreducible over Q: ", length(fa) == 1 && all(v == 1 for (_, v) in fa))
K, beta = number_field(mu, "beta")
# c0 from the linear element: lin = l1(b) c + l0(b)
l1 = sum(coeff(lin, [1, k]) * beta^k for k in 0:degree(lin, 2))
l0 = sum(coeff(lin, [0, k]) * beta^k for k in 0:degree(lin, 2))
c0 = -l0 // l1
evalK(f, yv, cv, bv) = sum(K(co) * yv^e[1] * cv^e[2] * bv^e[3] for (co, e) in zip(coefficients(f), exponent_vectors(f)))
println("exact checks at (b, c) = (beta, c0): W = ", iszero(evalK(W, K(0), c0, beta)), ", lc_Y D = ", iszero(evalK(LD, K(0), c0, beta)),
        ", lc_Y E = ", iszero(evalK(LE, K(0), c0, beta)), ", lc_Y R1 = ", iszero(evalK(lcY(R1), K(0), c0, beta)))
Kz, z = polynomial_ring(K, "z")
# z-chart terms: (coefficient, z-power, c-power, b-power)
zterms(f) = (d = degree(f, 1); [(K(co), d - e[1], e[2], e[3]) for (co, e) in zip(coefficients(f), exponent_vectors(f))])
TW, TD, TE, TR = zterms(W), zterms(D), zterms(E), zterms(R1)
function evalz(T, cz, bz)
    maxc = maximum(t[3] for t in T); maxb = maximum(t[4] for t in T)
    Cp = [one(Kz)]; for k in 1:maxc; push!(Cp, mullow(Cp[end], cz, N)); end
    Bp = [one(Kz)]; for k in 1:maxb; push!(Bp, mullow(Bp[end], bz, N)); end
    s = zero(Kz)
    for (co, ez, ec, eb) in T
        ez >= N && continue
        s += co * shift_left(mullow(Cp[ec + 1], Bp[eb + 1], N - ez), ez)
    end
    truncate(s, N)
end
# Jacobian of (W, Dz) in (b, c) at z = 0: derivatives of W and of lc_Y D
dW_b = evalK(derivative(W, 3), K(0), c0, beta); dW_c = evalK(derivative(W, 2), K(0), c0, beta)
dD_b = evalK(derivative(LD, 3), K(0), c0, beta); dD_c = evalK(derivative(LD, 2), K(0), c0, beta)
detJ = dW_b * dD_c - dW_c * dD_b
println("Jacobian of (W, lc_Y D) in (b, c) at the bad point nonzero: ", !iszero(detJ))
bz = Kz(beta); cz = Kz(c0)
for n in 1:N-1
    rW = coeff(evalz(TW, cz, bz), n); rD = coeff(evalz(TD, cz, bz), n)
    # solve [dW_b dW_c; dD_b dD_c] [db; dc] = -[rW; rD]
    db = (-rW * dD_c + rD * dW_c) // detJ
    dc = (-rD * dW_b + rW * dD_b) // detJ
    global bz += db * z^n
    global cz += dc * z^n
end
resW, resD, resE, resR = evalz(TW, cz, bz), evalz(TD, cz, bz), evalz(TE, cz, bz), evalz(TR, cz, bz)
println("mod z^$N: W = 0: ", iszero(resW), ", Dz = 0: ", iszero(resD), ", Ez = 0: ", iszero(resE), ", R1z = 0: ", iszero(resR))
ordz(f) = iszero(f) ? "infinity (mod z^$N)" : string(findfirst(k -> !iszero(coeff(f, k)), 0:N-1) - 1)
println("orders in z of the residuals: W ", ordz(resW), ", Dz ", ordz(resD), ", Ez ", ordz(resE), ", R1z ", ordz(resR))
println("so dim_Q Q[z,c,b]/(W,Dz,Ez,R1z,z^$N) >= $(N) * $(degree(K)) = ", N * degree(K), " if all four vanish")
