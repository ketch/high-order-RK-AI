# write the extraneous factors of H' (integer primitive, bivariate in k, X) and norm bounds
include(joinpath(@__DIR__, "modeval.jl"))
cv, S, E, P, Q = make_curve()
Rkx, (k, X) = polynomial_ring(QQ, ["k", "X"])
toKX(pp) = (r = zero(Rkx); for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); r += cf * k^ex[1] * X^ex[2]; end; r)
RD, Dv = polynomial_ring(Rkx, "D")
toD(pp) = (r = zero(RD); for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); r += cf * k^ex[1] * X^ex[2] * Dv^ex[3]; end; r)
zp(f) = (d = reduce(lcm, [denominator(c) for c in coefficients(f)]); q = f * d; g = reduce(gcd, [numerator(c) for c in coefficients(q)]); q = divexact(q, QQ(g)); q)
pick(fa, dk, dX, tot) = [f for (f, m) in fa if degree(f, 1) == dk && degree(f, 2) == dX && total_degree(f) == tot]
L3 = pick(factor(toKX(S.n[6])), 2, 2, 3)
Ed = toD(E)
L11 = pick(factor(coeff(Ed, 0)), 8, 6, 14)   # placeholder, fixed below
L11 = [f for (f, m) in factor(coeff(Ed, 0)) if degree(f, 2) == 6]
rt = factor(resultant(Ed, toD(S.t)))
L22 = pick(rt, 16, 12, 22); L25 = pick(rt, 18, 14, 25)
delta = 6 * k * X^2 - 15 * k * X + 10 * k - 4 * X^3 + 9 * X^2 - 5 * X
@assert length(L3) == 1 && length(L11) == 1 && length(L22) == 1 && length(L25) == 1
fs = [("X", X, 58), ("delta", delta, 38), ("L25", zp(L25[1]), 13), ("L3", zp(L3[1]), 3), ("L11", zp(L11[1]), 1), ("L22", zp(L22[1]), 1), ("k", k, 58)]
open(joinpath(@__DIR__, "..", "data", "forced.txt"), "w") do io
    for (nm, f, m) in fs
        println(io, "factor ", nm, " ", m, " ", length(f))
        for (cf, ex) in zip(coefficients(f), exponent_vectors(f))
            println(io, ex[1], " ", ex[2], " ", numerator(cf))
        end
        println("factor ", nm, " mult ", m, " degs ", (degree(f, 1), degree(f, 2)), " terms ", length(f))
    end
end
l1(f) = sum(abs(numerator(c)) for c in coefficients(f))
bE, bP, bQ = log2(BigFloat(l1(E))), log2(BigFloat(l1(P))), log2(BigFloat(l1(Q)))
println("log2 |E|_1 = $bE, |P|_1 = $bP, |Q|_1 = $bQ")
println("bound bits on |H'|_1: ", 39 * bE + 21 * bP + 18 * bQ, "  plus 744: ", 744 + 39 * bE + 21 * bP + 18 * bQ)
