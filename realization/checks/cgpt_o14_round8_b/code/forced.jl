# bivariate extraneous factors of H' over Q (own computation)
include(joinpath(@__DIR__, "modeval.jl"))
cv, S, E, P, Q = make_curve()
Rkx, (k, X) = polynomial_ring(QQ, ["k", "X"])
toKX(pp) = begin
    r = zero(Rkx)
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp))
        (ex[3] == 0 && ex[4] == 0) || error("D or c present")
        r += cf * k^ex[1] * X^ex[2]
    end
    r
end
RD, Dv = polynomial_ring(Rkx, "D")
toD(pp) = begin
    r = zero(RD)
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp))
        ex[4] == 0 || error("c present")
        r += cf * k^ex[1] * X^ex[2] * Dv^ex[3]
    end
    r
end
show_f(nm, pp) = begin
    fa = factor(pp)
    println(nm, ": unit ", unit(fa))
    for (f, m) in fa
        println("   mult ", m, " degs (k,X) ", (degree(f, 1), degree(f, 2)), " total ", total_degree(f), length(f) < 12 ? "  $f" : "")
    end
    fa
end
show_f("n6", toKX(S.n[6]))
Ed = toD(E)
show_f("E(0)", coeff(Ed, 0))
show_f("lc_D E", coeff(Ed, 3))
rt = resultant(Ed, toD(S.t)); show_f("Res_D(E,t)", rt)
ru = resultant(Ed, toD(S.u)); show_f("Res_D(E,u)", ru)
