# Later pivots (bb/README.md "Finiteness when the first affine pivot vanishes"), own computation:
# factor Res_D(E, u) (u = primitive denominator cofactor of rows 4,5,6); for each factor off the guards:
#  (i) the common node from the linear pseudoremainder of E by u (over the function field) and whether the four
#      3x3 coefficient minors of rows 3..6 in (T, s, beta) vanish there identically (then rank <= 2);
#  (ii) otherwise a place (p, k0, X0): residue gcd of E and u, a nonzero later pivot, and the gcd of the two
#      unnormalized scale polynomials (rows 2 and 1 with theta = theta(c)) at that node.
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__, "opp.jl"))
S = build_source()
k, X, D, c = kk, XX, DD, cc
coefD(p, i) = coeff(p, [3], [i])
dvd(a, b) = iszero(b) || Nemo.divides(b, a)[1]
M4 = rows3to6(S.n, D)
# coefficient minors: the four 3-row choices of the 4x3 coefficient part (columns T, s, beta)
choices = [[2, 3, 4], [1, 3, 4], [1, 2, 4], [1, 2, 3]]   # rows (4,5,6), (3,5,6), (3,4,6), (3,4,5) of M4
pivs = [det3(M4[ch, 1:3]) for ch in choices]
r = resultant(S.E, S.u, 3)
gd = [k, k - 1, X, S.delta]
println("Res_D(E, u): total degree ", totdeg_kX(r))
facs = [(f, e) for (f, e) in factor(r)]
for (f, e) in facs
    isg = any(g -> dvd(f, g) && totdeg_kX(f) == totdeg_kX(g), gd)
    println("  factor: degrees (k, X) = (", degree(f, 1), ", ", degree(f, 2), "), total ", totdeg_kX(f), ", multiplicity ", e, isg ? "  [guard]" : "")
end
for (f, e) in facs
    totdeg_kX(f) <= 3 && continue
    println("== factor of degrees (", degree(f, 1), ", ", degree(f, 2), ")")
    # (i) linear pseudoremainder
    lu = coefD(S.u, 2); rr = S.E
    while degree(rr, 3) >= 2
        dr = degree(rr, 3); rr = lu * rr - coefD(rr, dr) * D^(dr - 2) * S.u
    end
    a1 = coefD(rr, 1); a0 = coefD(rr, 0)
    println("  pseudoremainder leading coefficient divisible by the factor: ", dvd(f, a1))
    subs(p) = (dp = degree(p, 3); sum(coefD(p, i) * (-a0)^i * a1^(dp - i) for i in 0:dp))
    if !dvd(f, a1)
        println("  E, u vanish at the node mod factor: ", dvd(f, subs(S.E)), " ", dvd(f, subs(S.u)))
        println("  four coefficient minors vanish at the node mod factor: ", [dvd(f, subs(pv)) for pv in pivs])
        println("  4x4 augmented minors (all 3x3 of rows 3..6) vanish at the node mod factor: ",
                all(dvd(f, subs(det3(M4[ch, cs]))) for ch in choices for cs in ([1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4])))
    end
    # (ii) a place
    found = 0
    for p in (1009, 1013, 1019, 1021), k0i in 2:40
        found >= 2 && break
        F = GF(p); Fx, xv = polynomial_ring(F, "x"); Fd, Dv = polynomial_ring(F, "D"); Fc, cv = polynomial_ring(F, "c")
        k0 = F(k0i)
        fx = sum(fq(F, cf) * k0^ex[1] * xv^ex[2] for (cf, ex) in zip(coefficients(f), exponent_vectors(f)))
        degree(fx) == degree(f, 2) || continue
        for (g, eg) in factor(fx)
            (degree(g) == 1 && eg == 1) || continue
            X0 = -coeff(g, 0) // coeff(g, 1)
            sp(pp) = sum(fq(F, cf) * k0^ex[1] * X0^ex[2] * Dv^ex[3] for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)))
            Ep = sp(S.E); up = sp(S.u)
            degree(Ep) == 3 || continue
            gg = gcd(Ep, up)
            degree(gg) == 1 || (println("  place p=$p k0=$k0 X0=$X0: residue gcd(E,u) degree ", degree(gg)); continue)
            D0 = -coeff(gg, 0) // coeff(gg, 1)
            nv = [sum(fq(F, cf) * k0^ex[1] * X0^ex[2] for (cf, ex) in zip(coefficients(S.n[j]), exponent_vectors(S.n[j]))) for j in 1:6]
            Mn = matrix(F, 4, 4, [evaluate(sp(M4[i, j]), D0) for i in 1:4, j in 1:4])
            pv = [det(Mn[ch, 1:3]) for ch in choices]
            jp = findfirst(!iszero, pv)
            msg = "  place p=$p k0=$k0 X0=$X0: node D0=$D0, pivots nonzero $(map(!iszero, pv))"
            if jp === nothing
                println(msg, " (all pivots vanish)"); found += 1; continue
            end
            sol = solve(Mn[choices[jp], 1:3], -Mn[choices[jp], 4:4]; side = :right)
            T0, s0, be0 = sol[1, 1], sol[2, 1], sol[3, 1]
            # unnormalized scale polynomials: row 2 and row 1 with theta = theta(c)
            th = sum(fq(F, W0[j]) * cv^j * nv[j] for j in 1:6)
            Jf1 = sum(fq(F, WJ[j]) * cv^j * nv[j] for j in 1:6); f1 = sum(fq(F, WF1[j]) * cv^j * nv[j] for j in 1:6)
            P2 = 2 * D0 * T0 * th + 2 * (D0 * s0 - 3 * (D0 + T0)) * nv[1] + (3 * (4 - s0) - be0) * nv[2]
            Q1 = D0 * (cv * T0 * Jf1 + (s0 - 2) * th + (1 - cv * T0) * fq(F, KAPPA) * f1) - 2 * T0 * th - (2 * (s0 - 3) + be0) * nv[1]
            unused = setdiff(1:4, choices[jp])[1]
            resid = sum(Mn[unused, j] * [T0, s0, be0, one(F)][j] for j in 1:4)
            println(msg, ", pivot used ", jp, ", unused row residual zero ", iszero(resid), ", D0*T0 != 0 ", !iszero(D0 * T0),
                    ", deg P ", degree(P2), ", deg Q ", degree(Q1), ", deg gcd_c ", degree(gcd(P2, Q1)))
            found += 1
            found >= 2 && break
        end
    end
end
