# Check A, task B1 (Q7): ordinary II-beta, own computations for
#  (a) later pivots: Res_D(E, U) off the opening guards, its curves, the common node over the function field of the
#      first curve (all four affine pivots vanish there), and the place (1009, 6, 52) of the second curve;
#  (b) node coincidences D = 1, D = k (E(1), E(k)) and T = 1, T = k (Res_D(E, t - T u)) off the guards, with
#      the places of pivot-checks.log;
#  (c) opening lines X = k, X = 1, X = 1/2, k = 1/2 at the places of pivot-checks.log, testing every retained node.
# Guards stripped: k, k-1, X, delta (pure direction) and, for coincidences, D - X / T - X as in bb/README.md.
include(joinpath(@__DIR__, "place_tools.jl"))

Rk, (k, X, D) = polynomial_ring(QQ, ["k", "X", "D"])
n, e, p = ordinary_moments(k, X)
g = reduce(gcd, n); n = [divexact(v, g) for v in n]
M = rows36(n, D)
coefD(f, i) = coeff(f, [3], [i]); degD(f) = degree(f, 3)
Eraw = det4(M); E = divexact(Eraw, reduce(gcd, [coefD(Eraw, i) for i in 0:3]))
cof = cofactors3(M[2], M[3], M[4])
cc = reduce(gcd, [coefD(v, i) for v in cof for i in 0:degD(v)])
t, s0, b0, u = [divexact(v, cc) for v in cof]
U = divexact(u, reduce(gcd, [coefD(u, i) for i in 0:degD(u)]))
delta = 6k*X^2 - 15k*X + 10k - 4X^3 + 9X^2 - 5X
guards = [k, k - 1, X, delta]
bideg(f) = (degree(f, 1), degree(f, 2))
function offguard(f, extra = [])
    out = []
    for (p_, m_) in factor(f)
        total_degree(p_) == 0 && continue
        any(divides(gd, p_)[1] for gd in vcat(guards, extra)) && continue
        push!(out, (p_, m_))
    end
    return out
end
homog(f, num, den) = sum(coefD(f, i)*num^i*den^(degD(f) - i) for i in 0:degD(f))
isdiv(f, L) = f == 0 || divides(f, L)[1]

# all four affine pivots (3x3 determinants of the coefficient columns T, s, beta of each three-row choice)
affpiv = [cofactors3([M[j] for j in 1:4 if j != i]...)[4] for i in 1:4]

println("== (a) later pivots")
RU = resultant(E, U, 3)
cur = offguard(RU)
println("[X] Res_D(E, U) off the guards: bidegrees (k, X) and multiplicities ", [(bideg(p_), m_) for (p_, m_) in cur])
for (C, _) in cur
    # linear pseudo-remainder of E by U over the function field of C
    r = E; lcU = coefD(U, 2)
    while degD(r) >= 2
        d = degD(r); r = lcU*r - coefD(r, d)*D^(d - 2)*U
    end
    r1 = coefD(r, 1); r0 = coefD(r, 0)
    if isdiv(r1, C)
        println("   curve ", bideg(C), ": linear remainder degenerates")
        continue
    end
    common = isdiv(homog(E, -r0, r1), C) && isdiv(homog(U, -r0, r1), C)
    allpiv = all(isdiv(homog(v, -r0, r1), C) for v in affpiv)
    println("   curve ", bideg(C), ": common node -r0/r1 of E and U over the function field: ", common,
            "; all four affine pivots vanish there: ", allpiv)
end

# generic place test: opening (k0, X0) mod p, nodes = roots of the gcd of E and the given node polynomial
function place_nodes(pr, k0, X0, nodepoly; label = "")
    F = GF(pr); FD, Dd = polynomial_ring(F, "D")
    redp(f) = begin
        s = zero(FD)
        for (cf, ex) in zip(coefficients(f), exponent_vectors(f))
            s += F(numerator(cf))*inv(F(denominator(cf)))*F(k0)^ex[1]*F(X0)^ex[2]*Dd^ex[3]
        end
        s
    end
    Ep = redp(E); Np = redp(nodepoly)
    gg = gcd(Ep, Np)
    nF = [F(numerator(evaluate(v, [QQ(k0), QQ(X0), QQ(0)])))*inv(F(denominator(evaluate(v, [QQ(k0), QQ(X0), QQ(0)])))) for v in n]
    res = String[]
    for D0 in roots(gg)
        sol = nothing; piv = 0
        for om in 1:4
            sol = local_solution(F, nF, D0; omit = om)
            sol === nothing || (piv = om - 1; break)
        end
        sol === nothing && (push!(res, "D=$(D0): no affine pivot"); continue)
        T, s, beta, _ = sol
        P, Q = scale_polys_at(F, nF, D0, T, s, beta)
        Fc, cv = polynomial_ring(F, "c")
        Pc = sum(P[i]*cv^(i - 1) for i in 1:7); Qc = sum(Q[i]*cv^(i - 1) for i in 1:8)
        gs = gcd(Pc, Qc)
        gdT = D0*T != 0
        push!(res, "D=$(D0) pivot $(piv) DT!=0 $(gdT) scale degrees ($(degree(Pc)),$(degree(Qc))) gcd degree $(degree(gs))")
    end
    println("   ", label, " place ", (pr, k0, X0), ": cubic degree ", degree(Ep), ", node gcd degree ", degree(gg), "; ", join(res, "; "))
end
# the second later-pivot curve: ChatGPT's place
for (C, _) in cur
    F = GF(1009)
    v = numerator(evaluate(C, [QQ(6), QQ(52), QQ(0)]))
    if F(v) == 0
        place_nodes(1009, 6, 52, U; label = "later-pivot curve " * string(bideg(C)))
    end
end

println("== (b) node coincidences")
for (nm, f, extra) in (("D=1", evaluate(E, [k, X, one(k)]), [X - 1]), ("D=k", evaluate(E, [k, X, k]), [k - X]),
                       ("T=1", resultant(E, t - u, 3), [X - 1]), ("T=k", resultant(E, t - k*u, 3), [k - X]))
    cs = offguard(f, extra)
    println("[X] ", nm, ": curves off the guards, bidegrees and multiplicities ", [(bideg(p_), m_) for (p_, m_) in cs])
end
place_nodes(1009, 2, 452, D - 1; label = "D=1")
place_nodes(1009, 5, 458, D - k; label = "D=k")
place_nodes(1009, 6, 444, t - u; label = "T=1")
place_nodes(1009, 6, 52, t - u; label = "T=1")
place_nodes(1009, 6, 52, t - k*u; label = "T=k")
place_nodes(1009, 2, 738, t - k*u; label = "T=k")

println("== (c) opening lines (all nodes: roots of the cubic itself)")
for (nm, k0, X0) in (("X=k", 3, 3), ("X=1", 7, 1), ("X=1/2", 2, 505), ("k=1/2", 505, 8))
    place_nodes(1009, k0, X0, E; label = nm)
end
