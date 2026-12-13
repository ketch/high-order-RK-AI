# Q18, compact curves (charts 1, 2, 3 = ordinary I-beta F2, II-alpha F2, II-beta F4; shapes f(k,u) and curves C(k,u)
# from the team's specs o14_a2_endcharts_b2/specs/chart{i}.json, confirmed there birational to the chart curves):
# exact integer normal, content, degrees and a proven coefficient bound for
#   S(k,u) = Res_c^(6,5)(Phi~, Phi~'),  Phi~ = sum_j K_j Mt_j c^(j-1),  Mt = M_int / contM,
#   M_int = maximal minors of Q(f) with the columns J f, t J f, J^2 f scaled by 60, 60, 420 (= 1512000 M),
#   R2(k) = Res_u^(7,DU)(C, S).
# [P] Bound (Hadamard on |k| = |u| = 1): |a_j| <= A_j = |K_j| l1(Mt_j); |S| <= (sum A_j^2)^(5/2) (sum ((j-1) A_j)^2)^3;
# each u-coefficient of S is bounded by the same number on |k| = 1 (Cauchy); |R2(k)| <= (sum_m l1(C_m)^2)^(DU/2) *
# ((DU+1) B_S^2)^(7/2) on |k| = 1, which bounds every coefficient of R2.
#   julia r2prep.jl i   -> writes r2/chart<i>_prep.json
using Nemo, JSON
include("util.jl")
const KC = [1, -27, 225, -825, 1485, -1287, 429]

function main()
    i = parse(Int, ARGS[1])
    d = JSON.parsefile("specs/chart$i.json")
    R, (k, u) = polynomial_ring(QQ, ["k", "u"])
    f = [qpoly(QP(x), R) for x in d["f"]]; C = qpoly(QP(d["C"]), R)
    @assert all(isone(denominator(c)) for x in f for c in coefficients(x))
    Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * (60 // (j + 1)); Q[j+2, 5] = f[j] * (60 // (j + 1))
        Q[j+2, 6] = f[j] * (420 // ((j + 1) * (j + 2)))
    end
    M = [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
    @assert all(isone(denominator(c)) for x in M for c in coefficients(x))
    g = reduce(gcd, M)
    gden = lcm([denominator(c) for c in coefficients(g)])
    g = g * gden
    g = g * (1 // gcd([numerator(c) for c in coefficients(g)]))
    println("chart $i: gcd of the seven integer minors: ", factor(g))
    # use the content in k only (the gcd), made primitive and monic up to sign
    Mt = [divexact(x, g) for x in M]
    @assert all(isone(denominator(c)) for x in Mt for c in coefficients(x))
    degk = maximum(degree(x, 1) for x in Mt if !iszero(x)); degu = maximum(degree(x, 2) for x in Mt if !iszero(x))
    DK = 11 * degk; DU = 11 * degu
    l1(x) = iszero(x) ? ZZ(0) : sum(abs(numerator(c)) for c in coefficients(x))
    A = [abs(KC[j]) * l1(Mt[j]) for j in 1:7]
    lg(x) = log2(BigFloat(x))
    logBS = 2.5 * lg(sum(a^2 for a in A)) + 3 * lg(sum(((j - 1) * A[j])^2 for j in 1:7))
    Cu = [sum((c * k^e[1] for (c, e) in zip(coefficients(C), exponent_vectors(C)) if e[2] == m); init=zero(R)) for m in 0:degree(C, 2)]
    logR = (DU / 2) * lg(sum(l1(x)^2 for x in Cu)) + 3.5 * (lg(DU + 1) + 2 * logBS)
    DR = degree(C, 1) * DU + degree(C, 2) * DK
    println("chart $i: Mt bidegree ($degk, $degu); S formal degrees (DK, DU) = ($DK, $DU); R2 degree bound $DR; ",
            "log2 |S| <= $(round(Float64(logBS); digits=1)); log2 |coeff R2| <= $(round(Float64(logR); digits=1))")
    # content as a polynomial in k (it must not involve u)
    @assert degree(g, 2) == 0
    gk = [string(numerator(coeff(g, [e, 0]))) for e in 0:degree(g, 1)]
    @assert all(isone(denominator(coeff(g, [e, 0]))) for e in 0:degree(g, 1))
    mkpath("r2")
    # the exact Mt (integer bivariate polynomials) as term lists [i, j, "num", "1"]
    open("r2/chart$(i)_Mt.json", "w") do io
        JSON.print(io, [[[e[1], e[2], string(numerator(c)), "1"] for (c, e) in zip(coefficients(x), exponent_vectors(x))] for x in Mt])
    end
    open("r2/chart$(i)_prep.json", "w") do io
        JSON.print(io, Dict("i" => i, "contk" => gk,
                            "DK" => DK, "DU" => DU, "DR" => DR, "logR" => Float64(logR), "degk" => degk, "degu" => degu))
    end
end
main()
