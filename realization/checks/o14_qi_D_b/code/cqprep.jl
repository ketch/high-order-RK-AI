# Q18: the common-quartic component of ordinary II-beta F2 (chart 3), branch 2. Exact preparation.
# Chart coordinates (a,b) = (k,x) (normalized II-beta nodes); C3(k,x) = the (3,3) curve on which all flag minors
# vanish (team decomposition, FINDINGS 234; equal to remaining.json "common_quartic"); q* = t(t-1)(t-k)(t-x).
# [X] checks here: (1) q* lies in the opening plane <h, q> of the chart on C3 (all 3x3 minors of [h, q, q*] are
#     divisible by C3); hence the plane is <q*, t q*> (h = (t - 1/2) q*), and every member with f_5 != 0 is
#     (t - z) q* up to scale, z finite;
# (2) the tail T(k,x,z) = det[Q(f), J^2 q*] for f = (t - z) q* (J^2 V in Q(f): parent README Sec. 1 / interior
#     README "tail"), factored over Q;
# (3) degrees of the seven minors M_j(k,x,z) and the formal degrees and Hadamard bound for
#     S(k,x,z) = Res_c^(6,5)(Phi, Phi'),  E(k,x) = Res_z^(dT,66)(Tt, S),  F(k) = Res_x^(3,dxE)(C3, E),
#     Tt = T with its factors k, x, z (all powers) removed.
#   julia cqprep.jl  -> cq/prep.json
using Nemo, JSON
include("util.jl")
const KC = [1, -27, 225, -825, 1485, -1287, 429]

function main()
    R, (k, x, z) = polynomial_ring(QQ, ["k", "x", "z"])
    d = JSON.parsefile("team_b/data/chart3_F2.json")
    R2, (a, b) = polynomial_ring(QQ, ["a", "b"])
    h = [qpoly(QP(y), R2) for y in d["h"]]; q = [qpoly(QP(y), R2) for y in d["q"]]
    C3 = -18a^3 * b^2 + 12a^2 * b^3 + 36a^3 * b + 15a^2 * b^2 - 24a * b^3 - 18a^3 - 65a^2 * b + 25a * b^2 + 12b^3 + 37a^2 + 21a * b - 20a - 23b^2 + 10b
    # (remaining.json "common_quartic" curve, up to sign); compare with the team's PENCFAC (3,3) factor of chart 3 F2
    qs = [-a * b, a * b + a + b, -a - b - 1, one(R2), zero(R2)]
    Mx = matrix(R2, [[h[i], q[i], qs[i]][j] for i in 1:5, j in 1:3])
    ok = true
    for rows in [[1, 2, 3], [1, 2, 4], [1, 2, 5], [1, 3, 4], [1, 3, 5], [1, 4, 5], [2, 3, 4], [2, 3, 5], [2, 4, 5], [3, 4, 5]]
        m = det(Mx[rows, :])
        iszero(m) && continue
        fl, _ = divides(m, C3)
        ok &= fl
    end
    println("[X] q* in the opening plane <h, q> on C3 (all 3x3 minors divisible by C3): $ok")
    # h = (t - 1/2) q*
    hs = [-(1 // 2) * qs[1]; [qs[i-1] - (1 // 2) * qs[i] for i in 2:5]]
    println("[X] h = (t - 1/2) q* identically: ", all(iszero(hs[i] - h[i]) for i in 1:5))
    @assert ok
    # shape and tail over Q[k,x,z]
    qz = [-k * x, k * x + k + x, -k - x - 1, one(R)]
    f = [-z * qz[1]; [qz[i-1] - z * qz[i] for i in 2:4]; qz[4]]
    Q = zero_matrix(R, 7, 7)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1); Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    for j in 1:4; Q[j+2, 7] = qz[j] * QQ(1, (j + 1) * (j + 2)); end
    T = det(Q)
    println("[X] tail T = det[Q((t-z) q*), J^2 q*] factors as: ", factor(T))
    Tt = T
    for v in (k, x, z)
        while true
            fl, qq = divides(Tt, v); fl || break; Tt = qq
        end
    end
    Tt = Tt * (1 // content(Tt))   # rational scaling
    den = lcm([denominator(c) for c in coefficients(Tt)]); Tt = Tt * den
    println("    Tt = T / (k^a x^b z^c): degrees (k,x,z) = ($(degree(Tt,1)), $(degree(Tt,2)), $(degree(Tt,3)))")
    # minors with integer scaling (columns J f, t J f, J^2 f by 60, 60, 420)
    Qi = zero_matrix(R, 7, 6)
    for j in 1:5
        Qi[j, 1] = f[j]; Qi[j+1, 2] = f[j]; Qi[j+2, 3] = f[j]
        Qi[j+1, 4] = f[j] * (60 // (j + 1)); Qi[j+2, 5] = f[j] * (60 // (j + 1)); Qi[j+2, 6] = f[j] * (420 // ((j + 1) * (j + 2)))
    end
    M = [(-1)^(j - 1) * det(Qi[[r for r in 1:7 if r != j], :]) for j in 1:7]
    dM = [maximum(degree(m, v) for m in M) for v in 1:3]
    println("    minors: degrees (k,x,z) = $dM; integral: ", all(isone(denominator(c)) for m in M for c in coefficients(m)))
    l1(p) = sum(abs(numerator(c)) for c in coefficients(p))
    lg(y) = log2(BigFloat(y))
    A = [abs(KC[j]) * l1(M[j]) for j in 1:7]
    logBS = 2.5 * lg(sum(y^2 for y in A)) + 3 * lg(sum(((j - 1) * A[j])^2 for j in 1:7))
    DZS = 11 * dM[3]; DKS = 11 * dM[1]; DXS = 11 * dM[2]
    dT = degree(Tt, 3)
    Tz = [sum((c * k^e[1] * x^e[2] for (c, e) in zip(coefficients(Tt), exponent_vectors(Tt)) if e[3] == m); init=zero(R)) for m in 0:dT]
    logBE = (DZS / 2) * lg(sum(l1(y)^2 for y in Tz if !iszero(y))) + (dT / 2) * (lg(DZS + 1) + 2 * logBS)
    dkE = DZS * degree(Tt, 1) + dT * DKS; dxE = DZS * degree(Tt, 2) + dT * DXS
    C3k = sum((c * k^e[1] * x^e[2] for (c, e) in zip(coefficients(C3), exponent_vectors(C3))); init=zero(R))
    Cx = [sum((c * k^e[1] for (c, e) in zip(coefficients(C3), exponent_vectors(C3)) if e[2] == m); init=zero(R)) for m in 0:3]
    logBF = (dxE / 2) * lg(sum(l1(y)^2 for y in Cx)) + 1.5 * (lg(dxE + 1) + 2 * logBE)
    dF = 3 * dxE + 3 * dkE
    println("    formal degrees: S (k,x,z) = ($DKS, $DXS, $DZS); Tt z-degree $dT; E (k,x) = ($dkE, $dxE); F degree <= $dF")
    println("    log2 bounds: |S| <= $(round(Float64(logBS); digits=1)), |E| <= $(round(Float64(logBE); digits=1)), |coeff F| <= $(round(Float64(logBF); digits=1))")
    mkpath("cq")
    open("cq/prep.json", "w") do io
        JSON.print(io, Dict("Tt" => [[e[1], e[2], e[3], string(numerator(c))] for (c, e) in zip(coefficients(Tt), exponent_vectors(Tt))],
                            "C3" => [[e[1], e[2], string(numerator(c))] for (c, e) in zip(coefficients(C3), exponent_vectors(C3))],
                            "DZS" => DZS, "dT" => dT, "dxE" => dxE, "dF" => dF, "logF" => Float64(logBF)))
    end
end
main()
