# Check A, task B1 (Q8, Q9): the degree-612 place (p, X, D) = (1009, 7, 463) on k = 2X + 3, recomputed with own
# code: cubic of full degree, unique common residue node with R, unique common scale, opposite test.
# Positive control: deleting the trace leaves the local solution (membership holds), and the same code at a
# planted consistent point returns trace zero (see control section).
include(joinpath(@__DIR__, "place_tools.jl"))
p = 1009; F = GF(p)
X0 = F(7); k0 = 2X0 + 3
nF, e, pp = ordinary_moments(k0, X0)
println("e(k0, X0) = ", e, "  (pure direction guard; must be nonzero)")
FD, Dv = polynomial_ring(F, "D")
Mrows = rows36([FD(v) for v in nF], Dv)
Edet = det4(Mrows)
println("cubic: degree ", degree(Edet), ", roots ", [r for r in roots(Edet)])
# R(D) mod p: resultant in c of P, Q at each D -> polynomial via evaluation at all field elements is wasteful;
# instead test each root of E directly.
for D0 in roots(Edet)
    sol = local_solution(F, nF, D0)
    sol === nothing && (println("D = ", D0, ": first pivot u = 0"); continue)
    T, s, beta, v = sol
    P, Q = scale_polys_at(F, nF, D0, T, s, beta)
    Fc, cv = polynomial_ring(F, "c")
    Pc = sum(P[i]*cv^(i - 1) for i in 1:7); Qc = sum(Q[i]*cv^(i - 1) for i in 1:8)
    g = gcd(Pc, Qc)
    println("D = ", D0, ": T = ", T, ", deg P = ", degree(Pc), ", P(0) != 0: ", coeff(Pc, 0) != 0, ", deg Q = ", degree(Qc),
            ", scale gcd degree ", degree(g), ", D T (D-T)(D-X)(T-X) != 0: ", D0*T*(D0 - T)*(D0 - X0)*(T - X0) != 0)
    for c0 in roots(g)
        st, tr = opposite_test(F, nF, c0, T, s)
        println("   scale c = ", c0, ": opposite test ", st, ", trace determinant ", tr)
    end
end
# full node fibre: R(D) = Res_c(P, Q) modulo p from raw cofactors (formal degrees), gcd with the cubic
cvr = cofactors3(Mrows[2], Mrows[3], Mrows[4])
Dvals = FqFieldElem[]; Rvals = FqFieldElem[]
for d0 in 0:57
    D0 = F(d0)
    tt, ss, bb, uu = [evaluate(v, D0) for v in cvr]
    N = Nvector(nF, D0, tt, ss, bb, uu)
    P, Q = scale_polys(N, D0, tt, ss, bb, uu)
    push!(Dvals, D0); push!(Rvals, sylvester_res(P, Q))
end
Rp = interpolate(FD, Dvals, Rvals)
println("R(D) mod p: degree ", degree(Rp), "; gcd(cubic, R) = ", gcd(Edet, Rp))
# simplicity of X = 7 on the residual degree-612 factor (from first_pivot_line.jl output H; residual recomputed there)
