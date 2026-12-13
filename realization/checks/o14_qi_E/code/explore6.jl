# Exploration 6: Groebner.jl change matrices mod p (cofactor certificates): sizes and times.
include("parse.jl")
using Groebner
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
p = parse(Int, ARGS[1])
Fp = Native.GF(p)      # nmod-based prime field
Rp, (Yp, cp, bp) = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
Fl = [red(W), red(D), red(E), red(R1)]
t = @elapsed (G, Mch) = groebner_with_change_matrix(Fl)
println("Y-chart: GB ", length(G), " elements, change matrix ", size(Mch), ", ", round(t, digits=1), " s")
println("   cofactor terms total ", sum(length(x) for x in Mch), ", max total degree ", maximum(total_degree(x) for x in Mch if !iszero(x)))
t = @elapsed ok = all(G[i] == sum(Mch[i, j] * Fl[j] for j in 1:4) for i in 1:length(G))
println("   identity check ", ok, " (", round(t, digits=1), " s)")
flush(stdout)
Rz, (z, cz, bz) = polynomial_ring(Fp, ["z", "c", "b"]; internal_ordering=:degrevlex)
function zchart(f)
    d = degree(f, 1); C = MPolyBuildCtx(Rz)
    for (co, ex) in zip(coefficients(f), exponent_vectors(f)); push_term!(C, Fp(co), [d - ex[1], ex[2], ex[3]]); end
    finish(C)
end
Zl = [zchart(W), zchart(D), zchart(E), zchart(R1)]
for N in [9, 10, 11]
    L = vcat(Zl, [z^N])
    t = @elapsed (G, Mch) = groebner_with_change_matrix(L)
    println("z-chart N=$N: GB ", length(G), ", LMs ", [leading_monomial(g) for g in G], ", cofactor terms ", sum(length(x) for x in Mch), " (", round(t, digits=1), " s)")
    flush(stdout)
end
