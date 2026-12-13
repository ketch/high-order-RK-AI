# Exploration 4: the chart at Y = infinity (z = 1/Y), mod p: dims of <W, Dz, Ez, R1z, z^N>.
include("parse.jl")
using Groebner
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
p = parse(Int, ARGS[1])
Fp = Native.GF(ZZ(p))
Rz, (z, cz, bz) = polynomial_ring(Fp, ["z", "c", "b"]; internal_ordering=:degrevlex)
# Y-homogenize with the exact Y-degree and set Y1 = 1: z^(d - i) for Y^i
function zchart(f)
    d = degree(f, 1)
    C = MPolyBuildCtx(Rz)
    for (co, e) in zip(coefficients(f), exponent_vectors(f))
        push_term!(C, Fp(co), [d - e[1], e[2], e[3]])
    end
    finish(C)
end
Wz, Dz, Ez, R1z = zchart(W), zchart(D), zchart(E), zchart(R1)
function nstd(G)
    lms = [exponent_vector(leading_monomial(g), 1) for g in G]
    n = [minimum(e[i] for e in lms if all(e[j] == 0 for j in 1:3 if j != i); init=typemax(Int)) for i in 1:3]
    any(==(typemax(Int)), n) && return -1   # not zero-dimensional (no pure power)
    cnt = 0
    for i in 0:n[1]-1, j in 0:n[2]-1, k in 0:n[3]-1
        any(e -> e[1] <= i && e[2] <= j && e[3] <= k, lms) || (cnt += 1)
    end
    cnt
end
for N in [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]
    t = @elapsed G = groebner([Wz, Dz, Ez, R1z, z^N])
    println("N = $N: dim ", nstd(G), "  GB size ", length(G), "  (", round(t, digits=2), " s)"); flush(stdout)
end
t = @elapsed G = groebner([Wz, Dz, Ez, R1z])
println("whole z-chart: dim ", nstd(G), " (", round(t, digits=2), " s)")
