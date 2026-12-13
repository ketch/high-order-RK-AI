# Exact (characteristic zero) hyperplane degrees d_I of the shape map on the regular curve C.
# For a coordinate set I of size r, R(k,z) = Res_x(C, sum_{j=1}^r z^(j-1) v_{I_j}) has z-degree at most
# 29(r-1) and binary k-degree 790 = 48*8 + 29*14 (resultant at x-degrees 29 and 8).
# Compute R(k,z0) exactly over Z for z0 = 1..29(r-1)+1. The content F (gcd of the z-coefficients, as a
# binary form in k) equals the gcd of these N evaluations (Vandermonde, N > z-degree), and its
# order at k = oo is min over z0 of 790 - deg R(k,z0) (a nonzero top coefficient in z survives at one of
# the 29(r-1)+1 points). Then d_I = 790 - deg F - ord_oo F  (generic valuation argument, last_pair/README).
# usage: julia exact_deg.jl polyfile I1 I2 ...   (each I written like 12345)
using Nemo
lines = readlines(ARGS[1])
S, (k, x) = polynomial_ring(QQ, ["k", "x"])
function readpoly(line)
    p = zero(S)
    for term in split(line, ';')
        e, c = split(term, ':'); ek, ex = parse.(Int, split(e, ',')); nu, de = parse.(BigInt, split(c, '/'))
        p += QQ(nu, de) * k^ek * x^ex
    end
    p
end
Cq = readpoly(lines[1]); Vq = [readpoly(lines[1+i]) for i in 1:5]
Z, (kz, xz) = polynomial_ring(ZZ, ["k", "x"])
function toZ(p)
    d = reduce(lcm, [denominator(c) for c in coefficients(p)])
    q = zero(Z)
    for (ev, c) in zip(exponent_vectors(p), coefficients(p))
        q += ZZ(numerator(c * d)) * kz^ev[1] * xz^ev[2]
    end
    q
end
C = toZ(Cq); V = [toZ(v) for v in Vq]
@assert degrees(C) == [48, 29] && all(degrees(v) == [14, 8] for v in V)
Rk, t = polynomial_ring(ZZ, "k")
touni(p) = (@assert degree(p, 2) <= 0; Rk([coeff(p, [i, 0]) for i in 0:degree(p, 1)]))
for Is in ARGS[2:end]
    I = [parse(Int, ch) for ch in Is]; r = length(I); N = 29 * (r - 1) + 1
    t0 = time()
    Rs = []
    for z0 in 1:N
        G = sum(ZZ(z0)^(j - 1) * V[I[j]] for j in 1:r)
        @assert degree(G, 2) == 8
        push!(Rs, touni(resultant(C, G, 2)))
    end
    F = reduce(gcd, Rs)                       # content in z (Vandermonde: N > z-degree)
    ok = degree(gcd(Rs[1], Rs[2])) == degree(F)   # two sections already give the content
    oi = minimum(790 - degree(R) for R in Rs)
    d = 790 - degree(F) - oi
    println("I = $Is: content degree ", degree(F), " (gcd of first two sections equal: $ok), order at oo ", oi,
            ", d_I = ", d, "   (", round(time() - t0, digits=1), " s)")
    flush(stdout)
end
