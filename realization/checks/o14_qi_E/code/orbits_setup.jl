# Q24 setup (own code): factor e, build P_1(b,k) from the middle-moment determinant (README Sec. 8),
# check one Galois orbit per factor via Res_b(a, P_1), and choose degree-one places at new primes.
include("parse.jl")
Zb, bvar = polynomial_ring(ZZ, "b")
coeffs_e = parse.(BigInt, split(read("../in/b1_e.txt", String)))
e = Zb(ZZRingElem.(coeffs_e))            # ascending coefficients
@assert degree(e) == 97
println("e(5) = ", e(5), ", e(6) = ", e(6))
fac = factor(e)
facs = sort([(degree(kk), kk, v) for (kk, v) in fac], by = x -> (x[1], string(x[2])))
println("factors of e over Q (degree, multiplicity): ", [(d, v) for (d, kk, v) in facs], "  unit ", unit(fac))
open("../out/e_factors.txt", "w") do io
    for (d, kk, v) in facs
        println(io, join(string.(coefficients(kk)), " "))   # ascending
    end
end
# P_1: physical quintic f_i = k^(5-i) F_i, m = 1, F_{i+1} = (i-5)(i+8-b)/((i+1)(i+1-m)) F_i
S, (b, k) = polynomial_ring(QQ, ["b", "k"])
m = 1
F = Dict{Int,Any}(1 => one(S))
for i in 1:4
    F[i+1] = F[i] * (i - 5) * (i + 8 - b) * QQ(1, (i + 1) * (i + 1 - m))
end
f = Dict(i => k^(5 - i) * F[i] for i in 1:5)
Bmono(n, j) = QQ(factorial(big(n)) * factorial(big(j)), factorial(big(n + j + 1)))   # B(t^n, t^j)
row(a, d) = [sum(f[i] * QQ(factorial(big(i)), factorial(big(i + d))) * Bmono(i + d + a, j) for i in 1:5) for j in 1:5]
rows5 = [(0,1),(1,1),(0,2),(1,2),(0,3)]
M5 = matrix(S, 5, 5, reduce(vcat, [row(a, d) for (a, d) in rows5]))
d5 = det(M5)
ZS, (bz, kz) = polynomial_ring(ZZ, ["b", "k"])
den = reduce(lcm, [denominator(cc) for cc in coefficients(d5)])
toZ(g) = (C = MPolyBuildCtx(ZS); for (cc, ex) in zip(coefficients(g), exponent_vectors(g)); push_term!(C, ZZ(numerator(cc * den)), ex); end; finish(C))
d5Z = toZ(d5)
fd = factor(d5Z)
println("factors of the 5x5 middle determinant: unit ", unit(fd), "; ", [(string(kk)[1:min(end,50)], v, total_degree(kk), degree(kk, 2)) for (kk, v) in fd])
P1 = only([kk for (kk, v) in fd if total_degree(kk) == 10])
println("P1: total degree ", total_degree(P1), ", deg_k ", degree(P1, 2), ", lc_k ", coeff(P1, [0, 10]), ", terms ", length(P1))
# compare with the author's P1 (line 'P1' of b1_polys.txt, variables b, kc) up to a rational scalar
Pa = read_b1(ZS, "../in/b1_polys.txt", ["b", "kc"])["P1"]
ratio = coeff(P1, [0,10]) // coeff(Pa, [0,10])
println("author's P1 equals mine up to the scalar ", ratio, ": ", P1 * denominator(ratio) == Pa * numerator(ratio))
open("../out/P1.txt", "w") do io
    for (cc, ex) in zip(coefficients(P1), exponent_vectors(P1))
        println(io, ex[1], " ", ex[2], " ", cc)       # b-exponent k-exponent coefficient
    end
end
# one Galois orbit per factor: Res_b(a, P1) irreducible of degree 10 deg a, multiplicity one
Zk, kk_ = polynomial_ring(ZZ, "k")
for (idx, (d, a, v)) in enumerate(facs)
    aZ = sum(coeff(a, i) * bz^i for i in 0:degree(a))
    r = resultant(aZ, P1, 1)                 # in ZZ[b,k], free of b
    @assert degree(r, 1) <= 0
    ru = Zk([coeff(r, [0, j]) for j in 0:degree(r, 2)])
    fr = factor(ru)
    println("factor $idx (deg $d): Res_b(a,P1) has degree ", degree(ru), "; factors (deg, mult) ",
            [(degree(q), mu) for (q, mu) in fr])
    flush(stdout)
end
