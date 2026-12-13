# Exploration: resultants and degree checks (exact over ZZ where cheap; mod p otherwise).
include("parse.jl")
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
t = @elapsed r1 = resultant(D, E, 1)
println("r1 = Res_Y(D,E): ", t, " s, terms ", length(r1), " degs ", [degree(r1, i) for i in 1:3],
        " max coeff bits ", maximum(nbits(cc) for cc in coefficients(r1)), " content ", content(r1))
flush(stdout)
p = 1073741789
Fp = Native.GF(ZZ(p))
Rp, (Yp, cp, bp) = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
Wp, r1p = red(W), red(r1)
t = @elapsed ub = resultant(Wp, r1p, 2)
println("u_b mod p = Res_c(W,r1): ", t, " s; degs ", [degree(ub, i) for i in 1:3], " simple bound ",
        degree(W,2)*degree(r1,3) + degree(r1,2)*degree(W,3))
t = @elapsed uc = resultant(Wp, r1p, 3)
println("u_c mod p = Res_b(W,r1): ", t, " s; degs ", [degree(uc, i) for i in 1:3], " simple bound ",
        degree(W,3)*degree(r1,2) + degree(r1,3)*degree(W,2))
flush(stdout)
t = @elapsed ubZ = resultant(W, r1, 2)
println("u_b over ZZ: ", t, " s; degs ", [degree(ubZ, i) for i in 1:3], " max coeff bits ", maximum(nbits(cc) for cc in coefficients(ubZ)), " red==mod p result: ", red(ubZ) == ub)
flush(stdout)
t = @elapsed ucZ = resultant(W, r1, 3)
println("u_c over ZZ: ", t, " s; degs ", [degree(ucZ, i) for i in 1:3], " max coeff bits ", maximum(nbits(cc) for cc in coefficients(ucZ)), " red==mod p result: ", red(ucZ) == uc)
