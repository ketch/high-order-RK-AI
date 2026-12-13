# Task B2, Q11: own derivation of the initial system of the origin group (k = 0, X/k -> root of a degree-16
# polynomial), from the original six rows, with the parameter z = k^(1/3) (k = z^3 exactly), X = k Y, D = k d,
# T = k t, c = g / z^2 (so that c k = g z), s, beta regular. Prints the leading order and leading coefficient of each
# row as a polynomial in (Y, d, t, s, b = beta, g).
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
include(joinpath(@__DIR__, "b2common.jl"))
R6, (Yv, dv, tv, sv, bv, gv) = polynomial_ring(QQ, ["Y", "d", "t", "s", "b", "g"])
R = PSRing(R6, 10)
z = psgen(R); zi = inv(z)
cs(x) = psconst(R, x)
k = z^3; X = k * cs(Yv); D = k * cs(dv); T = k * cs(tv); s = cs(sv); be = cs(bv); c = cs(gv) * zi^2
n = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
for j in 1:6
    println("n_$j: order ", n[j].v, " leading ", factor(n[j].c[1]))
end
rows = rows6(n, D, T, s, be, c)
for j in 1:6
    println("row $j: order ", rows[j].v, " (known to ", absprec(rows[j]), ") leading coefficient: ", factor(rows[j].c[1]))
    length(rows[j].c) >= 2 && println("        next: ", rows[j].c[2])
end
