# Checker B, round 7: in group "third", the factors of h where X - k, T - X, D - T vanish.
include(joinpath(@__DIR__, "t2_boundary.jl"))
g = group("third")
h = topoly(g["h"]); h = divexact(h, leading_coefficient(h))
A, pr = residue_ring(Rw, h)
X = pr(topoly(g["x"])); Dv = pr(topoly(g["D"])); Tv = pr(topoly(g["T"])); k = pr(topoly(g["k"]))
for (nm, x) in (("X - k", X - k), ("T - X", Tv - X), ("D - T", Dv - Tv), ("T - k", Tv - k))
    gg = gcd(lift(x), h)
    println(nm, ": vanishes on a factor of degree ", degree(gg), degree(gg) > 0 ? " = " * string(gg) : "")
end
println("common factor of (X - k) and (T - X) loci: ", degree(gcd(gcd(lift(X - k), h), gcd(lift(Tv - X), h))))
# order of X - k along the arcs through the two centres with X = k
hX = gcd(lift(X - k), h)
A2, pr2 = residue_ring(Rw, hX)
red(x) = pr2(lift(x))
s = pr(topoly(g["s"])); be = pr(topoly(g["beta"]))
vals2 = (red(k), red(X), red(Dv), red(Tv), red(s), red(be))
R = PSRing(A2, 16); cc = psgen(R); DR = DualRing(A2)
J0 = Matrix{typeof(vals2[1])}(undef, 6, 6)
for i in 1:6
    dv = [Dual(vals2[m], m == i ? one(A2) : zero(A2), DR) for m in 1:6]
    rr, _ = rho_rows(dv..., zero(DR))
    for r in 1:6; J0[r, i] = rr[r].b; end
end
J0inv = solve_lin(J0, Matrix{typeof(vals2[1])}([i == j ? one(A2) : zero(A2) for i in 1:6, j in 1:6]))
V = [psconst(R, v) for v in vals2]
for it in 1:R.prec + 5
    rr, _ = rho_rows(V..., cc)
    all(iszero, rr) && break
    corr = [sum(psconst(R, J0inv[i, j]) * rr[j] for j in 1:6) for i in 1:6]
    global V = [V[i] - corr[i] for i in 1:6]
end
d = V[2] - V[1]
println("on the X = k factor: X - k along the arc has valuation ", iszero(d) ? ">= $(absprec(d)) (zero to precision)" : d.v, ", leading ", lead_status(d))
