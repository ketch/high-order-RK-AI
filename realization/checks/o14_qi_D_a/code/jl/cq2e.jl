# Common-quartic component: exact treatment of the special x-points over a small base factor L(k)
# (the points flagged as degenerate by cq2c.jl).  Over K = Q[k]/L (or Q):
#  (a) x = 0 on E (f_1 = kxz = 0);
#  (b) x-points where the tail T3 vanishes identically in z: gcd_x(E, all z-coefficients of T3);
#      there every z is allowed by the tail: Disc*(z) = Disc/z^10 over K[z], its rank-loss part gcd(Disc*, M_j)
#      and the remainder;
#  (c) x-points where lc_z T3 = 0: the tail has lower degree; gcd(T3(r, z), Disc*(z)) and its rank-loss part.
# usage: julia cq2e.jl chart3_F2.json factors.txt index
include("branch2.jl")
using JSON
parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
R3, (k, x, z) = polynomial_ring(QQ, ["k", "x", "z"])
E = 18 * k^3 * (x - 1)^2 + k^2 * (-12 * x^3 - 15 * x^2 + 65 * x - 37) + k * (24 * x^3 - 25 * x^2 - 21 * x + 20) - 12 * x^3 + 23 * x^2 - 10 * x
ch = JSON.parsefile(ARGS[1])
tm(ts) = sum((parseq(t[3], t[4]) * k^t[1] * x^t[2] for t in ts); init = zero(R3))
q = [tm(p) for p in ch["q"]]
qs = [-k * x, k * x + k + x, -k - x - 1, one(R3)]
fsym = [-z * qs[1], qs[1] - z * qs[2], qs[2] - z * qs[3], qs[3] - z * qs[4], qs[4]]
Q = Qmat(fsym)
J2q = [zero(R3) for _ in 1:7]
for i in 1:5
    J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
end
T3 = first(g for (g, e) in factor(det_lap(hcat(Q, J2q))) if degree(g, 3) == 3)
function sylv(a, b, R)
    m = length(a) - 1; n = length(b) - 1
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i+m-j] = a[j+1]
    end
    for i in 1:m, j in 0:n
        S[n+i, i+n-j] = b[j+1]
    end
    S
end
facs = [(parse(Int, split(l)[1]), [parse(BigInt, y) for y in split(split(l)[3], ",")]) for l in eachline(ARGS[2])]
d, cs = facs[parse(Int, ARGS[3])]
Qt, tt = polynomial_ring(QQ, "tt")
L = sum(QQ(cs[i+1]) * tt^i for i in 0:d)
K, kap = d == 1 ? (QQ, -QQ(cs[1]) // QQ(cs[2])) : number_field(L, "kap")
println("base factor ", L)
Kx, X = polynomial_ring(K, "X")
Kz, Z = polynomial_ring(K, "Z")
cx(P) = sum((K(coeff(P, i)) * kap^exponent_vector(P, i)[1] * X^exponent_vector(P, i)[2] for i in 1:length(P)); init = zero(Kx))
Ex = cx(E)
println("  E(kappa, 0) = 0: ", iszero(coeff(Ex, 0)), " (x = 0 gives f_1 = kxz = 0)")
# z-coefficients of T3 as polynomials in x
zc = [sum((K(coeff(T3, i)) * kap^exponent_vector(T3, i)[1] * X^exponent_vector(T3, i)[2] for i in 1:length(T3) if exponent_vector(T3, i)[3] == j); init = zero(Kx)) for j in 0:3]
function atx(r)
    fz = [sum((K(coeff(P, i)) * kap^exponent_vector(P, i)[1] * r^exponent_vector(P, i)[2] * Z^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(Kz)) for P in fsym]
    zs = [K(i) for i in -20:35]
    vals = map(zs) do z0
        fv = [evaluate(c, z0) for c in fz]
        Mv = signedM(fv)
        a = [KC[j] * Mv[j] for j in 1:7]
        det(sylv([(i + 1) * a[i+2] for i in 0:5], [(6 - i) * a[i+1] for i in 0:5], K))
    end
    D = interpolate(Kz, zs, vals)
    D = iszero(D) ? D : divexact(D, Z^10)
    Mz = signedM(fz)
    D, Mz, fz
end
for (name, G) in (("tail identically zero in z", reduce(gcd, vcat([Ex], zc))), ("lc_z T3 = 0", gcd(Ex, zc[4])))
    println("  ", name, ": gcd degree in x ", degree(G))
    degree(G) == 1 || continue
    r = -coeff(G, 0) * inv(coeff(G, 1))
    println("    x = ", r)
    D, Mz, fz = atx(r)
    Tz = sum((K(coeff(T3, i)) * kap^exponent_vector(T3, i)[1] * r^exponent_vector(T3, i)[2] * Z^exponent_vector(T3, i)[3] for i in 1:length(T3)); init = zero(Kz))
    C = iszero(Tz) ? D : gcd(D, Tz)
    println("    tail ", iszero(Tz) ? "identically zero" : string("degree ", degree(Tz)), "; Disc* degree ", degree(D), "; candidates degree ", degree(C))
    degree(C) <= 0 && (println("    => no repeated scale at any allowed z"); continue)
    Grk = reduce(gcd, vcat([C], Mz))
    G15 = gcd(C, fz[1] * fz[5])
    Rm = C
    E2 = lcm(Grk, G15)
    while degree(gcd(Rm, E2)) > 0
        Rm = divexact(Rm, gcd(Rm, E2))
    end
    println("    rank-loss part degree ", degree(Grk), ", f_1 f_5 part degree ", degree(G15), ", remaining ", degree(Rm),
            degree(Rm) <= 0 ? " => excluded (exactly degenerate)" : " => REMAINING CANDIDATES")
end
