# Common-quartic component: exact rank-loss point over a factor L(k) (used for the degree-42 factor).
# Over K = Q[k]/L: x-candidates = gcd_x(E(kappa,x), Res_z(T3, M_j) for all j); for each linear one, z-candidates =
# gcd_z(T3(kappa,r,z), M_1..M_7).  Prints the degrees and the reduction at a place (p, k0).
# usage: julia cq2d.jl chart3_F2.json factors.txt index p k0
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
Msym = signedM(fsym)
facs = [(parse(Int, split(l)[1]), [parse(BigInt, y) for y in split(split(l)[3], ",")]) for l in eachline(ARGS[2])]
d, cs = facs[parse(Int, ARGS[3])]
Qt, tt = polynomial_ring(QQ, "tt")
L = sum(QQ(cs[i+1]) * tt^i for i in 0:d)
K, kap = number_field(L, "kap")
Kx, X = polynomial_ring(K, "X")
KxZ, Z = polynomial_ring(Kx, "Z")
toxz(P) = sum((K(coeff(P, i)) * kap^exponent_vector(P, i)[1] * X^exponent_vector(P, i)[2] * Z^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(KxZ))
Ex = sum((K(coeff(E, i)) * kap^exponent_vector(E, i)[1] * X^exponent_vector(E, i)[2] for i in 1:length(E)); init = zero(Kx))
T3xz = toxz(T3)
G = Ex
for m in Msym
    global G = gcd(G, resultant(T3xz, toxz(m)))
end
println("degree ", d, " factor: deg gcd_x(E, Res_z(T3, M_j)) = ", degree(G))
if degree(G) == 1
    r = -coeff(G, 0) * inv(coeff(G, 1))
    Kz, ZZv = polynomial_ring(K, "ZZv")
    ev(P) = sum((K(coeff(P, i)) * kap^exponent_vector(P, i)[1] * r^exponent_vector(P, i)[2] * ZZv^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(Kz))
    H = ev(T3)
    for m in Msym
        H = gcd(H, ev(m))
    end
    println("  at x = r: deg gcd_z(T3, M_1..M_7) = ", degree(H), "; E(kappa, r) = 0: ", iszero(evaluate(Ex, r)))
    if degree(H) == 1
        s = -coeff(H, 0) * inv(coeff(H, 1))
        fv = [sum((K(coeff(P, i)) * kap^exponent_vector(P, i)[1] * r^exponent_vector(P, i)[2] * s^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(K)) for P in fsym]
        println("  exact point: all seven M_j zero: ", all(iszero, signedM(fv)), "; T3 = 0: ", iszero(evaluate(ev(T3), s)))
        p = parse(Int, ARGS[4]); F = GF(p); k0 = F(parse(Int, ARGS[5]))
        red(y) = (dd = denominator(y); pz = numerator(y * dd); sum(F(coeff(pz, i)) * k0^i for i in 0:degree(pz); init = zero(F)) * inv(F(dd)))
        println("  reduction at (p, k0) = (", p, ", ", k0, "): (x, z) = (", red(r), ", ", red(s), ")")
        fb = [red(y) for y in fv]
        println("  reduced point: all M_j zero mod p: ", all(iszero, signedM(fb)), "; reduced shape nonzero: ", !all(iszero, fb))
    end
end
