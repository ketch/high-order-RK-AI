# Quadratic pencil, small first-pivot orbits, exactly: for a factor g(a) of the norm (work/pencil_quad_factors.txt,
# index i) let L = Q(alpha), g(alpha) = 0, and k = -r0(alpha)/r1(alpha) (every first-pivot point over alpha has
# r0 + r1 k = 0; the quadratic relation for k is checked in L). Factor the node cubic E(alpha, D) over L; for each
# irreducible factor h decide exactly which first-pivot guards (u, D, t, t - D u, D - X, t - X u) vanish modulo h;
# on factors with all guards nonzero compute the scale gcd gcd_c(P, Q) over L[D]/h. A factor with a vanishing guard
# carries no first-pivot candidate; a factor with scale gcd 1 carries none either.
# usage: julia quad_small.jl index
include(joinpath(@__DIR__, "setup.jl"))
idx = parse(Int, ARGS[1])
qp(z) = (s = split(replace(z, "//" => "/"), "/"); QQ(parse(BigInt, s[1]), length(s) > 1 ? parse(BigInt, s[2]) : 1))
parts = split(readlines("work/pencil_quad_factors.txt")[idx+1])
gco = [qp(z) for z in parts[2:end]]
rr = [[qp(z) for z in split(l)] for l in readlines("work/pencil_quad_r0r1.txt")]
Qa, av = polynomial_ring(QQ, "av")
g = sum(gco[i] * av^(i - 1) for i in eachindex(gco))
L, al = number_field(g, "al")
r0 = sum(rr[1][i] * al^(i - 1) for i in eachindex(rr[1])); r1 = sum(rr[2][i] * al^(i - 1) for i in eachindex(rr[2]))
k0 = -r0 // r1
println("factor ", idx, ": degree ", degree(g), ", multiplicity ", parts[1], "; 9k^2 - 23k + 15 = 0 in L: ", iszero(9 * k0^2 - 23 * k0 + 15))
X0 = 5 - 3 * k0
PR, (aa, DD_, cc_) = polynomial_ring(L, ["a", "D", "c"])
kk0 = PR(k0); XX0 = PR(X0)
phi = 6 * kk0^2 - 15 * kk0 + 10
Fj = [kk0^j - kk0^3 * phi for j in 1:5]
A = [one(PR)]; Pp = [zero(PR)]
for j in 1:5
    push!(A, XX0 * A[j]); push!(Pp, XX0 * Pp[j] + Fj[j])
end
n = [PR(al) * A[j] + Pp[j] for j in 1:6]          # a = alpha substituted
D, c = DD_, cc_
M4 = rows3to6(n, D)
Efull = det(matrix(PR, M4))
M3 = M4[2:4, :]
t, s0, b0, u = [(-1)^(i + 1) * det3(M3[:, setdiff(1:4, i)]) for i in 1:4]
V = 2 * D * t
N0 = 2 * (3 * (D * u + t) - D * s0) * n[1] + (b0 - 3 * (4 * u - s0)) * n[2]
N = [V * n[j] for j in 1:6]
P = sum(PR(W0[j]) * c^j * N[j] for j in 1:6) - N0
Jf1 = sum(PR(WJ[j]) * c^j * N[j] for j in 1:6); f1 = sum(PR(WF1[j]) * c^j * N[j] for j in 1:6)
Q = D * (c * t * Jf1 + (s0 - 2 * u) * N0 + (u - c * t) * PR(KAPPA) * f1) - 2 * t * N0 - (2 * (s0 - 3 * u) + b0) * N[1]
LD, z = polynomial_ring(L, "z")
toD(p) = sum(coeff(cf_, 1) * z^ex[2] for (cf_, ex) in zip([PR(x) for x in coefficients(p)], exponent_vectors(p)); init = zero(LD))
Ez = toD(Efull)
println("deg_D E(alpha, D) = ", degree(Ez))
# no factorization over L is available (Nemo without Hecke): remove all roots of E at which a guard vanishes by
# repeated gcds, then test the remaining roots with the fixed-degree scale resultant R(D) = Res_c^{6,7}(P, Q).
G = toD(u) * z * toD(t) * toD(t - D * u) * (z - X0) * toD(t - XX0 * u)
Er = Ez
while true
    gg = gcd(Er, G)
    degree(gg) == 0 && break
    global Er = divexact(Er, gg)
end
println("E with all guard roots removed: degree ", degree(Er))
if degree(Er) > 0
    cP = [toD(coeff(P, [3], [j])) for j in 0:6]
    cQ = [toD(coeff(Q, [3], [j])) for j in 0:7]
    Mt = zero_matrix(LD, 13, 13)
    for i in 1:7, j in 0:6; Mt[i, i+6-j] = cP[j+1]; end
    for i in 1:6, j in 0:7; Mt[7+i, i+7-j] = cQ[j+1]; end
    # reduce entries modulo Er first: only R mod Er matters for gcd(Er, R)
    Mr = map_entries(x -> rem(x, Er), Mt)
    R = det(Mr)
    Rr = rem(R, Er)
    println("R mod E_red is zero: ", iszero(Rr), "; deg gcd(E_red, R) = ", degree(gcd(Er, Rr)))
    println(degree(gcd(Er, Rr)) == 0 ? "=> no first-pivot candidate over this orbit" : "=> candidates remain: further test needed")
else
    println("=> every node over this orbit violates a first-pivot guard: no first-pivot candidate")
end
