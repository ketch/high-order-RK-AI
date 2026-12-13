# Common-quartic component, branch 2, phase B: exact values of
#   R(k) = Res_x^(3, 565)(E(k,x), G(k,x)),  G = Res_z^(3, 50)(T3(k,x,z), Disc(k,x,z)/z^10),
# at integer k0, where T3 is the (10,8,3) factor of the tail det[Q(f), J^2 q] (q = chart quartic) and Disc the
# homogeneous scale discriminant of f = (t - z) q_*.  R(k0) is evaluated as a norm (see Rval).
# Degree bounds: Disc has degree <= 55 in each of k, x, z (monomials prod a_i^e_i with sum e_i = 10,
# sum i e_i = 30, a_6 of degree <= 6 and the others <= 5); Disc/z^10 has z-degree <= 45 (formal 50 used);
# deg_k G <= 3*55 + 50*10 = 665, deg_x G <= 3*55 + 50*8 = 565 (formal 565); deg R <= 3*665 + 3*565 = 3690.
# usage: julia cq2b.jl chart3_F2.json k_first k_last outfile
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
T = det_lap(hcat(Q, J2q))
T3 = first(g for (g, e) in factor(T) if degree(g, 3) == 3)
T3 = T3 * denominator(T3)   # integral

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

Zz, zz = polynomial_ring(ZZ, "zz")
Zx, xx = polynomial_ring(ZZ, "xx")
Qx, xq = polynomial_ring(QQ, "xq")
toZz(P, k0, x0) = sum((ZZ(numerator(coeff(P, i))) * ZZ(k0)^exponent_vector(P, i)[1] * ZZ(x0)^exponent_vector(P, i)[2] * zz^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(Zz))
function Gval(k0, x0)
    fz = [toZz(c, k0, x0) for c in fsym]
    M = signedM(fz)
    a = [KC[j] * M[j] for j in 1:7]
    D = det(sylv([(i + 1) * a[i+2] for i in 0:5], [(6 - i) * a[i+1] for i in 0:5], Zz))
    iszero(D) && return ZZ(0)
    D = divexact(D, zz^10)
    @assert degree(D) <= 50
    Tz = toZz(T3, k0, x0)
    degree(Tz) == 3 || return nothing
    leading_coefficient(Tz)^(50 - degree(D)) * resultant(Tz, D)
end
Ek(k0) = sum((ZZ(numerator(coeff(E, i))) * ZZ(k0)^exponent_vector(E, i)[1] * xx^exponent_vector(E, i)[2] for i in 1:length(E)); init = zero(Zx))

# R(k0) = lc(E(k0,.))^565 * prod over the roots x_i of E(k0,.) of G(k0, x_i); the product is taken as a norm from
# Q[x]/e(x) for each irreducible factor e of E(k0, .) over Q (with multiplicity).
function Gat(k0, Kf, th)
    Kz, zk = polynomial_ring(Kf, "zk")
    sub(P) = sum((Kf(coeff(P, i)) * Kf(k0)^exponent_vector(P, i)[1] * th^exponent_vector(P, i)[2] * zk^exponent_vector(P, i)[3] for i in 1:length(P)); init = zero(Kz))
    fz = [sub(c) for c in fsym]
    # Disc(z) has degree <= 55 in z: evaluate at 56 integers and interpolate over Kf
    zs = [Kf(i) for i in -20:35]
    vals = map(zs) do z0
        fv = [evaluate(c, z0) for c in fz]
        M = signedM(fv)
        a = [KC[j] * M[j] for j in 1:7]
        det(sylv([(i + 1) * a[i+2] for i in 0:5], [(6 - i) * a[i+1] for i in 0:5], Kf))
    end
    D = interpolate(Kz, zs, vals)
    iszero(D) && return zero(Kf)
    D = divexact(D, zk^10)
    @assert degree(D) <= 45
    Tz = sub(T3)
    degree(Tz) == 3 || return nothing
    leading_coefficient(Tz)^(50 - degree(D)) * resultant(Tz, D)
end
function Rval(k0)
    Ek0 = Ek(k0)
    degree(Ek0) == 3 || return nothing
    tot = QQ(leading_coefficient(Ek0))^565
    for (e, m) in factor(Ek0)
        degree(e) <= 0 && continue
        if degree(e) == 1
            th = QQ(-coeff(e, 0), coeff(e, 1))
            g = Gat(k0, QQ, th)
            g === nothing && return nothing
            tot *= g^m
        else
            eq = Qx([QQ(coeff(e, i)) for i in 0:degree(e)])
            Kf, th = number_field(eq, "th")
            g = Gat(k0, Kf, th)
            g === nothing && return nothing
            tot *= norm(g)^m
        end
    end
    # the factorization of E(k0, .) has content and unit lc factors: roots are those of the primitive factors
    tot
end

k1 = parse(Int, ARGS[2]); k2 = parse(Int, ARGS[3])
open(ARGS[4], "w") do io
    for k0 in k1:k2
        v = Rval(k0)
        println(io, k0, " ", v === nothing ? "skip" : string(v))
        flush(io)
    end
end
