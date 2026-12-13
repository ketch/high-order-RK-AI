# Q19: the degree-48 rank-loss orbit on the regular II-beta F2 curve C(k,x) (bidegree (48,29)), exactly over Q.
# Candidates from the two second differences (last_pair/README.md "A1. Degree on the curve of shapes"); every
# property used is then verified exactly over the number field K = Q[k]/L48: the common root x = r(kappa),
# C(kappa, r) = 0, all seven signed minors M_j(v(kappa, r)) = 0, v_1 v_5 != 0.
# Data: the A2 check's chart-3 F2 tail component (realization/checks/o14_a2_endcharts_b/specs/chart3_F2_tail2.json).
include("branch2.jl")
using JSON

parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
function biv(ts, R)
    k, x = gens(R)
    sum((parseq(t[3], t[4]) * k^t[1] * x^t[2] for t in ts); init = zero(R))
end

spec = JSON.parsefile(ARGS[1])
R, (k, x) = polynomial_ring(QQ, ["k", "x"])
v = [biv(p, R) for p in spec["fstar"]]
C = biv(spec["curve"], R)
println("curve bidegree ", (degree(C, 1), degree(C, 2)), "; shape bidegrees ", [(degree(y, 1), degree(y, 2)) for y in v])
m, n, o, h, w = v
SD1 = n^2 * o - 8 * m * o^2 + 12 * m * n * h
SD2 = o^2 * h - 6 * n * h^2 + 10 * n * o * w
# resultant in x by evaluation at integer k and interpolation (degree bound from the bidegrees)
Zx, X = polynomial_ring(QQ, "X")
Qk, K0 = polynomial_ring(QQ, "K")
d1 = degree(SD1, 2); d2 = degree(SD2, 2); e1 = degree(SD1, 1); e2 = degree(SD2, 1)
bound = d1 * e2 + d2 * e1
println("x-degrees ", (d1, d2), ", k-degrees ", (e1, e2), ", resultant degree bound ", bound)
toX(P, k0) = sum((coeff(P, i) * QQ(k0)^exponent_vector(P, i)[1] * X^exponent_vector(P, i)[2] for i in 1:length(P)); init = zero(Zx))
xs = QQFieldElem[]; ys = QQFieldElem[]
k0 = -div(bound, 2) - 3
while length(xs) < bound + 4
    global k0 += 1
    a = toX(SD1, k0); b = toX(SD2, k0)
    (degree(a) == d1 && degree(b) == d2) || continue
    push!(xs, QQ(k0)); push!(ys, resultant(a, b))
end
Res = interpolate(Qk, xs[1:bound+1], ys[1:bound+1])
@assert all(evaluate(Res, xs[i]) == ys[i] for i in bound+2:length(xs))
println("Res_x(SD1, SD2): degree ", degree(Res))
fl = factor(Res)
for (g, e) in sort(collect(fl), by = t -> degree(t[1]))
    println("  factor degree ", degree(g), " multiplicity ", e, degree(g) <= 3 ? string("  ", g) : "")
end
for (g, e) in fl
    degree(g) == 48 || continue
    println("degree-48 factor, multiplicity ", e)
    KF, kap = number_field(g, "kappa")
    KX, xx = polynomial_ring(KF, "xx")
    sub(P) = sum((coeff(P, i) * kap^exponent_vector(P, i)[1] * xx^exponent_vector(P, i)[2] for i in 1:length(P)); init = zero(KX))
    G = gcd(sub(SD1), sub(SD2))
    println("  gcd of the second differences over K: degree ", degree(G))
    degree(G) == 1 || continue
    r = -coeff(G, 0) * inv(coeff(G, 1))
    ev(P) = evaluate(sub(P), r)
    println("  C(kappa, r) == 0: ", iszero(ev(C)))
    vv = [ev(y) for y in v]
    println("  v_1 != 0: ", !iszero(vv[1]), ", v_5 != 0: ", !iszero(vv[5]), ", v != 0: ", !all(iszero, vv))
    Mv = signedM(vv)
    println("  all seven signed minors zero (rank <= 5): ", all(iszero, Mv))
    # rank of Q(v) exactly
    Qm = matrix(KF, Qmat(vv))
    println("  rank of Q(v) = ", rank(Qm))
end
