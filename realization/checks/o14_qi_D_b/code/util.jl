# Small utilities: polynomials over Q in two variables given as term lists [i, j, "num", "den"] (the layout of the
# team's spec files in realization/checks/o14_a2_endcharts_b{,2}/specs and data).
using JSON
struct QP
    t::Vector{Tuple{Int,Int,BigInt,BigInt}}
end
QP(js::Vector) = QP(Tuple{Int,Int,BigInt,BigInt}[(Int(x[1]), Int(x[2]), parse(BigInt, string(x[3])), parse(BigInt, string(x[4]))) for x in js])
qdegs(P::QP) = (maximum([x[1] for x in P.t]; init=-1), maximum([x[2] for x in P.t]; init=-1))
function qcoef(K, n::BigInt, d::BigInt)
    dd = K(d); iszero(dd) && error("denominator divisible by p")
    K(n) * inv(dd)
end
qeval(P::QP, a0, b0) = (K = parent(a0); s = zero(K); for (i, j, n, d) in P.t; s += qcoef(K, n, d) * a0^i * b0^j; end; s)
# as an element of a bivariate ring R (over QQ or a field)
function qpoly(P::QP, R)
    a, b = gens(R); K = base_ring(R)
    sum((K(n) // K(d) * a^i * b^j for (i, j, n, d) in P.t); init=zero(R))
end
function qpolyF(P::QP, R)   # over a finite field
    a, b = gens(R); K = base_ring(R)
    sum((qcoef(K, n, d) * a^i * b^j for (i, j, n, d) in P.t); init=zero(R))
end
