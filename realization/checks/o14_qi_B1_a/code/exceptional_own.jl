# Check A, task B1 (Q7): exceptional II-beta pencils (k, x) = (5/6, 0), (3/2, 2), (k, 5 - 3k) with
# 9k^2 - 23k + 15 = 0, chart n = a A + P (pure direction excluded separately).  Own computation of the pivot-0
# projection r(a) = Res_D(E, Res_c(P, Q)) (E, H stripped of guard factors as in bb/README.md), its rational factor
# degrees (rational norm for the quadratic field), and the place tests of the high orbits with own code.
# Method: exact evaluation over the base field at integer (a, D), Sylvester determinants, interpolation.
# Run: julia exceptional_own.jl 5/6 | 3/2 | quad
include(joinpath(@__DIR__, "place_tools.jl"))

which = ARGS[1]
pivot = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 0     # pivot i: cofactors of the rows other than row 3+i
withscale = !(which == "quad" && pivot > 0)              # quadratic field, later pivots: no scale resultant (as in bb/README.md)
if which == "quad"
    Qx, xq = polynomial_ring(QQ, "x")
    K, kg = number_field(9xq^2 - 23xq + 15, "k")
    kval = kg; xval = 5 - 3kg
else
    K = QQ
    kval = which == "5/6" ? QQ(5, 6) : QQ(3, 2)
    xval = which == "5/6" ? QQ(0) : QQ(2)
end
A_, P_, e_, p_, _ = opening_rows(kval, xval)
@assert e_ == 0 && p_ == 0
println("[X] (k, x) = (", kval, ", ", xval, "): e = p = 0 (exceptional pencil)")

Ka, av = polynomial_ring(K, "a")
KaD, Dv = polynomial_ring(Ka, "D")
nA = [av*A_[j] + P_[j] for j in 1:6]                  # n_j(a) in K[a]
# symbolic (in a, D) cubic and pivot-0 cofactors, used for degrees and guard factors
nD = [KaD(v) for v in nA]
M = rows36(nD, Dv)
others(Mx) = [Mx[j] for j in 1:4 if j != pivot + 1]
cofp(Mx) = cofactors3(others(Mx)...)
cof = cofp(M)
E = sum(M[pivot + 1][i]*cof[i] for i in 1:4)
earlier = [cofactors3([M[j] for j in 1:4 if j != i + 1]...)[4] for i in 0:pivot - 1]   # raw homogenizing cofactors
println("E: D-degree ", degree(E), ", a-degree ", maximum(degree(coeff(E, i)) for i in 0:degree(E)))
t, s0, b0, u = cof
ct = reduce(gcd, [coeff(v, i) for v in cof for i in 0:degree(v)])
println("cofactor content (in a): ", ct == 0 ? "0" : (which == "quad" ? ct : factor(ct)))

# evaluation of r(a0) = Res_{3,57}(E(a0, .), H(a0, .)) with H = Res_{6,7}(P, Q)
KD, Dd = polynomial_ring(K, "D")
function r_at(a0)
    nv = [evaluate(v, a0) for v in nA]
    Ev = zero(KD); Hvals = []; Dvals = []
    Mv = rows36([KD(v) for v in nv], Dd)
    cv = cofp(Mv)
    Ev = sum(Mv[pivot + 1][i]*cv[i] for i in 1:4)
    for d0 in -29:40
        length(Dvals) == 58 && break
        D0 = K(d0)
        tt, ss, bb, uu = [evaluate(v, D0) for v in cv]
        N = Nvector(nv, D0, tt, ss, bb, uu)
        P, Q = scale_polys(N, D0, tt, ss, bb, uu)
        push!(Dvals, D0); push!(Hvals, sylvester_res(P, Q))
    end
    Hv = interpolate(KD, Vector{typeof(K(0))}(Dvals), Vector{typeof(K(0))}(Hvals))
    return Ev, Hv
end

dega_bound = 0
let
    # a-degree bound for r: 57 * deg_a(E) + 3 * deg_a(H), deg_a(H) <= 7 deg_a(P) + 6 deg_a(Q)
    global dega_bound
    da_n = maximum(degree.(nA))
    # rough but safe bounds from the formulas: cofactors 3 da_n, N 4 da_n, P 4 da_n, Q 7 da_n, E 4 da_n
    dE = maximum(degree(coeff(E, i)) for i in 0:degree(E))
    dP = 4da_n; dQ = 7da_n
    dega_bound = 57*dE + 3*(7dP + 6dQ)
end
println("a-degree bound for r: ", dega_bound)
if withscale
avals = []; rvals = []
a0 = -div(dega_bound, 2)
while length(avals) < dega_bound + 1
    global a0
    A0 = K(a0); a0 += 1
    Ev, Hv = r_at(A0)
    if degree(Ev) != 3
        continue
    end
    rv = degree(Hv) < 0 ? zero(K) : leading_coefficient(Ev)^(57 - degree(Hv))*resultant(Ev, Hv)
    push!(avals, A0); push!(rvals, rv)
end
r = interpolate(Ka, Vector{typeof(K(0))}(avals), Vector{typeof(K(0))}(rvals))
else
    r = zero(Ka)
end
for uj in earlier
    global r
    r = gcd(r, resultant(E, uj))
end
println("r(a): degree ", degree(r))
function qnorm(f)
    which == "quad" || return f
    R0 = sum(coeff(coeff(f, i), 0)*xq^i for i in 0:degree(f); init = zero(Qx))
    R1 = sum(coeff(coeff(f, i), 1)*xq^i for i in 0:degree(f); init = zero(Qx))
    return 9R0^2 + 23R0*R1 + 15R1^2          # 9 N(R0 + k R1)
end
rQ = qnorm(r)
println("rational polynomial (norm for the quadratic field): degree ", degree(rQ))
fl = factor(rQ)
println("[X] pivot-", pivot, " projection (scale resultant: ", withscale, ", earlier pivots: ", length(earlier), "), rational factors (degree, multiplicity): ", sort([(degree(f_), m_) for (f_, m_) in fl], rev = true))
# classification: factors supported on the guard loci (zero node, zero simple node, first pivot zero,
# D = T, D = x, T = x, cofactor content)
gl = [("D=0", coeff(E, 0)), ("T=0", resultant(E, t)), ("u=0", resultant(E, u)), ("D=T", resultant(E, t - Dv*u)),
      ("D=x", resultant(E, Dv - KaD(xval))), ("T=x", resultant(E, t - xval*u)), ("content", ct)]
for (f_, m_) in sort(collect(fl), by = z -> -degree(z[1]))
    tags = [nm for (nm, gpol) in gl if gpol != 0 && divides(qnorm(gpol), f_)[1]]
    println("   factor degree ", degree(f_), " multiplicity ", m_, ": guard loci ", isempty(tags) ? "none" : join(tags, ","))
end
open(joinpath(@__DIR__, "..", "w", "exceptional_r_" * replace(which, "/" => "_") * "_p$(pivot).txt"), "w") do io
    for (f_, m_) in fl; println(io, m_, " ", f_); end
end
