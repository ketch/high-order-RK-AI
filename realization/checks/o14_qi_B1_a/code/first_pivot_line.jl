# Check A, task B1 (Q8): own computation of the first-pivot node norm H(k, X) = Res_D(E, Res_c(P, Q)) restricted
# to the line k = 2X + 3, its seven forced divisors with exact multiplicities, and the residual factor.
# Normalization as in bb/first-pivot-proof.md: n primitive, E primitive in D, cofactor vector primitive, rows P, Q
# without further content division; formal degrees 6, 7 in c and 3, 57 in D.
# Method: exact evaluation at integer X0 (1642 values), D-interpolation of R(X0, D) from 58 exact c-resultants,
# formal D-resultant with E(X0, D), Newton interpolation of H over Z. Run: julia first_pivot_line.jl [NPTS]
include(joinpath(@__DIR__, "iib_common.jl"))
using Printf

Rk, (k, X, D) = polynomial_ring(QQ, ["k", "X", "D"])
t0 = time()
slope = length(ARGS) > 1 ? parse(Int, ARGS[2]) : 2
icept = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 3
println("line k = ", slope, " X + ", icept)

function integral_vec(v)
    # scale a vector of rational polynomials to coprime integer coefficients
    den = reduce(lcm, [denominator(c_) for f in v for c_ in coefficients(f)])
    w = [den*f for f in v]
    num = reduce(gcd, [numerator(c_) for f in w for c_ in coefficients(f)])
    return [divexact(f, num) for f in w]
end
n, e, p = ordinary_moments(k, X)
g = reduce(gcd, n); n = integral_vec([divexact(v, g) for v in n])
println("content of the six moments (removed): ", factor(g))
println("pure-direction polynomial e = ", factor(e))

M = rows36(n, D)
Eraw = det4(M)
coefD(f, i) = coeff(f, [3], [i])        # coefficient of D^i, a polynomial in k, X (as element of Rk)
degD(f) = degree(f, 3)
@assert degD(Eraw) == 3
cE = reduce(gcd, [coefD(Eraw, i) for i in 0:3])
println("content of the cubic (removed): ", factor(cE))
E = integral_vec([divexact(Eraw, cE)])[1]
cof = cofactors3(M[2], M[3], M[4])
cc = reduce(gcd, [coefD(v, i) for v in cof for i in 0:degD(v)])
println("content of the cofactor vector (removed): ", factor(cc))
t, s0, b0, u = integral_vec([divexact(v, cc) for v in cof])
println("D-degrees of t, s0, b0, u: ", [degD(v) for v in (t, s0, b0, u)])
totdeg(f) = maximum(sum(ex[1:2]) for ex in exponent_vectors(f))
println("total opening degrees: E ", totdeg(E), " cofactors ", [totdeg(v) for v in (t, s0, b0, u)], " n ", [totdeg(v) for v in n])
# kernel check
for r in M[2:4]
    @assert sum(r[i]*[t, s0, b0, u][i] for i in 1:4) == 0
end
r3 = sum(M[1][i]*cof[i] for i in 1:4)
@assert r3 == Eraw || r3 == -Eraw
N = Nvector(n, D, t, s0, b0, u)
P, Q = scale_polys(N, D, t, s0, b0, u)
println("construction done ", round(time() - t0, digits = 1), " s")

# ---- the seven divisors ----
coefD0(f) = coeff(f, [3], [0])
Rkx, (kk, xx) = polynomial_ring(QQ, ["k", "X"])
tokx(f) = evaluate(f, [kk, xx, zero(kk)])           # for polynomials free of D
function factors_of(f)
    fa = factor(f)
    return [(p_, m_) for (p_, m_) in fa]
end
tdeg(f) = maximum(sum(ex) for ex in exponent_vectors(f))
delta = 6kk*xx^2 - 15kk*xx + 10kk - 4xx^3 + 9xx^2 - 5xx
E0 = tokx(coefD0(E))
fE0 = factors_of(E0)
println("factors of E(D=0): ", [(tdeg(p_), m_) for (p_, m_) in fE0])
L11s = [p_ for (p_, m_) in fE0 if tdeg(p_) == 11]; @assert length(L11s) == 1; L11 = L11s[1]
# Res_D(E, t) as polynomials in D over Q[k, X]
Rt = resultant(E, t, 3)
fRt = factors_of(tokx(Rt))
println("factors of Res_D(E, t): ", [(tdeg(p_), m_) for (p_, m_) in fRt])
L22s = [p_ for (p_, m_) in fRt if tdeg(p_) == 22]; L25s = [p_ for (p_, m_) in fRt if tdeg(p_) == 25]
@assert length(L22s) == 1 && length(L25s) == 1
L22 = L22s[1]; L25 = L25s[1]
fn6 = factors_of(tokx(n[6]))
println("factors of n_6: ", [(tdeg(p_), m_) for (p_, m_) in fn6])
L3s = [p_ for (p_, m_) in fn6 if tdeg(p_) == 3]; @assert length(L3s) == 1; L3 = L3s[1]
divisors = [kk, xx, delta, L11, L22, L25, L3]
names = ["k", "X", "delta", "L11", "L22", "L25", "L3"]
println("divisor total degrees: ", [tdeg(v) for v in divisors])
@assert sum(tdeg(v)*m for (v, m) in zip(divisors, [82, 82, 50, 7, 7, 19, 3])) == 1029
println("divisors done ", round(time() - t0, digits = 1), " s")

# ---- restriction to the line k = 2X + 3 ----
Rl, Xl = polynomial_ring(QQ, "X")
RlD, Dl = polynomial_ring(Rl, "D")
function online(f)        # element of Rk -> polynomial in D with coefficients in Q[X]
    out = zero(RlD)
    for (cf, ex) in zip(coefficients(f), exponent_vectors(f))
        out += cf*(slope*Xl + icept)^ex[1]*Xl^ex[2]*Dl^ex[3]
    end
    return out
end
lineX(f) = evaluate(f, [slope*Xl + icept, Xl])
El = online(E)
Pl = [online(v) for v in P]; Ql = [online(v) for v in Q]
degX(f) = maximum([degree(coeff(f, i)) for i in 0:degree(f)])
println("on the line: E (X-deg, D-deg) = ", (degX(El), degree(El)), "; P ", (maximum(degX.(Pl)), maximum(degree.(Pl))),
        "; Q ", (maximum(degX.(Ql)), maximum(degree.(Ql))))
bound = 3*(7*maximum(degX.(Pl)) + 6*maximum(degX.(Ql))) + 57*degX(El)
println("degree bound for H on the line: ", bound)

QQD, Dv = polynomial_ring(QQ, "D")
evalX(f, x0) = sum(evaluate(coeff(f, i), x0)*Dv^i for i in 0:degree(f); init = zero(QQD))

npts = length(ARGS) > 0 && parse(Int, ARGS[1]) > 0 ? parse(Int, ARGS[1]) : bound + 1
testmode = npts < bound + 1
xs = ZZRingElem[]; hs = ZZRingElem[]
x0 = -div(npts, 2); skipped = 0
denomH = nothing
while length(xs) < npts
    global x0, skipped
    X0 = QQ(x0); x0 += 1
    Ex = evalX(El, X0)
    if degree(Ex) != 3
        skipped += 1; continue
    end
    Px = [evalX(v, X0) for v in Pl]; Qx = [evalX(v, X0) for v in Ql]
    # R(X0, D) from 58 values of D
    dvals = QQFieldElem[]; rvals = QQFieldElem[]
    d0 = -29
    while length(dvals) < 58
        D0 = QQ(d0); d0 += 1
        pc = [evaluate(v, D0) for v in Px]; qc = [evaluate(v, D0) for v in Qx]
        push!(dvals, D0); push!(rvals, sylvester_res(pc, qc))
    end
    Rx = interpolate(QQD, dvals, rvals)
    @assert degree(Rx) <= 57
    # formal resultant Res_{3,57}(E, R) = lc(E)^(57 - deg R) Res(E, R)
    h = degree(Rx) < 0 ? zero(QQ) : leading_coefficient(Ex)^(57 - degree(Rx))*resultant(Ex, Rx)
    push!(xs, ZZ(numerator(X0))); push!(hs, ZZ(1)*numerator(h)); @assert denominator(h) == 1 || error("non-integral H value")
end
println("evaluation done (", npts, " nodes, ", skipped, " skipped) ", round(time() - t0, digits = 1), " s")
if testmode
    println("test mode: values ", [ndigits(v) for v in hs])
    exit(0)
end
ZX, Xz = polynomial_ring(ZZ, "X")
H = interpolate(ZX, xs, hs)
println("H on the line: degree ", degree(H), "; interpolation done ", round(time() - t0, digits = 1), " s")
@assert degree(H) <= bound
# exact multiplicities
Hq = change_base_ring(QQ, H, parent = Rl)
rest = Hq
orders = Int[]
open(joinpath(@__DIR__, "..", "w", "H_line_k$(slope)X$(icept).txt"), "w") do io
    for i in 0:degree(H)
        println(io, coeff(H, i))
    end
end
for (L, nm) in zip(divisors, names)
    global rest
    Ll = lineX(L)
    sqf = gcd(Ll, derivative(Ll))
    m = 0
    while true
        q_, r_ = divrem(rest, Ll)
        r_ == 0 || break
        rest = q_; m += 1
    end
    push!(orders, m)
    fl = factor(Ll)
    println(@sprintf("%-6s degree on line %3d, squarefree %s, factor degrees %s, exact order in H %d",
            nm, degree(Ll), degree(sqf) == 0, string(sort([degree(p_) for (p_, _) in fl])), m))
end
println("orders: ", orders)
println("residual degree: ", degree(rest))
fr = factor(rest)
println("residual factorization (degree, multiplicity): ", [(degree(p_), m_) for (p_, m_) in fr])
for L in divisors
    @assert degree(gcd(rest, lineX(L))) == 0
end
println("residual coprime to all seven restricted divisors")
println("total time ", round(time() - t0, digits = 1), " s")
# simple place used by ChatGPT on k = 2X + 3: X = 7 modulo 1009 is a root of the residual factor
if slope == 2 && icept == 3
    F = GF(1009)
    println("residual(7) mod 1009 = ", F(numerator(evaluate(rest, QQ(7))))*inv(F(denominator(evaluate(rest, QQ(7))))))
end
