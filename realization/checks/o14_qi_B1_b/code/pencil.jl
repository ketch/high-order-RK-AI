# Exceptional II-beta pencils (bb/README.md "Exceptional II-beta pairs ..."), own code.
# At an exceptional opening (k0, X0) (e = p = 0: (5/6, 0), (3/2, 2), (k, 5 - 3k) with 9k^2 - 23k + 15 = 0) the
# stage-nine row is N = u A + v P for every [u:v]; v = 0 is the pure direction (excluded by hand), so n = a A + P.
# Pivot-0 chart (rows 4,5,6 solved by their cofactors, u0 != 0): E (det of rows 3..6 / its D-content),
# P0, Q0 as in setup.jl, Lambda(a) = Res^D(E, Res^c_{6,7}(P0, Q0)) by exact evaluation at integer a and
# interpolation (over Q; over the quadratic field the two rational components are interpolated separately and the
# rational norm is formed). Output: the factorization of Lambda (or of its norm) over Q, written to work/.
# usage: julia pencil.jl 5/6 | 3/2 | quad
include(joinpath(@__DIR__, "setup.jl"))
case = ARGS[1]
if case == "quad"
    Qw, w = polynomial_ring(QQ, "w")
    K, kg = number_field(9 * w^2 - 23 * w + 15, "k")
    k0 = kg; X0 = 5 - 3 * kg
else
    K = QQ
    k0 = case == "5/6" ? QQ(5, 6) : QQ(3, 2)
    X0 = case == "5/6" ? QQ(0) : QQ(2)
end
PR, (av, Dv, cv) = polynomial_ring(K, ["a", "D", "c"])
kk0 = PR(k0); XX0 = PR(X0)
_, e0, p0, F = opening_moments(kk0, XX0)
println("case ", case, ": e = ", e0, ", p = ", p0)
iszero(e0) && iszero(p0) || error("not an exceptional point")
# A_j, P_j at (k0, X0)
phi = 6 * kk0^2 - 15 * kk0 + 10
Fj = [kk0^j - kk0^3 * phi for j in 1:5]
A = [one(PR)]; Pp = [zero(PR)]
for j in 1:5
    push!(A, XX0 * A[j]); push!(Pp, XX0 * Pp[j] + Fj[j])
end
n = [av * A[j] + Pp[j] for j in 1:6]
D, c = Dv, cv
M4 = rows3to6(n, D)
Efull = det(matrix(PR, M4))
# D-content of Efull (a polynomial in a)
function content_D(p)
    terms = Dict{Int,typeof(p)}()
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        terms[ex[2]] = get(terms, ex[2], zero(p)) + cf * av^ex[1] * cv^ex[3]
    end
    reduce(gcd, values(terms))
end
gE = content_D(Efull)
E = divexact(Efull, gE)
println("E: content in D = ", factor(gE), "; degrees (a, D) = ", (degree(E, 1), degree(E, 2)))
# rows 4,5,6 cofactors (raw), then content removed
M3 = M4[2:4, :]
cof = [(-1)^(i + 1) * det3(M3[:, setdiff(1:4, i)]) for i in 1:4]
gc_ = reduce(gcd, cof)
t, s0, b0, u = [divexact(x, gc_) for x in cof]
println("cofactor content: ", factor(gc_), "; degrees of (t, s0, b0, u) in (a, D): ", [(degree(x, 1), degree(x, 2)) for x in (t, s0, b0, u)])
V = 2 * D * t
N0 = 2 * (3 * (D * u + t) - D * s0) * n[1] + (b0 - 3 * (4 * u - s0)) * n[2]
N = [V * n[j] for j in 1:6]
P = sum(PR(W0[j]) * c^j * N[j] for j in 1:6) - N0
Jf1 = sum(PR(WJ[j]) * c^j * N[j] for j in 1:6); f1 = sum(PR(WF1[j]) * c^j * N[j] for j in 1:6)
Q = D * (c * t * Jf1 + (s0 - 2 * u) * N0 + (u - c * t) * PR(KAPPA) * f1) - 2 * t * N0 - (2 * (s0 - 3 * u) + b0) * N[1]
dg(p) = (degree(p, 1), degree(p, 2), degree(p, 3))
println("degrees (a, D, c): E ", dg(E), ", P ", dg(P), ", Q ", dg(Q))
# formal degree bounds of the eliminant
dRa = 7 * degree(P, 1) + 6 * degree(Q, 1); dRD = 7 * degree(P, 2) + 6 * degree(Q, 2)
dE = degree(E, 2)
dL = dRD * degree(E, 1) + dE * dRa
println("formal bounds: R degrees (a, D) <= (", dRa, ", ", dRD, "); Lambda degree <= ", dL)
Kd, Dd = polynomial_ring(K, "Dd")
function sylv(a::Vector, b::Vector, Rg)
    ma = length(a) - 1; nb = length(b) - 1; Nn = ma + nb
    Mt = zero_matrix(Rg, Nn, Nn)
    for i in 1:nb, j in 0:ma; Mt[i, i+ma-j] = a[j+1]; end
    for i in 1:ma, j in 0:nb; Mt[nb+i, i+nb-j] = b[j+1]; end
    Mt
end
function lam_at(a0)
    sp = p -> evaluate(p, [1], [PR(a0)])
    Es, Ps, Qs = sp(E), sp(P), sp(Q)
    cfD(p, i, j) = coeff(p, [2, 3], [i, j])     # constant in K (only a substituted)
    toK(x) = iszero(x) ? zero(K) : K(coeff(x, 1))   # x is a constant polynomial
    cP = [sum(toK(cfD(Ps, i, j)) * Dd^i for i in 0:degree(P, 2)) for j in 0:6]
    cQ = [sum(toK(cfD(Qs, i, j)) * Dd^i for i in 0:degree(Q, 2)) for j in 0:7]
    Rm = det(sylv(cP, cQ, Kd))
    degree(Rm) <= dRD || error("R degree")
    Rv = [coeff(Rm, i) for i in 0:dRD]
    Ev = [toK(cfD(Es, i, 0)) for i in 0:dE]
    det(sylv(Ev, Rv, K))
end
Rx, x = polynomial_ring(QQ, "x")
function newton_interp(xv, yv)
    m = length(xv); a = copy(yv)
    for j in 2:m, i in m:-1:j
        a[i] = (a[i] - a[i-1]) // (xv[i] - xv[i-j+1])
    end
    pp = Rx(a[m])
    for i in m-1:-1:1
        pp = pp * (x - xv[i]) + a[i]
    end
    pp
end
npts = dL + 1; extra = 8
nodes = [QQ(i) for i in -(div(npts + extra, 2)):(npts + extra - div(npts + extra, 2) - 1)]
t0 = time()
vals = [lam_at(a0) for a0 in nodes]
println("evaluated Lambda at ", length(nodes), " nodes in ", round(time() - t0, digits = 1), " s")
if K == QQ
    comps = [vals]
else
    comps = [[coeff(v, 0) for v in vals], [coeff(v, 1) for v in vals]]
end
polys = typeof(x)[]
for cv_ in comps
    pI = newton_interp(nodes[1:npts], cv_[1:npts])
    ok = all(evaluate(pI, nodes[i]) == cv_[i] for i in npts+1:length(nodes))
    println("interpolated component of degree ", degree(pI), "; check at ", extra, " extra nodes: ", ok)
    ok || error("interpolation check failed")
    push!(polys, pI)
end
if K == QQ
    Lam = polys[1]
else
    # Lambda = r0 + r1 k with 9k^2 - 23k + 15 = 0: rational norm = Res_k(9k^2-23k+15, r0 + r1 k)
    r0, r1 = polys
    Lam = 9 * r0^2 + 23 * r0 * r1 + 15 * r1^2
    println("norm formula check at a = 3 (Lam = 9 Norm): ", evaluate(Lam, QQ(3)) == 9 * norm(lam_at(QQ(3))))
end
println("Lambda (or its norm): degree ", degree(Lam), ", zero: ", iszero(Lam))
fl = factor(Lam)
for (g, e) in sort(collect(fl), by = z -> degree(z[1]))
    println("  factor degree ", degree(g), " multiplicity ", e, degree(g) <= 3 ? "  : $(g)" : "")
end
fn = "work/pencil_$(replace(case, "/" => "_"))_factors.txt"
open(fn, "w") do io
    for (g, e) in fl
        println(io, e, " ", join([string(coeff(g, i)) for i in 0:degree(g)], " "))
    end
end
if K != QQ
    open("work/pencil_quad_r0r1.txt", "w") do io
        println(io, join([string(coeff(polys[1], i)) for i in 0:degree(polys[1])], " "))
        println(io, join([string(coeff(polys[2], i)) for i in 0:degree(polys[2])], " "))
    end
end
println("written ", fn)
