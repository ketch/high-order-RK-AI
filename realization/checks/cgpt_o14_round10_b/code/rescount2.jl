# Check B, round 10: multiplicities of ChatGPT's dz, tz, uc, ti supports (centres.json, mod 1,000,003) in
# resultants of our own polynomials [M]:
#   R_E0 = Res_X(C, E_0)       (E_0 = E(D = 0): a D-zero of the curve is a zero of E_0)
#   R_t  = Res_X(C, Res_D(E, t)),  R_u = Res_X(C, Res_D(E, u))   (t, u: numerator and denominator of T)
# Each place over k0 with the curve's D a common root contributes its order; other roots of the cubic E can add
# further (spurious) zeros, so only lower bounds / divisibility are meaningful for R_t, R_u.
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
using Nemo
const p = 1000003
F = Nemo.Native.GF(p)
Fk, kz = polynomial_ring(F, "k"); FX, Xz = polynomial_ring(F, "X")
toF(q) = F(numerator(q)) * inv(F(denominator(q)))
Cint = loadC()
Ccols = [Fk([F(Cint[i, j]) for i in 1:421]) for j in 1:325]
lcX = Ccols[325]
sup = Dict{String,Any}()
for l in eachline(ARGS[1])
    s = split(l); s[2] == "0" || continue
    sup[s[1]] = Fk(elem_type(F)[F(parse(Int, x)) for x in s[3:end]])
end
B = build()
coefD(pp, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
Epr = [divexact(coefD(B.E, i), B.gE) for i in 0:3]
# bivariate polys over F as matrices
function bivF(pp)
    A = [F(0) for _ in 0:max(degree(pp, 1), 0), _ in 0:max(degree(pp, 2), 0)]
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); A[ex[1]+1, ex[2]+1] += toF(cf); end
    A
end
evalk(A, k0) = FX([sum(A[i, j] * k0^(i - 1) for i in 1:size(A, 1)) for j in 1:size(A, 2)])
# Res_D(E, g) at a given k0 as a polynomial in X: interpolate over X
function resD_at(k0, Ecs, gcs, degX)
    xs = elem_type(F)[]; ys = elem_type(F)[]; xv = 0
    FD, Dz = polynomial_ring(F, "D")
    while length(xs) < degX + 1
        xv += 1; x0 = F(xv)
        e = FD([evaluate(evalk(A, k0), x0) for A in Ecs]); g = FD([evaluate(evalk(A, k0), x0) for A in gcs])
        (degree(e) == length(Ecs) - 1 && degree(g) == length(gcs) - 1) || continue
        push!(xs, x0); push!(ys, resultant(e, g))
    end
    interpolate(FX, xs, ys)
end
function resX_of(fun, degX, degk)
    N = 420 * degX + 324 * degk
    xs = elem_type(F)[]; ys = elem_type(F)[]; kv = 2
    while length(xs) < N + 1
        kv += 1; k0 = F(kv)
        iszero(evaluate(lcX, k0)) && continue
        w = fun(k0)
        degree(w) == degX || continue
        push!(xs, k0); push!(ys, resultant(FX([evaluate(c, k0) for c in Ccols]), w))
    end
    interpolate(Fk, xs, ys)
end
function mult(Rp, g)
    m = 0
    while iszero(rem(Rp, g)); Rp = divexact(Rp, g); m += 1; end
    m
end
E0 = bivF(Epr[1])
RE0 = resX_of(k0 -> evalk(E0, k0), size(E0, 2) - 1, size(E0, 1) - 1)
println("R_E0: degree ", degree(RE0), "; multiplicity of dz support (deg $(degree(sup["dz"]))): ", mult(RE0, sup["dz"]),
        "; of tz: ", mult(RE0, sup["tz"]))
Ecs = [bivF(e) for e in Epr]
for (name, poly, keys) in [("t", B.t, ["tz", "dz", "uc"]), ("u", B.u, ["uc", "ti", "tz", "dz"])]
    gcs = [bivF(coefD(poly, i)) for i in 0:2]
    dX = 2 * maximum(degree(e, 2) for e in Epr) + 3 * maximum(degree(coefD(poly, i), 2) for i in 0:2)
    dk = 2 * maximum(degree(e, 1) for e in Epr) + 3 * maximum(degree(coefD(poly, i), 1) for i in 0:2)
    # actual X-degree of Res_D at a random k
    w0 = resD_at(F(12345), Ecs, gcs, dX)
    dXa = degree(w0)
    Rp = resX_of(k0 -> resD_at(k0, Ecs, gcs, dX), dXa, dk)
    println("R_$name: X-degree of Res_D $dXa (bound $dX); degree ", degree(Rp), "; multiplicities: ",
            join(["$key $(mult(Rp, sup[key]))" for key in keys], ", "))
    for key in keys
        g = sup[key]; q = Rp
        for _ in 1:mult(Rp, g); q = divexact(q, g); end
    end
end
println("done")
