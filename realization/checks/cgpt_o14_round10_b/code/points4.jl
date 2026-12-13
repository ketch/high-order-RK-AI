# Check B, round 10: sample points at a second prime from OUR OWN supports (no ChatGPT data):
#   ed/di: simple roots of R_E3 = Res_X(C, E3);  ns: simple roots of R_n6;  dz: roots of multiplicity 6 of Res_X(C, E0)
#   xx: lc_X(C) without (k-1)^6;  ki: lc_k(C) without (X-1)^6;  pure: N(X) = Res_k(C, delta) by multiplicity (1, 6, 12)
#   charts and recurrences at their fixed bases; arcs at the roots of cn, ct and of 6k^3 - 9k^2 + k + 1.
# usage: points4.jl P NPER OUT   (zeros of n1 of multiplicity 2: the round-7 group with n1 = 0, n2 != 0)
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
using Nemo
const p = parse(Int, ARGS[1]); nper = parse(Int, ARGS[2])
F = Nemo.Native.GF(p)
Fk, kz = polynomial_ring(F, "k"); FX, Xz = polynomial_ring(F, "X")
toF(q) = F(numerator(q)) * inv(F(denominator(q)))
Cint = loadC()
Cm = [F(Cint[i, j]) for i in 1:421, j in 1:325]
Ccols = [Fk([Cm[i, j] for i in 1:421]) for j in 1:325]
lcX = Ccols[325]
lck = FX([Cm[421, j] for j in 1:325])
B = build()
coefD(pp, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
Epr = [divexact(coefD(B.E, i), B.gE) for i in 0:3]
function bivmod(pp)
    A = [F(0) for _ in 0:degree(pp, 1), _ in 0:degree(pp, 2)]
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); A[ex[1]+1, ex[2]+1] += toF(cf); end
    A
end
function resX(A)
    dk = size(A, 1) - 1; dx = size(A, 2) - 1; N = 420 * dx + 324 * dk
    lcA = Fk([A[i, end] for i in 1:dk+1]); Acols = [Fk([A[i, j] for i in 1:dk+1]) for j in 1:dx+1]
    xs = elem_type(F)[]; ys = elem_type(F)[]; kv = 2
    while length(xs) < N + 1
        kv += 1; k0 = F(kv)
        (iszero(evaluate(lcX, k0)) || iszero(evaluate(lcA, k0))) && continue
        push!(xs, k0); push!(ys, resultant(FX([evaluate(c, k0) for c in Ccols]), FX([evaluate(c, k0) for c in Acols])))
    end
    interpolate(Fk, xs, ys)
end
part(Rp, mult) = prod([f for (f, e) in factor(Rp) if e == mult]; init = one(parent(Rp)))
lift(r) = Nemo.lift(ZZ, r)
rts(f) = sort([lift(r) for r in roots(f)])[1:min(end, nper)]
fibre(k0) = FX([evaluate(c, F(k0)) for c in Ccols])
out = open(ARGS[3], "w")
S = 120
function commonX(k0, A)
    g = gcd(fibre(k0), FX([evaluate(Fk([A[i, j] for i in 1:size(A, 1)]), F(k0)) for j in 1:size(A, 2)]))
    [lift(r) for r in roots(g)]
end
An1 = bivmod(B.n[1]); Rn1 = resX(An1)
println("R_n1 = Res_X(C, n1): degree ", degree(Rn1), "; (degree, multiplicity): ", sort([(degree(f), e) for (f, e) in factor(Rn1)], by = x -> (x[2], x[1])))
for (f, e) in factor(Rn1)
    e == 2 || continue
    for r in sort([lift(x) for x in roots(f)])[1:min(end, nper)], x in commonX(r, An1)
        println(out, "n1sq_deg$(degree(f))_$r $r $x $S")
    end
end
close(out)
println("done")
