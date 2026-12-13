# Check B, round 10: sample points at a second prime from OUR OWN supports (no ChatGPT data):
#   ed/di: simple roots of R_E3 = Res_X(C, E3);  ns: simple roots of R_n6;  dz: roots of multiplicity 6 of Res_X(C, E0)
#   xx: lc_X(C) without (k-1)^6;  ki: lc_k(C) without (X-1)^6;  pure: N(X) = Res_k(C, delta) by multiplicity (1, 6, 12)
#   charts and recurrences at their fixed bases; arcs at the roots of cn, ct and of 6k^3 - 9k^2 + k + 1.
# usage: points2.jl P NPER OUT cn.dat ct.dat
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
function commonX(k0, A)   # X with C(k0, X) = A(k0, X) = 0
    g = gcd(fibre(k0), FX([evaluate(Fk([A[i, j] for i in 1:size(A, 1)]), F(k0)) for j in 1:size(A, 2)]))
    [lift(r) for r in roots(g)]
end
AE3 = bivmod(Epr[4]); RE3 = resX(AE3)
for r in rts(part(RE3, 1)), x in commonX(r, AE3); println(out, "E3zero_$r $r $x $S"); end
An6 = bivmod(B.n[6]); Rn6 = resX(An6)
for r in rts(part(Rn6, 1)), x in commonX(r, An6); println(out, "ns_$r $r $x $S"); end
AE0 = bivmod(Epr[1]); RE0 = resX(AE0)
println("Res_X(C, E0): degree ", degree(RE0), "; (degree, multiplicity) of factors: ", sort([(degree(f), e) for (f, e) in factor(RE0)], by = x -> (x[2], x[1])))
for r in rts(part(RE0, 6)), x in commonX(r, AE0); println(out, "E0six_$r $r $x $S"); end
xxp = divexact(lcX, (kz - 1)^6)
for r in rts(xxp); println(out, "xx_$r $r inf $S"); end
kip = divexact(lck, (Xz - 1)^6)
for r in rts(kip); println(out, "ki_$r inf $r $S"); end
qX = 6 * Xz^2 - 15 * Xz + 10; rX = 4 * Xz^3 - 9 * Xz^2 + 5 * Xz
NX = zero(FX); rp = one(FX); qp = [one(FX)]
for i in 1:420; push!(qp, qp[end] * qX); end
for i in 0:420
    global NX += FX([Cm[i+1, j] for j in 1:325]) * rp * qp[420-i+1]; global rp *= rX
end
println("N(X): degree ", degree(NX), "; multiplicities ", sort(unique([e for (f, e) in factor(NX)])))
for (tag, mult) in [("pureother", 1), ("pureB", 6), ("pureC", 12)]
    for x in rts(part(NX, mult))
        k0 = toF(QQ(1)) * (4 * F(x)^3 - 9 * F(x)^2 + 5 * F(x)) * inv(6 * F(x)^2 - 15 * F(x) + 10)
        println(out, "$(tag)_$x $(lift(k0)) $x $S")
    end
end
println(out, "af $(lift(F(5) * inv(F(6)))) 0 300")
println(out, "onef 1 0 300")
println(out, "bXf $(lift(F(3) * inv(F(2)))) 2 300")
for r in rts(9 * kz^2 - 23 * kz + 15); println(out, "rf_$r $r $(lift(5 - 3 * F(r))) 300"); end
println(out, "kx inf inf 300")
for r in rts(18 * kz^3 - 39 * kz^2 + 25 * kz - 3); println(out, "j_$r $r $(lift(inv(F(2)))) 200"); end
for r in rts(6 * kz^2 - 15 * kz + 10); println(out, "q_$r $r $r 300"); end
function datrows(file)
    it = Iterators.Stateful(parse.(BigInt, split(read(file, String)))); rows = Any[]
    while !isempty(it)
        n = popfirst!(it); push!(rows, Fk([F(popfirst!(it)) * inv(F(popfirst!(it))) for _ in 1:n]))
    end
    rows
end
for (tag, file) in [("cn", ARGS[4]), ("ct", ARGS[5])]
    rows = datrows(file)
    for r in rts(rows[1]); println(out, "arc$(tag)_$r $r $(lift(evaluate(rows[3], F(r)))) $S"); end
end
for r in rts(6 * kz^3 - 9 * kz^2 + kz + 1); println(out, "arc0_$r $r $(lift(1 - F(r))) $S"); end
close(out)
println("done")
