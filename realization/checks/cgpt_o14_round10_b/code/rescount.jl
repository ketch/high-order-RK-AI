# Check B, round 10 (own code): divisor counts on the moving curve from resultants and leading forms of our exact
# curve C(k, X), reduced modulo p = 1,000,003 [M]. Compared with ChatGPT's support polynomials (centres.json,
# read as data) and with the counts of the round-10 table.
#  (1) lc_X(C)(k): order at k0 = sum over places over k0 of max(0, -v(X))  (if C(k0, 0) != 0)  -> X poles, finite k
#  (2) lc_k(C)(X): order at X0 = sum over places over X0 of max(0, -v(k))  (if C(0, X0) != 0)  -> k poles, finite X
#  (3) top form of C in the direction k ~ X ~ 1/t: places with X/k -> y finite nonzero
#  (4) R_E3(k) = Res_X(C, E3): order at k0 = sum over places over k0 (X finite) of v(E3)   (lc's nonzero at k0)
#  (5) R_n6(k) = Res_X(C, n6), likewise for n6
#  (6) N(X) = Res_k(C, delta), delta = q(X) k - r(X): order at X0 = sum of v(delta) over places over X0 (k finite)
include(joinpath(@__DIR__, "loadC.jl"))
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
using Nemo
const p = 1000003
F = Nemo.Native.GF(p)
Fk, kz = polynomial_ring(F, "k")
FX, Xz = polynomial_ring(F, "X")
Cint = loadC()
Cm = [F(Cint[i, j]) for i in 1:421, j in 1:325]       # Cm[i+1, j+1] = coeff of k^i X^j
toF(q) = F(numerator(q)) * inv(F(denominator(q)))
# ChatGPT supports
sup = Dict{String,Any}()
for l in eachline(ARGS[1])
    s = split(l); s[2] == "0" || continue
    sup[s[1]] = Fk([F(parse(Int, x)) for x in s[3:end]])
end
ratpoly(R, cf) = R([toF(QQ(c)) for c in cf])
function report(name, Rp, specials)
    println("== $name: degree ", degree(Rp))
    fac = factor(Rp)
    bymult = Dict{Int,Vector{Int}}()
    for (f, e) in fac
        push!(get!(bymult, e, Int[]), degree(f))
    end
    for e in sort(collect(keys(bymult)))
        ds = sort(bymult[e]); println("   multiplicity $e: ", length(ds), " irreducible factors, total degree ", sum(ds), ds[end] <= 6 ? "  degrees $ds" : "  (largest $(ds[end]))")
    end
    rest = Rp
    for (lab, g) in specials
        m = 0
        while degree(g) > 0 && iszero(rem(rest, g)); rest = divexact(rest, g); m += 1; end
        println("   special $lab (degree $(degree(g))): exact multiplicity $m")
    end
    println("   remaining after specials: degree ", degree(rest), ", squarefree: ", degree(gcd(rest, derivative(rest))) == 0)
    rest
end
# (1) lc_X(C)
lcX = Fk([Cm[i, 325] for i in 1:421])
r1 = report("lc_X(C)(k)", lcX, [("k-1", kz - 1)])
for key in ["xxf", "xxi"]
    g = sup[key]; println("   $key support degree $(degree(g)): divides remaining: ", iszero(rem(r1, g)))
end
println("   remaining == xxf*xxi up to a constant: ", degree(r1) == degree(sup["xxf"]) + degree(sup["xxi"]) && iszero(rem(r1, sup["xxf"] * sup["xxi"])))
println("   C(k, 0) coprime to lc_X: ", degree(gcd(lcX, Fk([Cm[i, 1] for i in 1:421]))) == 0)
# (2) lc_k(C)
lck = FX([Cm[421, j] for j in 1:325])
toX(g) = FX([coeff(g, i) for i in 0:degree(g)])
r2 = report("lc_k(C)(X)", lck, [("X-1", Xz - 1)])
println("   remaining == kif support up to a constant: ", degree(r2) == degree(sup["kif"]) && iszero(rem(r2, toX(sup["kif"]))))
println("   C(0, X) coprime to lc_k: ", degree(gcd(lck, FX([Cm[1, j] for j in 1:325]))) == 0)
# (3) top form along k ~ X
dmax = maximum(i + j for i in 0:420, j in 0:324 if !iszero(Cm[i+1, j+1]))
H = FX([ (0 <= dmax - j <= 420) ? Cm[dmax-j+1, j+1] : F(0) for j in 0:324])
println("== top form: total degree $dmax")
r3 = report("H(y), y = X/k", H, [("2y-3", 2 * Xz - 3), ("y", Xz)])
println("   remaining == kxf*kxi supports up to a constant: ", degree(r3) == degree(sup["kxf"]) + degree(sup["kxi"]) && iszero(rem(r3, toX(sup["kxf"]) * toX(sup["kxi"]))))
# resultants in X by evaluation/interpolation (points avoiding the zeros of both leading coefficients)
B = build()
coefD(pp, i) = (q = zero(RR); for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp)); ex[3] == i && (q += cf * kk^ex[1] * XX^ex[2]); end; q)
E3poly = divexact(coefD(B.E, 3), B.gE)
function bivmod(pp)   # Q[k,X] -> matrix of F coefficients M[i+1, j+1]
    M = zeros(Int, 0, 0)
    dk = degree(pp, 1); dx = degree(pp, 2)
    A = [F(0) for _ in 0:dk, _ in 0:dx]
    for (cf, ex) in zip(coefficients(pp), exponent_vectors(pp))
        A[ex[1]+1, ex[2]+1] += toF(cf)
    end
    A
end
function resX(A)
    dk = size(A, 1) - 1; dx = size(A, 2) - 1
    N = 420 * dx + 324 * dk
    lcA = Fk([A[i, end] for i in 1:dk+1])
    xs = elem_type(F)[]; ys = elem_type(F)[]
    kv = 2
    while length(xs) < N + 1
        kv += 1; k0 = F(kv)
        (iszero(evaluate(lcX, k0)) || iszero(evaluate(lcA, k0))) && continue
        pc = FX([evaluate(Fk([Cm[i, j] for i in 1:421]), k0) for j in 1:325])
        pa = FX([evaluate(Fk([A[i, j] for i in 1:dk+1]), k0) for j in 1:dx+1])
        push!(xs, k0); push!(ys, resultant(pc, pa))
    end
    interpolate(Fk, xs, ys), N
end
# column polys of C in k (for speed)
Ccols = [Fk([Cm[i, j] for i in 1:421]) for j in 1:325]
function resX2(A)
    dk = size(A, 1) - 1; dx = size(A, 2) - 1
    N = 420 * dx + 324 * dk
    lcA = Fk([A[i, end] for i in 1:dk+1])
    Acols = [Fk([A[i, j] for i in 1:dk+1]) for j in 1:dx+1]
    xs = elem_type(F)[]; ys = elem_type(F)[]
    kv = 2
    while length(xs) < N + 1
        kv += 1; k0 = F(kv)
        (iszero(evaluate(lcX, k0)) || iszero(evaluate(lcA, k0))) && continue
        pc = FX([evaluate(c, k0) for c in Ccols])
        pa = FX([evaluate(c, k0) for c in Acols])
        push!(xs, k0); push!(ys, resultant(pc, pa))
    end
    interpolate(Fk, xs, ys), N
end
qk = 6 * kz^2 - 15 * kz + 10
jk = 18 * kz^3 - 39 * kz^2 + 25 * kz - 3
rk = 9 * kz^2 - 23 * kz + 15
cn = nothing
specE = [("k", kz), ("k-1", kz - 1), ("k-2", kz - 2), ("6k-5", 6 * kz - 5), ("2k-3", 2 * kz - 3), ("3k-5", 3 * kz - 5),
         ("q", qk), ("j", jk), ("9k^2-23k+15", rk), ("ed", sup["ed"]), ("di", sup["di"])]
RE3, N = resX2(bivmod(E3poly))
println("R_E3 degree bound $N")
rE = report("R_E3(k) = Res_X(C, E3)", RE3, specE)
println("   lc_X(C) part of the remainder: gcd degree ", degree(gcd(rE, lcX)))
Rn6, N = resX2(bivmod(B.n[6]))
println("R_n6 degree bound $N")
# cn and ct bases (round-10 data files, first rows), reduced mod p
function datpoly(file)
    it = Iterators.Stateful(parse.(BigInt, split(read(file, String))))
    n = popfirst!(it); cs = [F(popfirst!(it)) * inv(F(popfirst!(it))) for _ in 1:n]
    Fk(cs)
end
cnp = datpoly(ARGS[2]); ctp = datpoly(ARGS[3])
specn = [("k", kz), ("k-1", kz - 1), ("k-2", kz - 2), ("6k-5", 6 * kz - 5), ("2k-3", 2 * kz - 3), ("3k-5", 3 * kz - 5),
         ("q", qk), ("j", jk), ("9k^2-23k+15", rk), ("cn", cnp), ("ct", ctp), ("ns", sup["ns"])]
rn = report("R_n6(k) = Res_X(C, n6)", Rn6, specn)
println("   lc_X(C) part of the remainder: gcd degree ", degree(gcd(rn, lcX)))
# (6) N(X) = Res_k(C, q(X) k - r(X)) = +- sum_i c_i(X) r^i q^(420-i)
qX = 6 * Xz^2 - 15 * Xz + 10; rX = 4 * Xz^3 - 9 * Xz^2 + 5 * Xz
NX = zero(FX); rp = one(FX); qp = [one(FX)]
for i in 1:420; push!(qp, qp[end] * qX); end
for i in 0:420
    ci = FX([Cm[i+1, j] for j in 1:325])
    global NX += ci * rp * qp[420-i+1]
    global rp *= rX
end
specX = [("X", Xz), ("X-1", Xz - 1), ("X-2", Xz - 2), ("4X-5", 4 * Xz - 5), ("4X-9", 4 * Xz - 9), ("9X+11", 9 * Xz + 11), ("2X-1", 2 * Xz - 1),
         ("q(X)", qX), ("3X^2-7X+5 (X = 5-3k*, 9k*^2-23k*+15 = 0)", 3 * Xz^2 - 7 * Xz + 5)]
rNX = report("N(X) = Res_k(C, delta)", NX, specX)
println("   gcd with lc_k(C): degree ", degree(gcd(rNX, lck)))
println("done")
