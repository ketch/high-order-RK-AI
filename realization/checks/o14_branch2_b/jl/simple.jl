# Squarefree layers of H mod p, and the complete test of its multiplicity-one layer:
# for every irreducible factor g of the simple layer, at the root k0 = gen of F_p[k]/(g):
#  - C(k0, x) has full degree 29; exactly one of its roots (over the algebraic closure) carries a
#    repeated scale; that root x0 lies in F_p(k0) and is simple on C(k0, .);
#  - guards: k0, k0-1, x0, v1, v5 nonzero; the scale sextic has nonzero leading and constant
#    coefficients and gcd(Phi, Phi') is linear (root c0 != 0);
#  - opposite prefix: S_j = B(J f_phys, t'^j); the polynomials P7, P12 in G have full degrees
#    7 and 12 and gcd 1.
# usage: julia simple.jl p Hcoeffile polyfile
include("common_modp.jl"); include("prefix_common.jl")
const p = parse(Int, ARGS[1])
qs = readqpolys(ARGS[3])
const Cm = modmat(qs[1], p); const Vm = [modmat(qs[1+i], p) for i in 1:5]
const F0 = GF(p)
R0, kk = polynomial_ring(F0, "k")
Hc = [parse(Int, l) for l in eachline(ARGS[2])]
H = R0([F0(c) for c in Hc])
println("deg H mod $p = ", degree(H))
t0 = time()
sq = factor_squarefree(H)
layers = Dict{Int,typeof(H)}()
for (f, e) in sq; layers[e] = get(layers, e, one(R0)) * f; end
tot = 0
for e in sort(collect(keys(layers)))
    println("  multiplicity ", e, ": degree ", degree(layers[e]))
    global tot += e * degree(layers[e])
end
println("sum of multiplicity x degree = ", tot, " (squarefree decomposition in ", round(time() - t0, digits=1), " s)")
flush(stdout)
H1 = layers[1]
fac = factor(H1)
println("simple layer degree ", degree(H1), ", irreducible factors: ", length(fac))
toInt(c) = Int(lift(ZZ, c))
counts = Dict{String,Int}()
for (g, _) in fac
    d = degree(g)
    K, a = finite_field(g, "a")
    k0 = a
    Kx, X = polynomial_ring(K, "x")
    C0 = Kx(evalk(Cm, k0))
    status = String[]
    degree(C0) == 29 || push!(status, "degC")
    vk = [evalk(Vm[i], k0) for i in 1:5]
    rep = []
    for x in roots(C0)
        f = [Kx(vk[i])(x) for i in 1:5]
        m = cofactors_F(f)
        Kc, c = polynomial_ring(K, "c")
        Phi = Kc([K(KC[j]) * m[j] for j in 1:7])
        gg = gcd(Phi, derivative(Phi))
        if iszero(Phi) || degree(gg) >= 1
            push!(rep, (x, f, Phi, gg))
        end
    end
    if length(rep) != 1
        push!(status, "nrep=$(length(rep))")
    else
        x0, f, Phi, gg = rep[1]
        iszero(derivative(C0)(x0)) && push!(status, "x0 multiple on C")
        any(iszero, [k0, k0 - 1, x0, f[1], f[5]]) && push!(status, "guard")
        # stage-nine Hankel faces of this end (information only; the prefix test does not need them)
        hf = [6k0^2 - 15k0 + 10, -6k0^2 + 4k0 * x0 + 11k0 - 5x0 - 5, -6k0 * x0^2 + 15k0 * x0 - 10k0 + 4x0^3 - 9x0^2 + 5x0]
        any(iszero, hf) && push!(status, "on a Hankel face")
        (degree(Phi) == 6 && !iszero(coeff(Phi, 0))) || push!(status, "scale ends")
        if degree(gg) != 1
            push!(status, "gcd degree $(degree(gg))")
        else
            c0 = -coeff(gg, 0) / coeff(gg, 1)
            iszero(c0) && push!(status, "c0=0")
            fphys = [f[i] * c0^(5 - i) for i in 1:5]
            S = opposite_row(fphys)
            P7, P12, Pc, FG = prefix_polys(S)
            (degree(P7) == 7 && degree(P12) == 12) || push!(status, "prefix degrees $(degree(P7)),$(degree(P12))")
            degree(gcd(P7, P12)) == 0 || push!(status, "PREFIX GCD NONTRIVIAL")
        end
    end
    st = isempty(status) ? "fails opposite prefix (all checks passed)" : join(status, ", ")
    counts[st] = get(counts, st, 0) + d
    println("factor degree ", d, ": ", st)
    flush(stdout)
end
println("summary (sum of factor degrees per outcome):")
for (s, n) in counts; println("  ", n, "  ", s); end
println("time ", round(time() - t0, digits=1), " s")
