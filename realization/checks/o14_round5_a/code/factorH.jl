# (c) Factor H over Z, compare with the claimed factorization, certify irreducibility of F.
using Nemo
datadir = ARGS[1]
cert = [parse.(BigInt, split(l)) for l in readlines(joinpath(datadir, "identity.txt"))]
Zx, x = polynomial_ring(ZZ, :D)
H = Zx(ZZ.(cert[1]))
Fco = parse.(BigInt, split(read(joinpath(datadir, "ia-eliminant.txt"), String)))
F = Zx(ZZ.(Fco))
println("deg H = ", degree(H), ", deg F (file) = ", degree(F), ", content F = ", content(F))
q2 = 2x^2 + 3x + 2
q6 = 36x^6 - 60x^5 - 39x^4 + 20x^3 + 321x^2 - 470x + 200
prod_ = (x - 1)^3 * q2 * q6^2 * F
# H = lambda * prod_ ?
lam = leading_coefficient(H) // leading_coefficient(prod_)
println("H / ((D-1)^3 q2 q6^2 F) constant? ", leading_coefficient(prod_) * H == leading_coefficient(H) * prod_, "  ratio ", lam)
t0 = time()
fac = factor(H)
println("factor(H) over Z (", round(time() - t0, digits = 1), " s): unit ", unit(fac))
for (g, e) in fac
    println("  degree ", degree(g), " multiplicity ", e, degree(g) <= 6 ? string("  ", g) : "")
end
bigs = [g for (g, e) in fac if degree(g) == 422]
println("degree-422 factor equals +-F: ", length(bigs) == 1 && (bigs[1] == F || bigs[1] == -F))
t0 = time()
fF = factor(F)
println("factor(F) directly: ", [(degree(g), e) for (g, e) in fF], "  (", round(time() - t0, digits = 1), " s)")
println("is_irreducible(F): ", is_irreducible(F))
# modular certificate: degrees of the modular factors, subset sums
possible = Set(0:422)
for p in (1009, 1013, 1019, 1021, 1031, 1000003)
    Fp, y = polynomial_ring(GF(p), :y)
    Fpol = Fp([GF(p)(c) for c in Fco])
    @assert degree(Fpol) == 422
    sqf = isone(gcd(Fpol, derivative(Fpol)))
    fp = factor(Fpol)
    degs = sort([degree(g) for (g, e) in fp for _ in 1:e])
    mults = [e for (g, e) in fp]
    sums = Set([0])
    for d in degs
        sums = union(sums, Set(s + d for s in sums))
    end
    global possible = intersect(possible, sums)
    println("p = ", p, " squarefree ", sqf, " all multiplicities one ", all(==(1), mults), " degrees ", degs,
            "  remaining proper degrees ", length(setdiff(possible, Set([0, 422]))))
end
# Also check: F coprime to the small factors and squarefree over Q
println("gcd(F, F') = ", gcd(F, derivative(F)), "; gcd(F, (D-1) q2 q6) = ", gcd(F, (x - 1) * q2 * q6))
# discriminant / resultant of F with the small factors nonzero => D0 root of F is a simple root of H
