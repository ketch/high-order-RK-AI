# Q17: factor the exact Res_D(C, C_D) (from disc_crt.jl) over Z with FLINT (fmpz_poly_factor), check the
# product, and give independent irreducibility certificates (modular degree patterns) for the large factors.
# usage: julia disc_factor.jl STATE DISCFILE OUTFILE
using Nemo
state, discfile, outfile = ARGS
Zx, a = polynomial_ring(ZZ, "a")
R = Zx([ZZ(parse(BigInt, l)) for l in eachline(discfile)])
println(state, ": Res_D(C, C_D) degree ", degree(R), ", content ", content(R))
Rp = divexact(R, content(R))
println("primitive part degree ", degree(Rp))
t0 = time()
fac = factor(Rp)
println("factored in ", round(time() - t0, digits = 1), " s; unit ", unit(fac))
lst = sort([(degree(h), e, h) for (h, e) in fac if degree(h) > 0], by = z -> (z[1], z[2]))
prod_back = unit(fac) * prod(h^e for (d, e, h) in lst; init = one(Zx)) * prod(h^e for (h, e) in fac if degree(h) == 0; init = one(Zx))
println("product of the factors equals the primitive part: ", prod_back == Rp)
println("number of factors ", length(lst), "; sum of degree*multiplicity ", sum(d * e for (d, e, h) in lst))
open(outfile, "w") do io
    for (d, e, h) in lst
        println("  degree ", d, " multiplicity ", e, d <= 5 ? "  = $h" : "")
        println(io, e, " ", d, " ", join([string(coeff(h, i)) for i in 0:d], " "))
    end
end
# degree-pattern certificates for factors of degree > 20
function subset_sums(ds)
    s = Set([0])
    for d in ds
        s = union(s, Set(x + d for x in s))
    end
    s
end
for (d, e, h) in lst
    d > 20 || continue
    possible = Set(1:(d - 1))
    p = ZZ(1000000)
    used = 0
    while !isempty(possible) && used < 60
        p = next_prime(p + 1)
        F = Nemo.Native.GF(Int(p))
        Fx, y = polynomial_ring(F, "y")
        hb = map_coefficients(c -> F(c), h; parent = Fx)
        degree(hb) == d || continue
        degree(gcd(hb, derivative(hb))) == 0 || continue
        ds = Int[]
        for (g, m) in factor(hb); append!(ds, fill(degree(g), m)); end
        possible = intersect(possible, subset_sums(ds))
        used += 1
    end
    println("factor of degree ", d, " (multiplicity ", e, "): proper factor degrees left after ", used, " primes: ", isempty(possible) ? "none -> irreducible" : collect(possible))
end
