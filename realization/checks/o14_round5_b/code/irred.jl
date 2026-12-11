# Step 3: irreducibility of the degree-422 eliminant F over Q.
# (a) degree patterns modulo many primes (subset-sum intersection);
# (b) full factorization over Z with FLINT (Nemo factor).
# usage: julia irred.jl eliminantfile nprimes
using Nemo
elimf = ARGS[1]; np = parse(Int, ARGS[2])
coefs = [parse(BigInt, strip(l)) for l in eachline(elimf) if !isempty(strip(l))]
Zx, x = polynomial_ring(ZZ, "x")
Fz = sum(ZZ(coefs[i]) * x^(i - 1) for i in 1:length(coefs))
n = degree(Fz)
println("degree ", n, ", content ", content(Fz), ", max coefficient bits ", maximum(nbits(c) for c in coefficients(Fz)))
possible = trues(n + 1)   # possible[d+1]: a rational factor of degree d is still possible
pr = ZZ(2)
used = 0; skipped = 0
first_zero = 0
while used < np
    global pr = next_prime(pr + 1)
    Fp = Nemo.Native.GF(Int(pr))
    Rp, y = polynomial_ring(Fp, "y")
    fp = map_coefficients(c -> Fp(c), Fz; parent = Rp)
    if degree(fp) != n || degree(gcd(fp, derivative(fp))) != 0
        global skipped += 1; continue
    end
    ds = [degree(f) for (f, e) in factor(fp)]
    ss = falses(n + 1); ss[1] = true
    for d in ds
        ss = ss .| [i > d ? ss[i-d] : false for i in 1:n+1]
    end
    global possible .&= ss
    global used += 1
    nposs = count(possible[2:n])
    if used <= 12 || nposs == 0 && first_zero == 0
        println("p = ", pr, " degrees ", sort(ds), " -> possible proper factor degrees remaining ", nposs)
    end
    if nposs == 0 && first_zero == 0
        global first_zero = used
    end
end
println("primes used ", used, " (skipped ", skipped, "); possible proper factor degrees: ", findall(possible[2:n]))
println("[M->X] irreducible over Q by degree patterns: ", count(possible[2:n]) == 0, " (first reached after ", first_zero, " primes)")
flush(stdout)
t0 = time()
fz = factor(Fz)
println("FLINT factorization over Z: ", [(degree(f), e) for (f, e) in fz], " unit ", unit(fz), " in ", round(time() - t0, digits = 1), " s")
