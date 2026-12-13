# CRT of R2 mod p (r2/chart<i>/R_p*.txt) into the integer polynomial R2, from the first N primes of primes61.txt,
# N fixed by the proven bound (r2prep.jl): symmetric residues, modulus > 2 * bound.
#   julia crt2.jl i N
using Nemo, JSON
function main()
    i = parse(Int, ARGS[1]); N = parse(Int, ARGS[2])
    logb = JSON.parsefile("r2/chart$(i)_prep.json")["logR"]
    primes = [parse(Int, l) for l in readlines("primes61.txt")][1:N]
    Mbits = sum(log2(Float64(p)) for p in primes)
    @assert Mbits > logb + 2 "not enough primes"
    vals = [[ZZ(parse(BigInt, s)) for s in split(readline("r2/chart$i/R_p$p.txt"))] for p in primes]
    n = length(vals[1]); @assert all(length(v) == n for v in vals)
    acc = [ZZ(0) for _ in 1:n]; Mod = ZZ(1)
    for (t, p) in enumerate(primes)
        pz = ZZ(p); im = invmod(mod(Mod, pz), pz)
        for j in 1:n
            acc[j] += Mod * mod((vals[t][j] - mod(acc[j], pz)) * im, pz)
        end
        Mod *= pz
    end
    half = div(Mod, 2)
    res = [a > half ? a - Mod : a for a in acc]
    deg = findlast(!iszero, res) - 1
    mx = maximum(nbits(abs(x)) for x in res)
    println("chart $i: $N primes, modulus $(round(Mbits; digits=1)) bits, bound $(round(logb; digits=1)) bits; degree $deg; largest coefficient $mx bits")
    @assert mx < logb + 1
    open("r2/chart$i/R2int.txt", "w") do io
        for j in 1:deg+1; println(io, string(res[j])); end
    end
    # factorization over Q (FLINT), verified by multiplying back
    Zx, k = polynomial_ring(ZZ, "k")
    R = Zx(res[1:deg+1])
    t0 = time(); fl = factor(R)
    P = Zx(1); for (g, e) in fl; P *= g^e; end
    println("chart $i: factored in $(round(time()-t0; digits=1)) s; unit*product == R2: ", unit(fl) * P == R)
    open("r2/chart$i/factors.txt", "w") do io
        for (g, e) in sort(collect(fl); by=x -> degree(x[1]))
            println(io, e, " ", degree(g), " ", join([string(coeff(g, j)) for j in 0:degree(g)], " "))
            println("  factor degree $(degree(g)) multiplicity $e", degree(g) <= 3 ? ": $g" : "")
        end
    end
end
main()
