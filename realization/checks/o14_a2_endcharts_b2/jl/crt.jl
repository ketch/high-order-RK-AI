# CRT of DELTA*R mod p (runs/chart<i>/R_p*.txt) into the integer polynomial R_int, using the first N primes of
# primes61.txt, N from the proven bound (bound.py: log2 |coefficients of R_int| <= LOGB). Symmetric residues.
#   julia crt.jl <i> <N> <LOGB>
using Nemo
function main()
    i = parse(Int, ARGS[1]); N = parse(Int, ARGS[2]); logb = parse(Float64, ARGS[3])
    primes = [parse(Int, l) for l in readlines("primes61.txt")][1:N]
    Mbits = sum(log2(Float64(p)) for p in primes)
    @assert Mbits > logb + 1 "not enough primes: $(Mbits) bits vs bound $(logb)"
    vals = Vector{Vector{ZZRingElem}}()
    for p in primes
        fn = "runs/chart$i/R_p$p.txt"
        push!(vals, [ZZ(parse(BigInt, s)) for s in split(readline(fn))])
    end
    n = length(vals[1]); @assert all(length(v) == n for v in vals)
    # Garner-free incremental CRT per coefficient with a product tree on the moduli would be faster; sequential is enough
    res = Vector{ZZRingElem}(undef, n)
    Mod = ZZ(1)
    acc = [ZZ(0) for _ in 1:n]
    for (t, p) in enumerate(primes)
        pz = ZZ(p)
        inv_M = invmod(mod(Mod, pz), pz)
        for j in 1:n
            # acc_j := acc_j + Mod * ((v - acc_j) * inv_M mod p)
            d = mod((vals[t][j] - mod(acc[j], pz)) * inv_M, pz)
            acc[j] += Mod * d
        end
        Mod *= pz
    end
    half = div(Mod, 2)
    for j in 1:n
        res[j] = acc[j] > half ? acc[j] - Mod : acc[j]
    end
    deg = findlast(!iszero, res) - 1
    mx = maximum(nbits(abs(x)) for x in res)
    println("chart $i: $(N) primes, modulus $(round(Mbits; digits=1)) bits, bound $(logb) bits; degree $deg; max coefficient size $mx bits")
    @assert mx < logb + 1
    open("runs/chart$i/Rint.txt", "w") do io
        for j in 1:deg+1
            println(io, string(res[j]))
        end
    end
end
main()
