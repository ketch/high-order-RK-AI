# combine C'_p (data/cmod/C_<p>.bin) by CRT; symmetric reconstruction; stabilization check; primitive part;
# SHA-256 in ChatGPT's curve-file layout (rows X^j, j = 0..324, each k^i, i = 0..420, one decimal per line),
# for both signs; writes data/C.txt (same layout, our sign convention: the sign that matches, else as computed).
using SHA
NK, NX = 421, 325
files = sort(filter(f -> startswith(f, "C_"), readdir(joinpath(@__DIR__, "..", "data", "cmod"))))
ps = [parse(Int, f[3:end-4]) for f in files]
println("primes: ", length(ps))
function load(p)
    A = Array{UInt32}(undef, NK, NX)
    read!(joinpath(@__DIR__, "..", "data", "cmod", "C_$p.bin"), A)
    A
end
nuse = parse(Int, get(ARGS, 1, string(length(ps))))
acc = [BigInt(0) for _ in 1:NK, _ in 1:NX]
M = BigInt(1)
snap = nothing
for (q, p) in enumerate(ps[1:nuse])
    A = load(p)
    Mp = Int(mod(M, p)); iMp = invmod(Mp, p)
    for idx in eachindex(acc)
        r = Int(A[idx]); a = Int(mod(acc[idx], p))
        d = mod((r - a) * iMp, p)
        acc[idx] += M * d
    end
    global M *= p
    if q == nuse - 10
        global snap = [2 * x > M ? x - M : x for x in acc]
    end
end
C = [2 * x > M ? x - M : x for x in acc]
println("modulus bits ", ndigits(M, base = 2))
println("max coefficient bits ", maximum(ndigits(x, base = 2) for x in C if x != 0))
snap === nothing || println("stable over last 10 primes: ", snap == C)
g = reduce(gcd, C)
println("content bits ", ndigits(g, base = 2))
Cp = [x ÷ g for x in C]
println("max primitive coefficient bits ", maximum(ndigits(x, base = 2) for x in Cp if x != 0))
println("nonzero coefficients ", count(!iszero, Cp), " degree in X ", maximum(j - 1 for i in 1:NK, j in 1:NX if Cp[i, j] != 0),
        " degree in k ", maximum(i - 1 for i in 1:NK, j in 1:NX if Cp[i, j] != 0))
function digest(S)
    io = IOBuffer()
    for j in 1:NX, i in 1:NK
        print(io, S * Cp[i, j], "\n")
    end
    bytes2hex(sha256(take!(io)))
end
target = "46ae311dc052f89b0499d3aa33aab39afdb5536f01253f70f6f2c28577628643"
d1 = digest(1); d2 = digest(-1)
println("sha256 (+) ", d1, "\nsha256 (-) ", d2, "\nmatches ChatGPT's curve digest: ", d1 == target ? "yes (+)" : d2 == target ? "yes (-)" : "no")
sgn = d2 == target ? -1 : 1
open(joinpath(@__DIR__, "..", "data", "C.txt"), "w") do io
    for j in 1:NX, i in 1:NK
        print(io, sgn * Cp[i, j], "\n")
    end
end
