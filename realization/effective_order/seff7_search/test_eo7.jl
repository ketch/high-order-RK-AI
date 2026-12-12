# Test of eo7.jl: residual at a stored method (z from make_starts.py ... z) in modes full and d1, Float64 and
# BigFloat; penalties; and that zfromtab inverts tableau. Usage: julia test_eo7.jl tables.json z.txt
include(joinpath(@__DIR__, "eo7.jl"))
Tb = load(ARGS[1]); s = Tb.s
zs = [l for l in readlines(ARGS[2]) if !isempty(strip(l))]
nA = s * (s - 1) ÷ 2
for T in (Float64, BigFloat)
    setprecision(BigFloat, 480)
    zall = [parse(T, w) for w in zs]
    A = zeros(T, s, s); k = 0
    for i in 2:s, j in 1:i-1
        k += 1; A[i, j] = zall[k]
    end
    b = zall[nA+1:nA+s]; beta = zall[nA+s+1:end]
    for mode in (:full, :d1)
        cfg = Cfg(mode = mode)
        zab = mode == :full ? vcat(zall[1:nA], b) : [A[i, j] for i in 2:s for j in 1:i-1 if !(i == s && j == 1)]
        z = vcat(zab, beta)
        r = zeros(T, length(Tb.tm)); resid!(r, z, Tb, cfg)
        A2, b2, _ = tableau(z, s, cfg)
        println("$T mode $mode: max |E| = ", Float64(maximum(abs, r)), "  |A - A2| = ", Float64(maximum(abs, A - A2)),
                "  |b - b2| = ", Float64(maximum(abs, b - b2)))
    end
end
# penalties at the stored method: zero for delta below the smallest gap, positive above
zall = [parse(Float64, w) for w in zs]
A = zeros(s, s); k = 0
for i in 2:s, j in 1:i-1
    global k += 1; A[i, j] = zall[k]
end
c = vec(sum(A, dims = 2)); gap = minimum(abs(c[i] - c[j]) for i in 1:s for j in i+1:s)
for (d, R) in ((0.5 * gap, 100.0), (2 * gap, 100.0), (0.5 * gap, 0.1))
    cfg = Cfg(mode = :full, delta = d, R = R)
    r = zeros(length(Tb.tm) + npen(s, cfg)); resid!(r, zall, Tb, cfg)
    println("gap $gap delta $d R $R: max penalty row = ", maximum(abs, r[length(Tb.tm)+1:end]))
end
