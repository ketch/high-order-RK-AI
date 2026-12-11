# rank16.jl (checker B, realization/explicit33): Jacobian of the 41 first-part equations of fpt.jl/fp6.jl (K = 16, tight top
# level, seed s39_p18) at the high-precision zero refined from line 1 of pf16.all.jsonl (the point of k16T1).
# The equations are evaluated with the author's fp6.jl/game.jl (copied unchanged; md5 in the log); the refinement and the
# Jacobian are my own code: chord-Newton steps with a truncated pseudo-inverse of the double-precision Jacobian, residuals in
# BigFloat; then the Jacobian in BigFloat by ForwardDiff at the refined point, written to a text file for an SVD in mpmath.
# julia rank16.jl IN.jsonl LINE OUT.txt
include("fp6.jl")
setprecision(BigFloat, 600); const BF = BigFloat
l = readlines(ARGS[1])[parse(Int, ARGS[2])]
num(k) = parse(Int, match(Regex("\"$k\":(-?\\d+)"), l)[1]); arr(k, T) = parse.(T, split(match(Regex("\"$k\":\\[([^\\]]*)\\]"), l)[1], ","))
q, K, nT, vv, np = num.(["q", "K", "nT", "vv", "np"]); ords = arr("ords", Int); v0 = arr("v", Float64)
prof = "data/" * String(match(r"\"prof\":\"([^\"]*)\"", l)[1])
p = FP(Float64, q, K, ords, nT, prof, vv, np); P = FP(BF, q, K, ords, nT, prof, vv, np)
println("parameters of the free stages (fpar): ", fpar(p), " sum ", sum(fpar(p)), "; dims of U before the T stages (p.left): ", p.left, "; unknowns nf + 2nT = ", nun(p))
r0 = eqs(p, v0); @printf("unknowns %d, equations %d, residual at the stored double-precision point %.2e\n", length(v0), length(r0), maximum(abs, r0))
M0 = ForwardDiff.jacobian(z -> eqs(p, z), v0); s0 = svdvals(M0)
println("singular values of the double-precision Jacobian at the stored point: ", join([@sprintf("%.2e", x) for x in s0], " "))
# every equation is divided by the norm of its row of the Jacobian at the stored point (the author's scaling in fp6hpz.jl;
# it does not change ranks); the rank of the chord step is chosen at the largest gap of the singular values (first run: a fixed
# relative cut of 1e-6 on the unscaled Jacobian took rank 9 and the iteration stalled at 2e-12)
const SC = [max(norm(x), 1e-300) for x in eachrow(M0)]
es(Q, z) = eqs(Q, z) ./ SC
Ms = M0 ./ SC; ss = svdvals(Ms)
println("singular values of the row-scaled double-precision Jacobian: ", join([@sprintf("%.2e", x) for x in ss], " "))
gapk(S) = argmax([S[i] > 1e-14 * S[1] ? S[i] / max(S[i+1], 1e-300) : 0.0 for i in 1:length(S)-1])
v = BF.(v0)
for it in 1:200
    global v
    r = es(P, v); m = maximum(abs, r)
    (it % 5 == 1 || m < BF(10)^-150) && @printf("it %d residual %.2e\n", it, Float64(m))
    m < BF(10)^-150 && break
    Md = ForwardDiff.jacobian(z -> es(p, z), Float64.(v)); F = svd(Md); k = gapk(F.S)
    it == 1 && println("rank used in the pseudo-inverse: ", k)
    step = F.V[:, 1:k] * (Diagonal(1 ./ F.S[1:k]) * (F.U[:, 1:k]' * Float64.(r ./ m)))
    v = v .- m .* BF.(step)
    it == 200 && error("no convergence")
end
r = eqs(P, v); @printf("final residual (unscaled equations) %.2e\n", Float64(maximum(abs, r)))
D = eqs(P, v; detail=true)
println("marks x_1..x_6 at the refined point: ", join([@sprintf("%.16f", Float64(x)) for x in D.x], " "))
println("nodes of the 21 new stages: ", join([@sprintf("%.10f", Float64(a[2])) for a in D.info], " "))
println("largest change of the unknowns from the stored double-precision point: ", @sprintf("%.2e", Float64(maximum(abs, v .- BF.(v0)))))
JB = ForwardDiff.jacobian(z -> eqs(P, z), v)
open(ARGS[3], "w") do h
    println(h, size(JB, 1), " ", size(JB, 2))
    for i in 1:size(JB, 1); println(h, join([string(x) for x in JB[i, :]], " ")); end
end
println("Jacobian written: ", size(JB))
