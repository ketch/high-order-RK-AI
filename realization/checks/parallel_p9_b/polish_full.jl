# Checker B: BigFloat Gauss-Newton polish of a full-tableau point from search.py (same formulation: stage 0 on level 0,
# stages 2k-1, 2k on level k = 1..L; unknowns a_ij for level(j) < level(i), then b; conditions b W 1 = tau for the empty
# word and the words W = W'C, |W'| <= p-2). Quadratic convergence to ~2^(-0.9*bits) at bounded coefficients and
# separated real nodes = a regular real solution (numerical evidence). Writes the tableau as "a i j value"/"b i value".
# Usage: julia polish_full.jl p L file bits iters
using LinearAlgebra, ForwardDiff, Printf
p = parse(Int, ARGS[1]); L = parse(Int, ARGS[2]); file = ARGS[3]; bits = parse(Int, ARGS[4]); iters = parse(Int, ARGS[5])
setprecision(BigFloat, bits)
lev = vcat([0], [k for k in 1:L for _ in 1:2]); s = length(lev)
apos = [(i, j) for i in 1:s for j in 1:s if lev[j] < lev[i]]; na = length(apos)
# words: (parent, letter, first letter applied); W applied to 1 = kap t^deg
words = [(0, 'e', 'e')]; kap = [big(1) // 1]; deg = [0]; len = [0]
for l in 1:p-1, k in findall(==(l - 1), len)
    for x in ('C', 'A')
        push!(words, (k, x, k == 1 ? x : words[k][3])); push!(len, l)
        push!(kap, x == 'C' ? kap[k] : kap[k] / (deg[k] + 1)); push!(deg, deg[k] + 1)
    end
end
keep = [k for k in eachindex(words) if words[k][3] != 'A']; @assert length(keep) == 2^(p - 1)
tau = [kap[k] / (deg[k] + 1) for k in eachindex(words)]
function unpack(x::AbstractVector{T}) where T
    A = zeros(T, s, s); for (q, (i, j)) in enumerate(apos); A[i, j] = x[q]; end
    A, x[na+1:na+s]
end
function resid(x::AbstractVector{T}) where T
    A, b = unpack(x); c = A * ones(T, s); X = Vector{Vector{T}}(undef, length(words)); X[1] = ones(T, s)
    for k in 2:length(words)
        par, ltr, _ = words[k]; X[k] = ltr == 'C' ? c .* X[par] : A * X[par]
    end
    [dot(b, X[k]) / T(tau[k]) - 1 for k in keep]
end
x = parse.(BigFloat, filter(l -> !startswith(l, "#") && !isempty(strip(l)), readlines(file)))
@assert length(x) == na + s
r = resid(x); res = maximum(abs, r); @printf("%s: %d unknowns, %d conditions; start residual %.3e\n", file, na + s, length(r), Float64(res))
x0 = copy(x)
for it in 1:iters
    global x, r, res
    res < BigFloat(2)^(-0.9 * bits) && break
    J = ForwardDiff.jacobian(resid, x); G = J' * J; mu = BigFloat(10)^-30 * maximum(abs, diag(G))
    dx = cholesky(Symmetric(G + mu * I)) \ (J' * r); xn = x - dx; rn = resid(xn)
    @printf("  it %2d  res %.3e -> %.3e  |dx| %.2e\n", it, Float64(res), Float64(maximum(abs, rn)), Float64(norm(dx)))
    maximum(abs, rn) >= res && (println("  no decrease; stop"); break)
    x = xn; r = rn; res = maximum(abs, r)
end
A, b = unpack(x); c = A * ones(BigFloat, s)
sv = svdvals(Float64.(ForwardDiff.jacobian(resid, x)))
@printf("final residual %.3e, moved %.3e, max|coef| %.4g, Jacobian rank %d of %d\n", Float64(res), Float64(norm(x - x0)),
        Float64(maximum(abs, x)), count(>(1e-10 * sv[1]), sv), na + s)
for k in 1:L
    @printf("  level %d nodes %+.6f %+.6f  gap %.3e\n", k, Float64(c[2k]), Float64(c[2k+1]), Float64(abs(c[2k] - c[2k+1])))
end
# all caterpillar words of length <= p-1 in the original form b W 1 (includes words ending in A: checks A1 = c use)
open(file * ".tab", "w") do io
    println(io, "# checker B, parallel_p9_b: p=$p, depth $(L+1), 2 stages per level; polished at $bits bits; max rel. residual ",
            @sprintf("%.3e", Float64(res)))
    for (q, (i, j)) in enumerate(apos); println(io, "a $i $j ", string(x[q])); end
    for i in 1:s; println(io, "b $i ", string(b[i])); end
end
