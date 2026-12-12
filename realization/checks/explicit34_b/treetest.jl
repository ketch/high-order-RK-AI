# treetest.jl: own tree test (check B of the order-34 methods), independent of the project tools.
# julia treetest.jl FILE NSTAGES PMAX SEED NRAND OMIN [BITS]
#   FILE: tableau in the layout "a i j value" / "b i value" (1-based); comment lines start with '#'.
#   Tests, for every order n = 1..PMAX, the bush tree [tau^(n-1)] and the tall tree, and NRAND random rooted trees of each
#   order n = OMIN..PMAX (random parent choices; not a uniform distribution over trees).
#   For a tree t: Phi(t) = sum_j b_j g_j(t), g(tau) = 1, g([t1..tm]) = prod_i (A g(ti)) (entrywise); condition Phi(t) = 1/gamma(t).
#   Printed per order: largest relative error |gamma Phi - 1| and largest scaled defect |Phi - 1/gamma| / max(max_j |b_j g_j|, 1/gamma)
#   (the second measures the defect against the size of the terms that cancel).
# The decimals are read exactly into BigFloat with BITS bits (default 1024); rounding errors are far below the defects reported.
using Random, Printf
const FILE = ARGS[1]; const N = parse(Int, ARGS[2]); const PMAX = parse(Int, ARGS[3]); const SEED = parse(Int, ARGS[4])
const NRAND = parse(Int, ARGS[5]); const OMIN = parse(Int, ARGS[6]); setprecision(length(ARGS) > 6 ? parse(Int, ARGS[7]) : 1024)
const B = BigFloat
A = zeros(B, N, N); b = zeros(B, N); seen = Set{Tuple{Int,Int}}()
for l in eachline(FILE)
    w = split(l); (isempty(w) || startswith(w[1], "#")) && continue
    if w[1] == "a"
        i, j = parse(Int, w[2]), parse(Int, w[3]); @assert 1 <= j < i <= N "not strictly lower triangular: $i $j"
        @assert !((i, j) in seen) "duplicate entry $i $j"; push!(seen, (i, j)); A[i, j] = parse(B, w[4])
    elseif w[1] == "b"
        i = parse(Int, w[2]); @assert 1 <= i <= N; b[i] = parse(B, w[3])
    else
        error("unknown line: $l")
    end
end
c = [sum(A[i, :]) for i in 1:N]
# a tree is given by its parent array: par[1] = 0 (root), par[k] < k for k >= 2
function evaltree(par)
    n = length(par); ch = [Int[] for _ in 1:n]; for k in 2:n; push!(ch[par[k]], k); end
    sz = ones(Int, n); for k in n:-1:2; sz[par[k]] += sz[k]; end
    g = Vector{Vector{B}}(undef, n); gam = B(1)
    for k in n:-1:1
        v = ones(B, N); for q in ch[k]; v .*= A*g[q]; end
        g[k] = v; gam *= sz[k]
    end
    s = b .* g[1]; phi = sum(s); ex = 1/gam
    return abs(gam*phi - 1), abs(phi - ex)/max(maximum(abs, s), ex)
end
bush(n) = [0; ones(Int, n-1)]
tall(n) = collect(0:n-1)
function randtree(rng, n)
    # parent of vertex k: uniform in a random window [max(1, k-m), k-1]; m random per tree, so shapes range from tall to bushy
    m = rand(rng, 1:n); [k == 1 ? 0 : rand(rng, max(1, k-m):k-1) for k in 1:n]
end
rng = MersenneTwister(SEED)
@printf("file %s, %d stages, max|a| %.3e, max|b| %.3e, sum b - 1 = %.2e, precision %d bits\n", FILE, N, Float64(maximum(abs, A)), Float64(maximum(abs, b)), Float64(sum(b) - 1), precision(B))
@printf("%5s %12s %12s %12s %12s %6s %12s %12s\n", "order", "bush rel", "bush scaled", "tall rel", "tall scaled", "nrand", "rand rel", "rand scaled")
for n in 1:PMAX
    r1, s1 = evaltree(bush(n)); r2, s2 = evaltree(tall(n)); rr = B(0); rs = B(0); nr = 0
    if n >= OMIN
        for _ in 1:NRAND; r, s = evaltree(randtree(rng, n)); rr = max(rr, r); rs = max(rs, s); nr += 1; end
    end
    @printf("%5d %12.3e %12.3e %12.3e %12.3e %6d %12.3e %12.3e\n", n, Float64(r1), Float64(s1), Float64(r2), Float64(s2), nr, Float64(rr), Float64(rs)); flush(stdout)
end
