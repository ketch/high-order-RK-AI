# tree_first_b.jl -- checker B's tree test of a first part (dense order K+1, marks of order K+1).
#   julia tree_first_b.jl TABFILE [BITS=384] [SEED=1] [NTEST=K+1]
# TABFILE: written by dump_first.py (lines a i j v; c i v; m stage x; B d j v; K k).
# For all rooted trees t with |t| <= K+1 (enumerated by rkb.jl gentrees):
#  (1) the author's dense-output rows B_d: B_d . g(t) = [d = |t|-1] |t| / gamma(t), i.e. b(th) = sum_d th^(d+1)/(d+1) B_d
#      satisfies b(th) . g(t) = th^|t| / gamma(t) for all th;
#  (2) my own dense output: beta_k (k = 1..K+1) solved by least squares from random combinations of the tree rows,
#      then checked on every tree: beta_k . g(t) = [|t| = k] / gamma(t);
#  (3) the marks: Phi_s(t) = x^|t| / gamma(t) for every mark stage s with node x;
#  (4) the valuation of the stage error of every stage (first order with |delta| > 1e-40).
# Control: 400 random trees of order K+2 at the marks (the errors should not vanish).
include(joinpath(@__DIR__, "rkb.jl"))
fn = ARGS[1]; bits = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 384; seed = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 1
setprecision(BigFloat, bits); rng = MersenneTwister(seed); t0 = time()
K = 0; ent = Tuple{Int,Int,BigFloat}[]; cl = Dict{Int,BigFloat}(); marks = Tuple{Int,BigFloat}[]; Bent = Tuple{Int,Int,BigFloat}[]
for l in eachline(fn)
    w = split(l); (isempty(w) || w[1] == "#") && continue
    if w[1] == "K"; global K = parse(Int, w[2])
    elseif w[1] == "a"; push!(ent, (parse(Int, w[2]), parse(Int, w[3]), parse(BigFloat, w[4])))
    elseif w[1] == "c"; cl[parse(Int, w[2])] = parse(BigFloat, w[3])
    elseif w[1] == "m"; push!(marks, (parse(Int, w[2]), parse(BigFloat, w[3])))
    elseif w[1] == "B"; push!(Bent, (parse(Int, w[2]), parse(Int, w[3]), parse(BigFloat, w[4])))
    end
end
n = length(cl); N = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : K + 1   # ARGS[4]: lower test order, for quick tests only
A = [BigFloat(0) for i in 1:n, j in 1:n]
for (i, j, v) in ent; @assert j < i; A[i, j] = v; end
Bm = [BigFloat(0) for d in 0:K, j in 1:n]
for (d, j, v) in Bent; Bm[d+1, j] = v; end
c = A * [BigFloat(1) for _ in 1:n]
@printf("%s: K = %d, stages %d, nonzero a %d, max|a| %.3e; max |c(file) - row sums| = %.1e\n", fn, K, n, length(ent),
        Float64(maximum(abs, A)), Float64(maximum(abs(cl[i] - c[i]) for i in 1:n)))
for (s, x) in marks
    @printf("  mark stage %d: x = %s, |c_s - x| = %.1e\n", s, string(Float64(x)), Float64(abs(c[s] - x)))
end
xs = sort([Float64(x) for (_, x) in marks]); @printf("  smallest distance between mark nodes %.3e\n", minimum(diff(xs)))

kids, ord, byord = gentrees(N)
for k in 1:N; @assert length(byord[k]) == A000081[k]; end
ntr = length(kids); println("  trees through order $N: $ntr")
rows = sparserows(A)
Phi = Vector{Vector{BigFloat}}(undef, ntr); gam = Vector{Int128}(undef, ntr)
vst = fill(99, n); werrB = BigFloat(0); werrM = BigFloat(0); worstB = (0, 0); worstM = (0, 0)
Racc = n + 10                                  # random combinations per order for my own dense output
G = [[BigFloat(0) for _ in 1:n] for k in 1:N, s in 1:Racc]; rhs = [BigFloat(0) for k in 1:N, s in 1:Racc]
for k in 1:N
    ck = c .^ k
    for t in byord[k]
        g = [BigFloat(1) for _ in 1:n]; ga = Int128(k)
        for ch in kids[t]; g .*= Phi[ch]; ga *= gam[ch]; end
        ph = amul(rows, g); gam[t] = ga
        k < N && (Phi[t] = ph)
        for s in 1:n
            if vst[s] == 99 && abs(ph[s] - ck[s] / BigFloat(ga)) > BigFloat(10)^(-40)
                vst[s] = k
            end
        end
        for (s, x) in marks
            e = abs(ph[s] - x^k / BigFloat(ga))
            if e > werrM; global werrM = e; global worstM = (t, s); end
        end
        Bg = Bm * g
        for d in 0:K
            e = abs(Bg[d+1] - (d == k - 1 ? BigFloat(k) / BigFloat(ga) : BigFloat(0)))
            if e > werrB; global werrB = e; global worstB = (t, d); end
        end
        if length(byord[k]) <= Racc                 # few trees: the rows themselves
            s = findfirst(==(t), byord[k]); G[k, s] .+= g; rhs[k, s] += 1 / BigFloat(ga)
        else                                        # sparse random combinations (3 per tree)
            for s in rand(rng, 1:Racc, 3)
                r = BigFloat(randn(rng)); G[k, s] .+= r .* g; rhs[k, s] += r / BigFloat(ga)
            end
        end
    end
    @printf("  order %2d done (%d trees), %.0f s; so far: author's dense rows %.2e, marks %.2e\n", k, length(byord[k]), time() - t0,
            Float64(werrB), Float64(werrM))
end
println("  valuations of the stage errors (99: none through order $N): ", vst)
@printf(" (1) author's dense output, all %d trees: max defect %.2e (tree %d of order %d, d = %d)\n", ntr, Float64(werrB), worstB[1], ord[worstB[1]], worstB[2])
@printf(" (3) marks, all %d trees: max defect %.2e (tree %d of order %d, stage %d)\n", ntr, Float64(werrM), worstM[1], ord[worstM[1]], worstM[2])

# (2) own dense output: least squares (Householder QR, BigFloat) on the compressed rows
M = Matrix{BigFloat}(undef, N * Racc, n)
for k in 1:N, s in 1:Racc; M[(k-1)*Racc+s, :] = G[k, s]; end
F = qr(M)
beta = Vector{Vector{BigFloat}}(undef, N); lsres = BigFloat(0)
for k in 1:N
    y = [BigFloat(0) for _ in 1:N*Racc]
    for s in 1:Racc; y[(k-1)*Racc+s] = rhs[k, s]; end
    beta[k] = F \ y
    global lsres = max(lsres, maximum(abs, M * beta[k] - y))
end
@printf("  own dense output: least-squares residual on the compressed rows %.2e, max|beta| %.3e\n", Float64(lsres), Float64(maximum(maximum(abs, x) for x in beta)))
werr2 = BigFloat(0)
for k in 1:N
    for t in byord[k]
        g = [BigFloat(1) for _ in 1:n]
        for ch in kids[t]; g .*= Phi[ch]; end
        for kk in 1:N
            e = abs(sum(beta[kk] .* g) - (kk == k ? 1 / BigFloat(gam[t]) : BigFloat(0)))
            global werr2 = max(werr2, e)
        end
    end
end
@printf(" (2) own dense output b(th) = sum_k th^k beta_k, all %d trees, all coefficients: max defect %.2e\n", ntr, Float64(werr2))

# control: random trees of order N+1 at the marks
wc = [BigFloat(0) for _ in marks]
for trial in 1:400
    rem = N; g = [BigFloat(1) for _ in 1:n]; ga = Int128(N + 1)
    while rem > 0
        o = rand(rng, 1:min(rem, N - 1)); t = rand(rng, byord[o]); g .*= Phi[t]; ga *= gam[t]; rem -= o
    end
    ph = amul(rows, g)
    for (i, (s, x)) in enumerate(marks); wc[i] = max(wc[i], abs(ph[s] - x^(N + 1) / BigFloat(ga))); end
end
println(" control, 400 random trees of order $(N+1): max stage error at the marks ", [@sprintf("%.1e", Float64(x)) for x in wc])
@printf(" done, %.0f s\n", time() - t0)
