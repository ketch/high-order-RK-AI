# RED=redr2 FORM=fit julia tflow.jl pool.jsonl WORD op K marks level level2 tries [maxsteps]: test of flow.jl from points of a pool
include(get(ENV, "RED", "redr2")*".jl"); include("dd.jl"); include("flow.jl")
wd = ARGS[2]; op = parse(Int, ARGS[3]); K = parse(Int, ARGS[4]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[5]) if startswith(l, "$K ")][1]; lev = parse(Int, ARGS[6]); l2 = parse(Int, ARGS[7]); nt = parse(Int, ARGS[8]); nst = length(ARGS) > 8 ? parse(Int, ARGS[9]) : 2000; P = RK(Float64, op, wd, K, mk); Q = RK(DD, op, wd, K, DD.(mk)); G = groups(P); GI = groups(P; ind=true); r2(x) = round.(Float64.(x), sigdigits=2); rng = MersenneTwister(5); BLAS.set_num_threads(1)
L = [parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")) for l in readlines(ARGS[1]) if occursin("\"j\":$lev,", l)]; ne(n) = (QF(P, n), ddres(z -> eqs(Q, z; nmax=n)[1:n])); f0, g0 = ne(G[lev]); f1, g1 = ne(G[l2]); println(length(L), " points"); nok = 0; T0 = time()
for t in 1:nt
    global nok; v = rand(rng, L); v, r = lmd(f0, g0, v; it=30, tol=1e-12); r > 1e-9 && continue
    for _ in 1:4; w = max.(.2, abs.(v)); V = svd(jaco(f0, v)*Diagonal(w); full=true).V[:, GI[lev]+1:end]; s = V*randn(rng, size(V, 2)); z, r = lmd(f0, g0, v .+ .3rand(rng) .* w .* s ./ maximum(abs, s); it=30, pat=5, la=1e-4, tol=1e-12); r < 1e-10 && (v = z); end
    FTR[] = t <= 2; n0 = norm(g1(v)[G[lev]+1:end]); t1 = time(); z, r, k, why = flow(f1, g1, v, G[lev], GI[lev], G[l2]; nst=nst); t2 = time(); z2, rr = why == :near ? lmd(f1, g1, z; it=100, pat=20, la=1e-6, tol=1e-12) : (z, r); ok = rr < 1e-10; nok += ok
    D = eqs(Q, DD.(z2); detail=true); println("try $t: start ", r2(n0), " flow ", r2(r), " steps $k $why; after lmd ", r2(rr), ok ? " SOLVED" : "", " max ", r2(maximum(abs, z2)), " sizes ", r2(D.sizes), " d ", r2(z2[1]), "; ", r2(t2-t1), " s; solved $nok of $t in ", r2(time()-T0), " s"); flush(stdout)
end
