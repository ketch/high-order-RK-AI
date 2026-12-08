# julia dg.jl WORD K marksfile seed n j: where the iteration for the group j stops (after the groups 1..j-1 were solved together): residuals, gradient, singular values, sizes
include("redq.jl"); include("dd.jl"); wd = ARGS[1]; K = parse(Int, ARGS[2]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; rng = MersenneTwister(parse(Int, ARGS[4])); nn = parse(Int, ARGS[5]); jg = parse(Int, ARGS[6]); BLAS.set_num_threads(1)
P = RK(Float64, 5, wd, K, MK); Q = RK(DD, 5, wd, K, DD.(MK)); G = groups(P); s1(a) = join([@sprintf("%.0e", x) for x in a], " "); g(n) = ddres(z -> eqs(Q, z)[1:n]); k = 0
println(names(P))
while k < nn
    v = start(P, rng); if jg > 1; v, r = lmd(QF(P, G[jg-1]), g(G[jg-1]), v; it=200); r < 1e-9 || continue; end; global k += 1
    f = QF(get(ENV, "JDD", "0") == "1" ? Q : P, G[jg]); gg = g(G[jg]); r0 = norm(gg(v)); for p in (12, 60); v, r = lmd(f, gg, v; it=p == 12 ? 200 : 600, pat=p); w = max.(.2, abs.(v)); M = jaco(f, v)*Diagonal(w); S = svdvals(M); rr = gg(v); D = eqs(P, v; detail=true)
        @printf("%d pat %d: r %.1e -> %.1e, |J'r|/(|J||r|) %.0e, newton %.0e; r %s; sv %s; sizes %s; max|v| %.1f\n   v %s\n", k, p, r0, r, norm(M'*rr)/S[1]/norm(rr), norm(M \ rr), s1(rr), s1(S), s1(D.sizes), maximum(abs, v), join([@sprintf("%.3f", x) for x in v], " ")); end
end
