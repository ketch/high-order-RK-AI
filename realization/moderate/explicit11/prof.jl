include("redr.jl"); include("dd.jl"); using Profile
wd = ARGS[1]; K = parse(Int, ARGS[2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; P = RK(Float64, 5, wd, K, mk); Q = RK(DD, 5, wd, K, DD.(mk)); rng = MersenneTwister(3); v = start(P, rng); f = QF(P, length(eqs(P, v))); g = ddres(z -> eqs(Q, z)); jaco(f, v); g(v); M = jaco(f, v); svd(M)
@time for _ in 1:200; jaco(f, v); end
@time for _ in 1:200; g(v); end
@time for _ in 1:200; svd(M); end
D = ForwardDiff.Dual{JTag,Float64,10}; ic, il, it = parts(P); mkd(w) = [D(x, ForwardDiff.Partials(ntuple(j -> Float64(j == i), 10))) for (i, x) in enumerate(w)]; C0 = chain(P, v[ic]); Z0 = lower(P, v[il]); C = chain(P, mkd(v[ic])); Z = lower(P, mkd(v[il])); T3 = mkd(v[it]); topst(P, C0, Z0, T3); topst(P, C, Z0, T3); topst(P, C0, Z, T3)
println("chain, lower, top with chain duals, with lower duals, top only"); for h in (() -> chain(P, mkd(v[ic])), () -> lower(P, mkd(v[il])), () -> topst(P, C, Z0, T3), () -> topst(P, C0, Z, T3), () -> topst(P, C0, Z0, T3)); h(); @time for _ in 1:200; h(); end; end
Profile.clear(); @profile for _ in 1:1500; jaco(f, v); end; Profile.print(format=:flat, sortedby=:count, mincount=150, noisefloor=2.0)
