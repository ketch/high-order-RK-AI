# julia find1.jl q K ords w nstarts seed out.jsonl seconds: first parts with w marks besides 0 and 1
include("game.jl")
q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); w, ns, sd = parse.(Int, ARGS[4:6]); out = ARGS[7]; lim = parse(Float64, ARGS[8])
BLAS.set_num_threads(1); c = Ctx(Float64, K+3); U0 = seedU(c, q, K); nf, u = nfree(length.(U0), ords); @assert u[K+1] == w; n = w+nf; f(v) = first_part(c, U0, ords, K, w, v); rng = MersenneTwister(sd)
v = vcat(rand(rng, w), randn(rng, nf)); s = svdvals(ForwardDiff.jacobian(f, v)); @printf("q %d K %d u %s unknowns %d equations %d generic rank %d\n", q, K, length.(U0), n, w*(w+1)÷2, count(s .> 1e-9*s[1])); flush(stdout)
t0 = time(); best = Float64[]; ok = 0
for t in 1:ns
    time()-t0 > lim && break
    v = vcat(rand(rng, w), randn(rng, nf)); i = w; uu = length.(U0)
    for H in ords; v[i+1] = -.3+1.6rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
    v, r = lm(f, v); push!(best, r)
    if r < 1e-10
        _, x, info, left = first_part(c, U0, ords, K, w, v; detail=true); s = [a[2] for a in info]; D = mindist([0.0; 1.0; x]); Ds = mindist([0.0; 1.0; s]); sv = svdvals(ForwardDiff.jacobian(f, v)); good = D > 1e-3; global ok += good
        @printf("t %d r %.0e marks %.1e nodes %.1e rank %d %s x %s s %s size %.1f\n", t, r, D, Ds, count(sv .> 1e-9*sv[1]), good ? "GOOD" : "-", round.(x, digits=5), round.(s, digits=5), maximum(abs, v)); flush(stdout)
        good && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"w\":$w,\"ords\":$ords,\"v\":$(collect(v)),\"dist\":$D,\"nodes\":$Ds}"); end
    end
    t % 500 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:8]], " "), time()-t0); flush(stdout))
end
@printf("end: %d starts, good %d, %.0f s\n", length(best), ok, time()-t0)
