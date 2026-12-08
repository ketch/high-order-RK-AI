# julia k10q.jl A|B profile nstarts seed out.jsonl seconds: the equations of k10.jl (K = 10) and r_i t^2 = 0, i = 1..3
include("k10.jl")
br = ARGS[1][1]; P = readprof(Float64, ARGS[2]); ns, sd = parse.(Int, ARGS[3:4]); out = ARGS[5]; lim = parse(Float64, ARGS[6]); K = 10; BLAS.set_num_threads(1)
c = Ctx(Float64, K+3); U0 = seedU(c, K+2, K); q = U0[K-2][1]; np = br == 'A' ? 4 : 3; rng = MersenneTwister(sd); f(v) = eqs(c, q, br, K, v); F(v) = [f(v); 3 .* quad(c, q, br, K, P, v)]; t0 = time(); ok = 0; lin = 0; best = Float64[]
for t in 1:ns
    time()-t0 > lim && break
    v = vcat(-.2 .+ 1.4rand(rng, np), .05 .+ .9rand(rng, 3), -.2 .+ 1.4rand(rng, 2), randn(rng, 6)); v, r = lm(f, v; it=200); r < 1e-10 || continue
    x = v[np+1:np+3]; (mindist([0; 1; x]) < 1e-3 || maximum(abs, v) > 30) && continue
    global lin += 1; if lin == 1; a, d = quad(c, q, br, K, P, v; detail=true); println("quadratic sums ", a); foreach(println, d); end
    v, r = lm(F, v; it=300, pat=20, la=1e-3); push!(best, r); r < 1e-10 || continue
    _, p, x, y, T, u = eqs(c, q, br, K, v; detail=true); D = mindist([0; 1; x]); nodes = br == 'A' ? [p[1:3]; y] : [p[1:2]; y]; Ds = min(mindist(nodes), minimum(abs(a-b) for a in [P.c; 1.0] for b in nodes)); z = fourth(c, K, K+2, x, T); a, d = quad(c, q, br, K, P, v; detail=true); good = D > 1e-3 && Ds > 1e-4 && !isempty(z[2]); global ok += good
    @printf("r %.0e marks %.1e nodes %.1e %s x %s lower %s y %s x4 %s size %.1f z %s\n", r, D, Ds, good ? "GOOD" : "-", round.(x, digits=5), round.(p, digits=4), round.(y, digits=4), (z[1], round.(z[2], digits=4)), maximum(abs, v), [@sprintf("%.0e", a[3]) for a in d]); flush(stdout)
    good && open(out, "a") do h; println(h, "{\"K\":$K,\"br\":\"$br\",\"prof\":\"$(basename(ARGS[2]))\",\"v\":$(collect(v)),\"x4\":$(z[2])}"); end
end
@printf("end: linear solutions %d, good %d, best %s, %.0f s\n", lin, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:min(end,8)]], " "), time()-t0)
