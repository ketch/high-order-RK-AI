# julia find2.jl q e K I nm ords(comma) nstarts seed out.jsonl [seconds]: second parts. nm marks other than 0, all free
include("game.jl")
q, e, K, I, nm = parse.(Int, ARGS[1:5]); ords = parse.(Int, split(ARGS[6], ",")); ns, sd = parse.(Int, ARGS[7:8]); out = ARGS[9]; lim = length(ARGS) > 9 ? parse(Float64, ARGS[10]) : 600.0
const IT = parse(Int, get(ENV, "IT", "150")); const PAT = parse(Int, get(ENV, "PAT", "12")); const FIX = parse(Int, get(ENV, "FIX", "2"))
@assert nm+1+I == K+2
BLAS.set_num_threads(1); c = Ctx(Float64, e+3); U0 = seedU(c, q, e); nf, u = nfree(length.(U0), ords); n = 1+nm+I+nf; w = u[e+1]
f(v) = second(c, U0, ords, e, nm, I, v); rng = MersenneTwister(sd)
@printf("q %d e %d K %d order %d, u %s, stages before the chain %d + seed, w %d, unknowns %d, equations %d\n", q, e, K, K+e+3, length.(U0), length(ords), w, n, w+w*(w+1)÷2); flush(stdout)
t0 = time(); best = Float64[]; ok = 0
for t in 1:ns
    time()-t0 > lim && break
    v = vcat(.3+.7rand(rng), sort(.1 .+ .95rand(rng, nm)), -.1 .+ 1.7rand(rng, I), randn(rng, nf)); i = 1+nm+I; uu = length.(U0)
    for H in ords; v[i+1] = -.3+1.8rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
    if FIX == 0; v, r = lm(f, v; it=IT, pat=PAT)
    else; nfx = FIX == 1 ? 1 : 1+nm; a = v[1:nfx]; z, r = lm(y -> f(vcat(a, y)), v[nfx+1:end]; it=IT, pat=PAT); v = vcat(a, z); end      # d (and the marks) fixed
    push!(best, r)
    if 1e-11 <= r < 1e-7 && length(ARGS) > 10
        _, d, m, x, info, _, left = second(c, U0, ords, e, nm, I, v; detail=true)
        @printf("   slow r %.0e d %.4f marks %s chain %s s %s\n", r, d, round.(m, digits=4), round.(x, digits=4), round.([a[2] for a in info], digits=4))
    end
    if r < 1e-11
        _, d, m, x, info, _, left = second(c, U0, ords, e, nm, I, v; detail=true); s = [a[2] for a in info]; b1 = abs(s[end]-x[1]) < 1e-8
        if b1; v, r = lm(y -> second(c, U0, ords, e, nm, I, y; br=1), v; it=300, pat=30, la=1e-4); _, d, m, x, info, _, left = second(c, U0, ords, e, nm, I, v; detail=true); s = [a[2] for a in info]; s1 = s[1:end-1]; else s1 = s; end
        D = r < 1e-11 ? mindist([0.0; 1.0; x; s1]) : 0.0; Dm = mindist([0.0; m]); sv = svdvals(ForwardDiff.jacobian(f, v))
        good = D > 1e-3 && Dm > 1e-2 && .05 < abs(d) < 3; global ok += good
        @printf("t %d r %.0e dist %.1e marks %.1e sv %.0e %.0e %s d %.4f marks %s chain %s s %s left %d\n", t, r, D, Dm, sv[end], sv[1], (good ? "GOOD" : "-")*(b1 ? " branch1" : ""), d, round.(m, digits=4), round.(x, digits=4), round.(s, digits=4), left); flush(stdout)
        good && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$I,\"nm\":$nm,\"ords\":$ords,\"v\":$(collect(v)),\"dist\":$D,\"br\":$(Int(b1))}"); end
    end
    t % 100 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:8]], " "), time()-t0); flush(stdout))
end
@printf("end: %d starts, good %d, %.0f s\n", length(best), ok, time()-t0)
