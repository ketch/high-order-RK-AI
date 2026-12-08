# Two-step version of j8.jl: (1) zeros of the second part with five chain nodes and free marks, (2) the joint system from the first parts of a pool whose marks are closest to them.
#   MODE=2 julia j8s.jl seed seconds out.jsonl [opening 0..6]
include("j8.jl")
function mains()
    sd = parse(Int, ARGS[1]); lim = parse(Float64, ARGS[2]); out = ARGS[3]; opn = length(ARGS) > 3 ? parse(Int, ARGS[4]) : 5; BLAS.set_num_threads(1); rng = MersenneTwister(sd); t0 = time(); OD = [opdata(Float64, i) for i in 1:length(OP)]; pool = Vector{Float64}[]; n1 = n2 = n3 = z2 = ok = 0; nxt = 60.0; best = fill(Inf, 6); cnt = Dict{String,Int}(); add(s) = (cnt[s] = get(cnt, s, 0)+1)
    rep() = (@printf("first %d/%d, second %d/%d, joint %d, good %d, %s, best %s, %.0f s\n", length(pool), n1, z2, n2, n3, ok, join(["$k $(cnt[k])" for k in sort(collect(keys(cnt)))], ", "), join([@sprintf("%.0e", b) for b in sort(best)], " "), time()-t0); flush(stdout))
    while time()-t0 < lim
        time()-t0 > nxt && (rep(); nxt += max(60.0, lim/30))
        if time()-t0 < .12lim
            n1 += 1; p, r = lm(p -> fpart(p, Float64), [rand(rng); pi*rand(rng); .02 .+ .96rand(rng, 3); randn(rng, 3) .* .3]; it=200, pat=12); r < 1e-10 || continue; y = nodes1(fpart(p, Float64; detail=true)); (mindist([0; 1; p[3:5]]) > .02 && maximum(abs, [p; y...]) < 8 && mindist([0.0; 1; p[1]; y[1]; y[2]]) > 1e-3) && push!(pool, p); continue
        end
        o = opn == 0 ? rand(rng, 1:length(OP)) : opn; O = OD[o]; a = .3+1.0rand(rng); ms = a .* rand(rng, 3); mindist([0; a; ms]) < .04 && continue; n2 += 1; G2(v) = eqn(v, 9, Float64[], O); v, r = lm(G2, [.3+1.2rand(rng); tan(1.4*(2rand(rng)-1)); a; ms; -.2 .+ 1.4rand(rng, 5)]; it=200, pat=12); r < 1e-9 || continue
        E = eqn(v, 9, Float64[], O; detail=true); (chainrank(E)[4] > 1e-6 && .1 < abs(E.d) < 4 && maximum(abs, E.x) < 3 && mindist([0; E.a; E.m]) > 1e-2 && maximum(abs, E.m ./ E.a) < 2.5) || continue; z2 += 1; x = E.m ./ E.a
        L = [(norm(p[3:5]-x[q]), i, q) for (i, p) in enumerate(pool) for q in perms(3)]; sort!(L, by=first); z2 <= 20 && (@printf("second part: marks %s closest first part %.3f\n", round.(x, digits=3), L[1][1]); flush(stdout))
        for (dd, i, q) in L[1:min(end, 12)]
            n3 += 1; p = pool[i]; G(v) = joint(v, O, Float64); w, r = lm(G, [p; v[1:3]; v[7:end]]; it=250, pat=15); r < maximum(best) && (best[argmax(best)] = r); if !(r < 1e-9); add("no zero"); continue; end
            p, u = split8(w); x1 = p[3:5]; y = nodes1(fpart(p, Float64; detail=true)); E = eqn([u[1:3]; u[3] .* x1; u[4:end]], 9, Float64[], O; detail=true); sv = svdvals(ForwardDiff.jacobian(G, w)); M = [0.0; E.a; E.m]; rf = [1.0; 1 .- M[2:end]]; N = [0.0; E.x; E.X; E.y1; E.y2; E.y4]; cr = chainrank(E)
            s = mindist([0; 1; x1]) < .01 ? "marks" : mindist([0.0; 1; p[1]; y[1]; y[2]]) < 1e-4 ? "first part nodes" : maximum(abs, [x1; p[1]; y...]) > 6 ? "first part far" : maximum(abs, E.x) > 3 ? "chain far" : !(.1 < abs(E.d) < 4) ? "d" : !(sv[14] > 1e-9*sv[1]) ? "singular" : min(mindist([0.0; E.x]), minimum(abs(x-m) for x in E.x for m in rf)) < 1e-3 ? "nodes equal" : mindist(N) < 1e-4 ? "stage nodes equal" : maximum(abs, N) > 8 ? "stage far" : cr[4] < 1e-7 ? "chain rank" : "good"
            add(s); good = s == "good"; ok += good; (good || cnt[s] <= 3) && (@printf("%s op %d r %.0e marks %s s %.3f H %.3f %.3f d %.4f a %.4f x %s X %.4f y %.4f %.4f %.4f sv14 %.0e chain rank %.0e\n", uppercase(s), o, r, round.(x1, digits=4), p[1], y[1], y[2], E.d, E.a, round.(E.x, digits=4), E.X, E.y1, E.y2, E.y4, sv[14], cr[4]); flush(stdout))
            good && (open(h -> println(h, "{\"op\":$o,\"v\":[$(join(w, ","))]}"), out, "a"); break)
        end
    end
    print("end: "); rep()
end
mains()
