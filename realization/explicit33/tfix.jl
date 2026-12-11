# tfix.jl: first parts (fp6.jl equations, linear part only) with the marks x_1..x_nT FIXED.
# julia tfix.jl q K ords nT prof vv np seed seconds out.jsonl x1,..,xnT
# Random starts for the free-stage parameters and the nodes y_k; LM (game.jl) on the linear equations. For each zero: rank of the Jacobian, distances of nodes.
include("fp6.jl")
function main()
    q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); vv, np, sd = parse.(Int, ARGS[6:8]); lim = parse(Float64, ARGS[9]); out = ARGS[10]; X = parse.(Float64, split(ARGS[11], ","))
    @assert length(X) == nT; BLAS.set_num_threads(1); rng = MersenneTwister(sd); p = FP(Float64, q, K, ords, nT, ARGS[5], vv, np); nf = p.nf
    full(z) = vcat(z[1:nf], X, z[nf+1:end]); lin(z) = eqs(p, full(z); quad=false)
    println("q $q K $K ords $ords nT $nT marks $X: unknowns $(nf+nT) (marks fixed), equations $(length(lin(vcat(start(p, rng)[1:nf], start(p, rng)[nf+nT+1:end]))))"); flush(stdout)
    t0 = time(); t = 0; nz = 0; ng = 0; best = Inf; tp = t0
    while time()-t0 < lim
        t += 1; s = start(p, rng); z0 = vcat(s[1:nf], s[nf+nT+1:end]); z, r = lm(lin, z0; it=200, pat=15); best = min(best, r)
        if time()-tp > 60; tp = time(); @printf("%d starts, zeros %d, good %d, best %.1e, %.0f s\n", t, nz, ng, best, time()-t0); flush(stdout); end
        r < 1e-10 || continue; nz += 1
        v = full(z); D = eqs(p, v; detail=true); nodes = [val(a[2]) for a in D.info]; DN = mindist([0; 1; nodes]); sv = svdvals(ForwardDiff.jacobian(lin, z)); rk = count(sv .> 1e-8*sv[1])
        svx = svdvals(ForwardDiff.jacobian(w -> eqs(p, w; quad=false), v)); rkx = count(svx .> 1e-8*svx[1]); z2 = lastmark(p, D)
        g = DN > 1e-4 && maximum(abs, z) < 30; ng += g
        @printf("t %d r %.0e nodes %.1e rank %d (with marks %d) sv %.1e..%.1e next %.1e %s last %s y %s\n", t, r, DN, rk, rkx, sv[1], sv[rk], rk < length(sv) ? sv[rk+1] : 0.0, g ? "GOOD" : "-", round.(z2, digits=4), round.(nodes, digits=4)); flush(stdout)
        g && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":0,\"prof\":\"$(basename(ARGS[5]))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(v)),\"last\":$(z2)}"); end
    end
    @printf("end: %d starts, zeros %d, good %d, best %.1e\n", t, nz, ng, best)
end
main()
