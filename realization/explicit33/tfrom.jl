# tfrom.jl: tight first part (fpt.jl equations, linear part) started from the points of a loose search (one more free stage of order K-1, whose parameters are dropped)
# julia tfrom.jl loose.jsonl first_line last_line seconds out.jsonl q K ords_tight nT prof vv np
include("fp6.jl")
function main()
    lines = readlines(ARGS[1]); l1, l2 = parse.(Int, ARGS[2:3]); lim = parse(Float64, ARGS[4]); out = ARGS[5]
    q, K = parse.(Int, ARGS[6:7]); ords = parse.(Int, split(ARGS[8], ",")); nT = parse(Int, ARGS[9]); vv, np = parse.(Int, ARGS[11:12]); BLAS.set_num_threads(1)
    p = FP(Float64, q, K, ords, nT, ARGS[10], vv, np); nf = p.nf; lin(v) = eqs(p, v; quad=false); t0 = time(); nz = 0; ng = 0; best = Inf
    println("tight: unknowns $(nun(p)), nf $nf"); flush(stdout)
    for li in l1:min(l2, length(lines))
        time()-t0 > lim && break
        v0 = parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", lines[li])[1], ",")); nfl = length(v0) - 2nT; z0 = vcat(v0[1:nf], v0[nfl+1:end])
        z, r = lm(lin, z0; it=300, pat=20); best = min(best, r); r < 1e-10 || continue; nz += 1
        D = eqs(p, z; detail=true); nodes = [val(a[2]) for a in D.info]; DN = mindist([0; 1; nodes]); DM = mindist([0; 1; D.x]); sv = svdvals(ForwardDiff.jacobian(lin, z)); rk = count(sv .> 1e-8*sv[1]); g = DN > 1e-4 && DM > 1e-3 && maximum(abs, z) < 30; ng += g
        @printf("line %d r %.0e marks %.1e nodes %.1e rank %d %s x %s y %s\n", li, r, DM, DN, rk, g ? "GOOD" : "-", round.(D.x, digits=4), round.(nodes, digits=4)); flush(stdout)
        g && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":0,\"prof\":\"$(basename(ARGS[10]))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(z)),\"last\":$(lastmark(p, D))}"); end
    end
    @printf("end: zeros %d, good %d, best %.1e, %.0f s\n", nz, ng, best, time()-t0)
end
main()
