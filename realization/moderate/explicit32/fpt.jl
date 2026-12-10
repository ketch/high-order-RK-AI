# (rk_explicit32: also without quadratic conditions, empty Q)
# fpq.jl with the fast equations of fastfp.jl. FASTCHECK=1: compares the two versions and the times, then stops. Arguments and environment as for fpq.jl
include("fp6.jl")
include("fastfp.jl")
const FPAT = parse(Int, get(ENV, "FPAT", "6")); const FIT = parse(Int, get(ENV, "FIT", "40")); const FRO = parse(Int, get(ENV, "FRO", "3")); const LPAT = parse(Int, get(ENV, "LPAT", "12")); const LIT = parse(Int, get(ENV, "LIT", "150"))
function check()
    q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); vv, np = parse.(Int, ARGS[6:7]); rng = MersenneTwister(1); p = FP(Float64, q, K, ords, nT, ARGS[5], vv, np)
    for t in 1:4
        v = extend(p, start(p, rng)); v[nun(p)+1:end] .*= 1 .+ .3randn(rng, length(v)-nun(p)); a = eqs(p, v); b = eqfp(p, v); nl = length(eqs(p, v; quad=false)); n2(g) = z -> (r = g(z); [sum(abs2, r[1:nl]), sum(abs2, r[nl+1:end])]); G1 = ForwardDiff.jacobian(n2(z -> eqs(p, z)), v); G2 = ForwardDiff.jacobian(n2(z -> eqfp(p, z)), v)
        println("lengths $(length(a)) $(length(b)) linear $nl; norms of the linear part ", norm(a[1:nl]), " ", norm(b[1:nl]), "; quadratic part: largest difference ", maximum(abs, a[nl+1:end]-b[nl+1:end]), " of ", maximum(abs, a[nl+1:end]), "; gradients ", norm(G1-G2)/norm(G1)); flush(stdout)
    end
    v = extend(p, start(p, rng)); f1(z) = eqs(p, z); f2(z) = eqfp(p, z); ForwardDiff.jacobian(f1, v); ForwardDiff.jacobian(f2, v); println("J before ", @elapsed(for _ in 1:40; ForwardDiff.jacobian(f1, v); end)/40, " now ", @elapsed(for _ in 1:40; ForwardDiff.jacobian(f2, v); end)/40)
end
function fpq()
    q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); vv, np, sd = parse.(Int, ARGS[6:8]); out = ARGS[9]; lim = parse(Float64, ARGS[10]); R = length(ARGS) > 10 ? parse(Int, ARGS[11]) : 6; BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    p = FP(Float64, q, K, ords, nT, ARGS[5], vv, np); @assert NX == 0 && PURE == 1; lin(v) = eqfp(p, v; quad=false); F(v) = eqfp(p, v); nb = nun(p); H = [p.ords; fill(K, nT)]; nl = length(lin(start(p, rng))); fs = fpar(p); m = length(ords)
    ynode = [l <= m ? 1+sum(fs[1:l-1]) : p.nf+nT+(m+nT-l+1) for l in 1:m+nT]            # position of the node of stage l in v
    Q = [l for l in 1:m+nT if perrow(p, H[l]) > 0]; reach = zeros(Int, length(Q)+1); tries = zeros(Int, length(Q)); good = 0; nz = 0; t = 0; t0 = time(); nlin = 0; tp = t0
    println("q $q K $K ords $ords nT $nT: unknowns $nb, linear equations $nl, rows with quadratic conditions $(length(Q)), conditions $(sum(perrow(p, H[l])-length(p.pt) for l in Q; init=0))"); flush(stdout)
    while time()-t0 < lim && good < STOPN
        t += 1; if time()-tp > 60; tp = time(); println("$t starts, linear $nlin, rows solved (0, 1, ..) $reach, tries $tries, zeros $nz, good $good, $(round(Int, time()-t0)) s"); flush(stdout); end
        b = start(p, rng); if nl > 0; b, r = lm(lin, b; it=LIT, pat=LPAT); r < 1e-9 || continue; end; nlin += 1; v = safe(z -> extend(p, z), b); v === nothing && continue; v = Float64.(v); k = 0; done = 0; r = Inf
        for (a, l) in enumerate(Q)
            k += perrow(p, H[l]); ok = false
            for s in 1:R
                tries[a] += 1; u = copy(v); s > 1 && (u[ynode[l]] = -.2+1.4rand(rng)); if s > 1 || a > 1; w = safe(z -> extend(p, z[1:nb]), u); w === nothing && continue; u = [w[1:nb+(a-1)*length(p.pt)]; w[nb+(a-1)*length(p.pt)+1:end]]; end
                u, r = lmw(z -> F(z)[1:nl+k], u; rounds=FRO, it=FIT, pat=FPAT, la=1e-3, tol=1e-11, stop=.3); if r < 1e-9; v = u; ok = true; break; end
            end
            ok || break; done = a
        end
        reach[done+1] += 1; done == length(Q) || continue; if isempty(Q); r = 0.0; else; v, r = lmw(F, v; rounds=4, it=40, la=1e-6, tol=1e-13); end; nz += 1
        D = eqs(p, v; detail=true); z = lastmark(p, D); nodes = [val(a[2]) for a in D.info]; O = rows(p, D.info)[1]; zm = minimum(abs(o[3])/norm(o[5]) for o in O); DM = mindist([0; 1; D.x]); DN = min(mindist([0; 1; nodes]), minimum(abs(a-b) for a in p.pc for b in nodes)); sv = isempty(Q) ? [1.0] : svdvals(ForwardDiff.jacobian(F, v)); rk = count(sv .> 1e-10*sv[1])
        g = DM > 1e-3 && DN > 1e-5 && zm > 1e-9 && !isempty(z) && r < 1e-8; good += g; mr = maximum(norm(o[5])/abs(o[3]) for o in O)
        @printf("t %d r %.0e z %.0e marks %.1e nodes %.1e rank %d of %d %s x %s last %s y %s rows %.0e; %.0f s\n", t, r, zm, DM, DN, rk, size(sv, 1), g ? "GOOD" : "-", round.(D.x, digits=4), round.(z, digits=4), round.(nodes, digits=4), mr, time()-t0); flush(stdout)
        g && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":$NX,\"prof\":\"$(basename(ARGS[5]))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(v)),\"last\":$(z)}"); end
    end
    println("end: $t starts, linear $nlin, rows solved $reach, zeros $nz, good $good")
end
get(ENV, "FASTCHECK", "0") == "1" ? check() : fpq()
