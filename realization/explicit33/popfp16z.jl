# popfp16z.jl: popfp16.jl in which points with a row of relative scaling |z|/|row| below ZMIN (default 1e-8) are rejected and small z lowers the quality
# popfp16.jl: popfp.jl of ../rk_explicit14 (copy, rk_explicit33) with first parts without quadratic conditions allowed (only the linear groups)
# popfp.jl: first parts by multilevel splitting (as popup.jl of ../explicit13 for second parts), with the equations of fp6.jl / fastfp.jl of ../explicit6 (tight top level, PURE = 1, NX = 0).
# julia popfp.jl q K ords nT profile v nprof seed NAME seconds
# Groups: the linear equations of T_nT, T_(nT-1), .., T_1 one after the other, then for each row of order >= 2v the equations of its profile values and its quadratic conditions (one group per row).
# pool[j]: points that solve groups 1..j. A point of a pool is moved at random inside the solution set of its groups, then group j+1 (with probability JUMP also the following ones) is tried. Successes go to the next pool.
# Processes with the same NAME share their points in data/NAME.pool.jsonl. Zeros: data/NAME.jsonl in the format of fpt.jl (for fp6hp.jl, fbuild.py, mkmarks.py).
# The search ends when the file data/NAME.stop exists (looked up once a minute).
# ORD=lin: linear groups first; ORD=mix: linear equations of T_k, then its quadratic conditions, then T_(k-1), ..  (the quadratic conditions of T_k contain only the stages up to T_k)
include("fp6.jl"); include("fastfp.jl")
en(a, b) = parse(Float64, get(ENV, a, b)); const NMOVE = Int(en("NMOVE", "4")); const STEP = en("STEP", ".3"); const NP = Int(en("NP", "16")); const TMAX = en("TMAX", "60"); const TOP = en("TOP", ".6"); const JUMP = en("JUMP", ".1"); const QMIN = en("QMIN", "-6"); const ORD = get(ENV, "ORD", "lin"); const FPAT = Int(en("FPAT", "8")); const FIT = Int(en("FIT", "60")); const FRO = Int(en("FRO", "3"))
jac(f, v) = try M = ForwardDiff.jacobian(f, v); all(isfinite, M) ? M : nothing catch e; e isa ERRS ? nothing : rethrow() end
const NERR = Ref(0)      # number of numerical exceptions (LAPACK, singular matrices); the try in question counts as failed, and the number is printed
guard(f, d) = try f() catch e; e isa ERRS || rethrow(); NERR[] += 1; d end
struct Gr; lin::Vector{Int}; quad::Vector{Int}; nv::Int; rank::Int; end        # positions of the equations in eqfp (linear, quadratic), number of unknowns, expected rank
function makegroups(p, nb, nl)
    n = p.nT; nt = length(p.pt); pr = perrow(p, p.K); @assert all(perrow(p, H) == 0 for H in p.ords); c = [0; cumsum([k == 1 ? 1 : 2k for k in n:-1:1])]; @assert c[end] == nl (c, nl)
    L = [collect(c[a]+1:c[a+1]) for a in 1:n]; lr = [a == n ? 1 : 2 for a in 1:n]; Q = [collect(nl+(a-1)*pr+1:nl+a*pr) for a in 1:n]; G = Gr[]; l = Int[]; q = Int[]; nv = nb; r = 0
    if ORD == "lin"; for a in 1:n; l = [l; L[a]]; r += lr[a]; push!(G, Gr(l, q, nv, r)); end; pr == 0 || for a in 1:n; q = [q; Q[a]]; r += pr; nv += nt; push!(G, Gr(l, q, nv, r)); end
    else; for a in 1:n; l = [l; L[a]]; r += lr[a]; a == n || push!(G, Gr(l, q, nv, r)); q = [q; Q[a]]; r += pr; nv += nt; push!(G, Gr(l, q, nv, r)); end; end
    G
end
"equations of a group as a function of its unknowns (the remaining profile values are set to 0)"
fun(p, g::Gr, nt) = isempty(g.quad) ? (z -> eqfp(p, z; quad=false)[g.lin]) : (N = g.nv; M = nt; z -> eqfp(p, [z; zeros(eltype(z), M-N)])[[g.lin; g.quad]])
"quality: condition of the equations, distances of the nodes and marks, size"
const ZMIN = parse(Float64, get(ENV, "ZMIN", "1e-8"))
function quality(p, g, v, S, nb)
    x = v[p.nf+1:p.nf+p.nT]; y = nodesof(p, v[1:nb]); y = y[[1:length(p.ords); length(p.ords)+p.nT+2:length(y)]]; d1 = mindist([0; 1; x]); d2 = min(mindist([0; 1; y; x[1]]), minimum(abs(a-b) for a in p.pc for b in y)); d1 > 2e-3 && d2 > 2e-4 || return -99.0
    zm = try O = rows(p, eqs(p, v[1:nb]; detail=true, quad=false).info)[1]; minimum(abs(o[3])/norm(o[5]) for o in O) catch; 0.0 end; zm > ZMIN || return -99.0      # (popfp16z.jl) rows with small scaling z rejected
    log10(S[g.rank]/S[1])+.3log10(min(1, zm/(100ZMIN)))+.5log10(min(1, 50d1))+.3log10(min(1, 100d2))-2log10(max(1, maximum(abs, v)/8))
end
function tang(p, g, f, v, nb); w = max.(.2, abs.(v)); M = jac(f, v); M === nothing && return nothing; F = svd(M*Diagonal(w); full=true); F.V[:, g.rank+1:end], w, quality(p, g, v, F.S, nb), F.S; end
function walk(p, g, f, v, rng, st, nb; n=NMOVE)
    T = tang(p, g, f, v, nb); T === nothing && return v, 0, st; V, w, q, _ = T; acc = 0
    for _ in 1:n
        s = V*randn(rng, size(V, 2)); z, r = lm(f, v .+ (st*rand(rng)) .* w .* s ./ maximum(abs, s); it=12, pat=3, la=1e-6, tol=1e-12); if !(r < 1e-10 && maximum(abs, z) < 40); st *= .7; continue; end
        T = tang(p, g, f, z, nb); T === nothing && continue; (T[3] > QMIN || T[3] > q+.5log10(rand(rng))) && T[3] > -90 || continue; v = z; V, w, q, _ = T; acc += 1; end
    v, acc, st
end
mutable struct Pt; v::Vector{Float64}; st::Float64; tries::Int; end
function main()
    q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); vv, np, sd = parse.(Int, ARGS[6:8]); name = ARGS[9]; lim = parse(Float64, ARGS[10]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    p = FP(Float64, q, K, ords, nT, ARGS[5], vv, np); nb = nun(p); nl = length(eqfp(p, start(p, rng); quad=false)); nt = length(p.pt); N = nb+(perrow(p, p.K) == 0 ? 0 : nT*nt); G = makegroups(p, nb, nl); nG = length(G); F = [fun(p, g, N) for g in G]; FF(z) = eqfp(p, z)
    println("unknowns $nb + $(nT*nt), linear equations $nl, groups (rank) $([g.rank for g in G]), surplus $(N-1-G[end].rank)"); flush(stdout)
    pool = [Pt[] for _ in 1:nG]; ok = zeros(Int, nG); tr = zeros(Int, nG); rej = zeros(Int, nG); best = fill(Inf, nG); sec = zeros(nG); fp = "data/$name.pool.jsonl"; fz = "data/$name.jsonl"; touch(fp); pos = 0; nz = 0; good = 0; t0 = time(); tp = t0
    add!(j, v, st) = (length(pool[j]) >= NP && deleteat!(pool[j], argmax([a.tries for a in pool[j]])); push!(pool[j], Pt(v, st, 0)))
    while time()-t0 < lim
        for a in pool; filter!(a -> a.tries < TMAX, a); end; av = [0; [j for j in 1:nG-1 if !isempty(pool[j])]]; j = rand(rng) < TOP ? maximum(av) : rand(rng, av); tt = time(); a = nothing
        if j == 0; v = start(p, rng); else
            a = rand(rng) < .5 ? pool[j][argmin([b.tries for b in pool[j]])] : rand(rng, pool[j]); v, acc, st = guard(() -> walk(p, G[j], F[j], a.v, rng, a.st, nb), (a.v, 0, a.st)); a.v = v; a.st = clamp(acc > NMOVE/2 ? 1.3st : st, .003, STEP); a.tries += 1; end
        g = j+1; while g < nG && rand(rng) < JUMP; g += 1; end
        u = copy(v); if G[g].nv > length(u); w = safe(z -> extend(p, z), u[1:nb]); w === nothing && continue; u = [u; w[length(u)+1:G[g].nv]]; end
        z, r = guard(() -> isempty(G[g].quad) ? lm(F[g], u; it=60, pat=8) : lmw(F[g], u; rounds=FRO, it=FIT, pat=FPAT, la=1e-3, tol=1e-12, stop=.3), (u, Inf)); tr[g] += 1; best[g] = min(best[g], r)
        if r < 1e-9 && maximum(abs, z) < 40
            z, r = guard(() -> lm(F[g], z; it=20, pat=4, la=1e-8, tol=1e-13), (z, Inf)); T = guard(() -> tang(p, G[g], F[g], z, nb), nothing)
            if T !== nothing && T[3] > QMIN-2 && r < 1e-9
                ok[g] += 1; a !== nothing && (a.tries = max(0, a.tries-30))
                if g < nG; add!(g, z, STEP/2); open(fp, "a") do h; println(h, "{\"s\":$sd,\"j\":$g,\"v\":$z,\"end\":1}"); end
                else
                    z = guard(() -> walk(p, G[g], F[g], z, rng, .05, nb; n=15), (z, 0, 0.0))[1]; nz += 1; D = eqs(p, z; detail=true); lz = lastmark(p, D); nodes = [val(b[2]) for b in D.info]; O = rows(p, D.info)[1]; zm = minimum(abs(o[3])/norm(o[5]) for o in O); DM = mindist([0; 1; D.x]); DN = min(mindist([0; 1; nodes]), minimum(abs(b-c) for b in p.pc for c in nodes)); r2 = norm(eqs(p, z[1:nb]; detail=true).quad); rr = norm(FF(z)); sv = tang(p, G[g], F[g], z, nb)[4]
                    gd = DM > 1e-3 && DN > 1e-5 && zm > 1e-9 && !isempty(lz) && rr < 1e-8; good += gd; mr = maximum(norm(o[5])/abs(o[3]) for o in O)
                    @printf("ZERO %s r %.0e (%.0e) z %.0e marks %.1e nodes %.1e sv %.0e %.0e x %s last %s y %s rows %.0e; %.0f s\n", gd ? "GOOD" : "-", rr, r2, zm, DM, DN, sv[1], sv[G[g].rank], round.(D.x, digits=4), round.(lz, digits=4), round.(nodes, digits=4), mr, time()-t0); flush(stdout)
                    open("data/$name.all.jsonl", "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":$NX,\"prof\":\"$(basename(ARGS[5]))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(z)),\"last\":$(lz)}"); end      # (rk_explicit33) every zero, good or not
                    gd && open(fz, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":$NX,\"prof\":\"$(basename(ARGS[5]))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(z)),\"last\":$(lz)}"); end
                end
            else; rej[g] += 1; end
        end
        sec[g] += time()-tt
        if time()-tp > 60
            isfile("data/$name.stop") && break; tp = time(); for (i, l) in enumerate(readlines(fp)); i > pos || continue; m = match(r"^\{\"s\":(\d+),\"j\":(\d+),\"v\":\[(.*)\],\"end\":1\}$", l); m === nothing && continue; pos = i; parse(Int, m[1]) == sd && continue; add!(parse(Int, m[2]), parse.(Float64, split(m[3], ",")), STEP/2); end
            println("pools $(length.(pool[1:nG-1])), ok/tries/rejected/s $(join([string(ok[b], "/", tr[b], "/", rej[b], "/", round(Int, sec[b])) for b in 1:nG], " ")), best $(join([@sprintf("%.0e", b) for b in best], " ")), zeros $nz good $good, exceptions $(NERR[]), $(round(Int, time()-t0)) s"); flush(stdout)
        end
    end
    println("end: zeros $nz, good $good")
end
main()
