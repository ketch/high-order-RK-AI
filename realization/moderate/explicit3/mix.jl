# As gen.jl, but the functionals of the free stages are obtained by projection (they satisfy their conditions exactly); equations only for W1, W2, W3 and the chain.
# julia mix.jl q e K ords nt nstarts seed out.jsonl seconds.   The output is converted to the variables of gen.jl, so genhp.jl and build_gen.py apply.
include("gen.jl")
const EQ = parse(Int, get(ENV, "EQ", "0")); const FIXD = get(ENV, "FIXD", "1") == "1"
# EQ = 1: W1 has the node of the last free stage of order e-1, and its multiplication row vanishes at that stage (one equation)
function pars(p, v)           # unpack
    nf = nfree(length.(p.U0), p.ords)[1]; n0 = 1+p.nm+p.I; v[1:n0], v[n0+1:n0+nf], v[n0+nf+1:end]
end
function togen(p::Prob{T}, v) where T
    h, f, t = pars(p, v); _, _, info, _ = stages(p.c, p.U0, p.ords, f, 0); z = collect(h); for (H, y, g) in info; push!(z, y); for b in p.U0[H+1]; push!(z, dot(g, b)); end; end; vcat(z, t)
end
function rmix(p::Prob{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I, nm = p.e, p.I, p.nm; h, f, t = pars(p, v); d = h[1]; m = nm == 1 ? [h[2]; h[2] .* p.mk] : h[2:1+nm]; x = h[2+nm:1+nm+I]
    w(y) = (1-d*y)*prod(1-d*y-a for a in m); psi = [nrm(low(integral(c, 1/d, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I]; PJ = [nrm(low(vec(g'*c.JM), e)) for g in psi]; P0 = nrm(low(psi[1], e))
    _, U, info, _ = stages(c, p.U0, p.ords, f, 0); r = S[]
    function stage(y, g)
        s = sqrt(sum(dot(g, u)^2 for u in U[e+1])+T(1e-20)); for u in U[e]; push!(r, dot(g, J(c, u))/s, dot(g, tx(c, u, y))/s); end; gn = g ./ s; U[e+1] = cut(U[e+1], gn); U[e] = cut(U[e], gn)
    end
    if EQ == 1
        l = findlast(a -> a[1] == e-1, info); V = Vector{S}[S.(u) for u in p.U0[e]]; for (k, a) in enumerate(info); k != l && a[1] >= e-1 && (V = cut(V, nrm(low(a[3], e-1)))); end
        g = p.nt == 3 ? PJ[3] .+ t[2] .* low(psi[2], e) .+ t[3] .* PJ[2] .+ t[4] .* P0 : PJ[2] .+ t[2] .* P0; push!(r, t[1]-info[l][2]); s = sqrt(sum(dot(g, u)^2 for u in U[e+1])+T(1e-20)); for u in V; push!(r, dot(g, tx(c, u, t[1]))/s); end
    end
    i = 0; if p.nt == 3; stage(t[1], PJ[3] .+ t[2] .* low(psi[2], e) .+ t[3] .* PJ[2] .+ t[4] .* P0); i = 4; end
    stage(t[i+1], PJ[2] .+ t[i+2] .* P0); stage(t[i+3], P0); L = U[e+1]
    for u in L; push!(r, dot(P0, u)); end
    for k in 1:I; isempty(L) && break; for u in L; push!(r, dot(psi[k+1], J(c, u))*3); end; L = cut(L, nrm(low(psi[k+1], e))); end
    r
end
if abspath(PROGRAM_FILE) == @__FILE__
    q, e, K = parse.(Int, ARGS[1:3]); ords = parse.(Int, split(ARGS[4], ",")); nt, ns, sd = parse.(Int, ARGS[5:7]); out = ARGS[8]; lim = parse(Float64, ARGS[9]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    MK = K == 9 ? [Float64[]] : [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "$K ")]; p = setup(Float64, q, e, K, ords, nt, MK[1]); nf = nfree(length.(p.U0), ords)[1]
    function st()
        f = randn(rng, nf); i = 0; uu = length.(p.U0); for H in ords; f[i+1] = -.3+1.7rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
        vcat(.45+.6rand(rng), p.nm == 1 ? [.3+.65rand(rng)] : .1 .+ .9rand(rng, 4), -.1 .+ 1.6rand(rng, p.I), f, nt == 3 ? [-.3+1.7rand(rng); randn(rng, 3)] : Float64[], -.3+1.7rand(rng), randn(rng), -.3+1.7rand(rng))
    end
    v = st(); sv = svdvals(ForwardDiff.jacobian(z -> rmix(p, z), v)); @printf("order %d, unknowns %d equations %d generic rank %d\n", K+e+3, length(v), length(rmix(p, v)), count(sv .> 1e-9*sv[1])); flush(stdout); t0 = time(); best = Float64[]; ok = 0
    for t in 1:ns
        time()-t0 > lim && break
        P = Prob{Float64}(p.c, p.U0, q, e, K, p.I, ords, nt, rand(rng, MK), p.nm); y0 = st(); g(z) = rmix(P, z); z0, r = FIXD ? lm(z -> g([y0[1]; z]), y0[2:end]; it=IT, pat=PAT) : lm(g, y0; it=IT, pat=PAT); FIXD && (z0 = [y0[1]; z0]); push!(best, r)
        if r < 1e-10
            z = togen(P, z0); E = resid(P, z; detail=true); s = [a[2] for a in E.info]; k1 = length(ords)+1; dist = mindist([0.0; 1.0; E.x; EQ == 1 ? s[setdiff(1:end, k1)] : s]); mm = minimum(E.mn); good = norm(E.r) < 1e-7 && dist > 1e-4 && mindist([0.0; E.m]) > 1e-3 && .05 < abs(E.d) < 4 && mm > 1e-5 && maximum(abs, [E.x; s]) < 20; global ok += good; rk = svdvals(ForwardDiff.jacobian(g, z0))
            (good || length(ARGS) > 9) && (@printf("t %d r %.0e full %.0e dist %.1e cut %.1e rank %d %s d %.4f marks %s chain %s s %s\n", t, r, norm(E.r), dist, mm, count(rk .> 1e-9*rk[1]), good ? "GOOD" : "-", E.d, round.(E.m, digits=3), round.(E.x, digits=3), round.(s, digits=3)); flush(stdout))
            good && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$(p.I),\"nt\":$nt,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(z)),\"dist\":$dist}"); end
        end
        t % 500 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:6]], " "), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, good %d, best %s, %.0f s\n", length(best), ok, join([@sprintf("%.0e", b) for b in sort(best)[1:min(end, 6)]], " "), time()-t0)
end
