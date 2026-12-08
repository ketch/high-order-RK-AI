# As ia.jl, but the last three stages of order e have the functionals of EXPLICIT3: W1 = psi p_2 J + ze psi p_1 + c0 psi p_1 J + c1 psi p_0, W2 = psi p_1 J + c psi p_0, W3 = psi p_0.
# Then psi p_0, psi p_1 J, psi p_2 J + ze psi p_1 vanish on U(e) automatically. Equations: the conditions of W1, W2, W3 (kill J U(e-1), (s-y) U(e-1)) and psi p_i J for i >= 3.
# Unknowns: D, d, marks, x_1..x_I, free stages (node, coefficients), y1, ze, c0, c1, y2, c, y3.
# EQ = 1: W1 has the node of the last free stage of order e-1 and its multiplication row vanishes there (EXPLICIT3, Section 4c).
# julia iaw.jl e K ords(without W) nstarts seed out.jsonl seconds [show]        The output has the same stages format as iahp.jl needs: use iawhp.jl.
include("ia.jl")
const EQ = parse(Int, get(ENV, "EQ", "0"))
nunw(p::IA) = nun(p)+7
function residw(p::IA{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I = p.e, p.I; D, d = v[1], v[2]; i = 2; m = p.nm == 1 ? [v[3]; v[3] .* p.mk] : v[3:6]; i += p.nm; x = v[i+1:i+I]; i += I
    U = opening(p, D); V8 = deepcopy(U[e]); info = Tuple{Int,S,Vector{S}}[]; mn = T[]; r = S[]
    for (k, H) in enumerate(p.ords)
        L = U[H]; y = v[i+1]; g = S.(T.(c.G[k, 1, :])); for a in 1:p.ex[k]; g = g .+ v[i+1+a] .* T.(c.G[k, a+1, :]); end
        i += 1+p.ex[k]; g = low(g, H); C = vcat([J(c, u) for u in L], [tx(c, u, y) for u in L]); g = proj(g, C); s = sqrt(sum(dot(g, u)^2 for u in U[H+1])); g = g ./ s; push!(info, (H, y, g)); push!(mn, isempty(L) ? 1.0 : sqrt(sum(val(dot(g, u))^2 for u in L)))
        for j in 6:H; isempty(U[j+1]) || (U[j+1] = cut(U[j+1], low(g, j))); end
    end
    t = v[i+1:i+7]; w(y) = (1-d*y)*prod(1-d*y-a for a in m); psi = [nrm(low(integral(c, 1/d, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I]; PJ = [nrm(low(vec(g'*c.JM), e)) for g in psi]; P0 = nrm(low(psi[1], e))
    function wst(y, g)
        s = sqrt(sum(dot(g, u)^2 for u in U[e+1])+T(1e-30)); gn = g ./ s; for u in U[e]; push!(r, dot(gn, J(c, u)), dot(gn, tx(c, u, y))); end; push!(info, (e, y, gn)); isempty(U[e]) || push!(mn, sqrt(sum(val(dot(gn, u))^2 for u in U[e]))); U[e+1] = cut(U[e+1], gn); isempty(U[e]) || (U[e] = cut(U[e], gn))
    end
    W1 = PJ[3] .+ t[2] .* low(psi[2], e) .+ t[3] .* PJ[2] .+ t[4] .* P0
    if EQ == 1; l = findlast(a -> a[1] == e-1, info); V = V8; for (k, a) in enumerate(info); k != l && a[1] >= e-1 && (V = cut(V, nrm(low(a[3], e-1)))); end; push!(r, t[1]-info[l][2]); s = sqrt(sum(dot(W1, u)^2 for u in U[e+1])+T(1e-30)); for u in V; push!(r, dot(W1, tx(c, u, t[1]))/s); end; end
    wst(t[1], W1); wst(t[5], PJ[2] .+ t[6] .* P0); wst(t[7], P0); L = U[e+1]; w0 = length(L); detail && for u in L; push!(r, dot(P0, u)); end
    for k in 1:I
        isempty(L) && break; f = low(psi[k+1], e); s = sqrt(sum(dot(f, u)^2 for u in L)+T(1e-30)); push!(mn, val(s)); (k >= 3 || detail) && for u in L; push!(r, dot(psi[k+1], J(c, u))/s); end; L = cut(L, f ./ s)
    end
    detail ? (r=r, D=D, d=d, m=m, x=x, info=info, psi=psi, w=w0, mn=mn, left=length.(U)) : r
end
function startw(p::IA, rng); s = start(p, rng); vcat(s, -.2+1.6rand(rng), randn(rng, 3), -.2+1.6rand(rng), randn(rng), -.2+1.6rand(rng)); end
if abspath(PROGRAM_FILE) == @__FILE__
    function main()
        e, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); ns, sd = parse.(Int, ARGS[4:5]); out = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd); MK = marksets(K)
        p = IA(Float64, e, K, ords, MK[1]); rk = 0; F0 = Dict(7=>18, 8=>22, 9=>26, 10=>30, 11=>36); for t in 1:3; sv = svdvals(ForwardDiff.jacobian(z -> residw(p, z), startw(p, rng))); rk = max(rk, count(sv .> 1e-9*sv[1])); end
        E = residw(p, startw(p, rng); detail=true); @printf("order %d stages %d e %d K %d I %d w %d ords %s + W coefficients %s unknowns %d equations %d generic rank %d left %s\n", K+e+3, F0[K]+p.I+14+length(ords), e, K, p.I, E.w, ords, p.ex, nunw(p), length(residw(p, startw(p, rng))), rk, E.left); flush(stdout); best = Float64[]; ok = 0; t0 = time(); sh = 0
        for t in 1:ns
            time()-t0 > lim && break
            P = IA{Float64}(p.c, p.mon, p.minv, p.V, e, K, p.I, ords, p.ex, rand(rng, MK), p.nm); f(z) = residw(P, z); v, r = lm(f, startw(P, rng); it=IT, pat=PAT); push!(best, r)
            if r < 1e-10
                E = residw(P, v; detail=true); s = [a[2] for a in E.info]; s2 = EQ == 1 ? s[setdiff(1:end, length(ords)+1)] : s; dist = mindist([0.0; 1.0; E.x; s2]); mm = minimum(E.mn); sv = svdvals(ForwardDiff.jacobian(f, v)); rank = count(sv .> 1e-9*sv[1])
                good = norm(E.r) < 1e-7 && dist > 1e-4 && mindist([0.0; E.m]) > 1e-3 && .05 < abs(E.d) < 6 && mm > 1e-7 && abs(E.D) > 1e-3 && abs(E.D+1) > 1e-3 && maximum(abs, v) < 50; ok += good; sh += 1
                (good || (length(ARGS) > 7 && sh < 12)) && (@printf("t %d r %.0e full %.0e dist %.1e cut %.1e rank %d %s D %.4f d %.4f marks %s chain %s s %s\n", t, r, norm(E.r), dist, mm, rank, good ? "GOOD" : "-", E.D, E.d, round.(E.m, digits=3), round.(E.x, digits=3), round.(s, digits=3)); flush(stdout))
                good && open(out, "a") do h; println(h, "{\"e\":$e,\"K\":$K,\"I\":$(p.I),\"eq\":$EQ,\"ords\":[$(join(ords, ","))],\"mk\":[$(join(P.mk, ","))],\"v\":[$(join(v, ","))],\"dist\":$dist}"); end
            end
            t % 200 == 0 && (@printf("%d starts, zeros %d, good %d, best %s, %.0f s\n", t, count(best .< 1e-10), ok, join([@sprintf("%.0e", b) for b in sort(best)[1:6]], " "), time()-t0); flush(stdout))
        end
        @printf("end: %d starts, zeros %d, good %d, best %s, %.0f s\n", length(best), count(best .< 1e-10), ok, join([@sprintf("%.0e", b) for b in sort(best)[1:min(end, 8)]], " "), time()-t0)
    end
    main()
end
