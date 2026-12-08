# Second parts with explicit conditions (NOTES.md, Section 6). The functional of a free stage of order H is unknown (its values on a basis of U(H) of the seed);
# "kills J u and (t-y) u, u in U(H-1)" are equations. The last nt stages of order e have the functionals
#   nt = 3: W1 = psi p_2 J + zeta psi p_1 + c0 psi p_1 J + c1 psi p_0;   nt >= 2: W2 = psi p_1 J + c psi p_0;   W3 = psi p_0.
# julia gen.jl q e K ords|- nt nstarts seed out.jsonl seconds [w: print slow ones]     K = 9: four free marks; otherwise normalized marks from marks.txt and a scale a
include("game.jl")
const EQG = parse(Int, get(ENV, "EQG", "0")); const IT = parse(Int, get(ENV, "IT", "300")); const PAT = parse(Int, get(ENV, "PAT", "15"))
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
struct Prob{T}; c::Ctx{T}; U0::Vector{Vector{Vector{T}}}; q::Int; e::Int; K::Int; I::Int; ords::Vector{Int}; nt::Int; mk::Vector{T}; nm::Int; end
nun(p::Prob) = 1+p.nm+p.I+sum(Int[1+length(p.U0[H+1]) for H in p.ords])+(p.nt == 3 ? 4 : 0)+2+1
function resid(p::Prob{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I, nm = p.e, p.I, p.nm; d = v[1]; m = nm == 1 ? [v[2]; v[2] .* p.mk] : v[2:1+nm]; x = v[2+nm:1+nm+I]; i = 1+nm+I
    w(y) = (1-d*y)*prod(1-d*y-a for a in m); psi = [nrm(low(integral(c, 1/d, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I]; PJ = [nrm(low(vec(f'*c.JM), e)) for f in psi]; P0 = nrm(low(psi[1], e))
    U = [Vector{S}[S.(u) for u in L] for L in p.U0]; r = S[]; info = Tuple{Int,S,Vector{S}}[]; mn = T[]; Jf = Dict{Int,Vector{S}}()
    function stage(H, y, g)
        s = sqrt(sum(dot(g, u)^2 for u in U[H+1])+T(1e-20)); for u in U[H]; push!(r, dot(g, J(c, u))/s, dot(g, tx(c, u, y))/s); end
        haskey(Jf, H) && push!(r, dot(g, nrm(pop!(Jf, H)))/s)                          # component with distinct nodes: the first stage after a completed level kills Jf
        length(U[H]) == 1 && (Jf[H+1] = J(c, U[H][1]))
        isempty(U[H]) || push!(mn, sqrt(sum(val(dot(g, u)/s)^2 for u in U[H]))); push!(info, (H, y, g)); gn = g ./ s; for j in 0:H; U[j+1] = cut(U[j+1], gn); end
    end
    for H in p.ords; B = p.U0[H+1]; n = length(B); stage(H, v[i+1], sum(v[i+1+k] .* B[k] for k in 1:n)); i += n+1; end
    if EQG == 1                                             # as EQ = 1 in mix.jl (nt = 3)
        l = findlast(a -> a[1] == e-1, info); V = Vector{S}[S.(u) for u in p.U0[e]]; for (k, a) in enumerate(info); k != l && a[1] >= e-1 && (V = cut(V, nrm(low(a[3], e-1)))); end
        g = PJ[3] .+ v[i+2] .* low(psi[2], e) .+ v[i+3] .* PJ[2] .+ v[i+4] .* P0; push!(r, v[i+1]-info[l][2]); s = sqrt(sum(dot(g, u)^2 for u in U[e+1])+T(1e-20)); for u in V; push!(r, dot(g, tx(c, u, v[i+1]))/s); end
    end
    if p.nt == 3; stage(e, v[i+1], PJ[3] .+ v[i+2] .* low(psi[2], e) .+ v[i+3] .* PJ[2] .+ v[i+4] .* P0); i += 4; end
    stage(e, v[i+1], PJ[2] .+ v[i+2] .* P0); stage(e, v[i+3], P0); i += 3; L = U[e+1]; w0 = length(L)
    for u in L; push!(r, dot(P0, u)); end
    for k in 1:I; isempty(L) && break; for u in L; push!(r, dot(psi[k+1], J(c, u))*3); end; L = cut(L, nrm(low(psi[k+1], e))); end
    detail ? (r=r, d=d, m=m, x=x, info=info, psi=psi, w=w0, mn=mn, left=[length(L) for L in U]) : r
end
function setup(T, q, e, K, ords, nt, mk)
    c = Ctx(T, e+3); U0 = seedU(c, q, e); nm = K == 9 ? 4 : 1; g = K == 9 ? 5 : length(mk)+2; Prob{T}(c, U0, q, e, K, K+2-g, ords, nt, T.(mk), nm)
end
function start(p, rng)
    v = vcat(.45+.6rand(rng), p.nm == 1 ? [.3+.65rand(rng)] : .1 .+ .9rand(rng, 4), -.1 .+ 1.6rand(rng, p.I))
    for H in p.ords; v = vcat(v, -.3+1.7rand(rng), nrm(randn(rng, length(p.U0[H+1])))); end
    p.nt == 3 && (v = vcat(v, -.3+1.7rand(rng), randn(rng, 3))); vcat(v, -.3+1.7rand(rng), randn(rng), -.3+1.7rand(rng))
end
if abspath(PROGRAM_FILE) == @__FILE__
    q, e, K = parse.(Int, ARGS[1:3]); ords = ARGS[4] == "-" ? Int[] : parse.(Int, split(ARGS[4], ",")); nt, ns, sd = parse.(Int, ARGS[5:7]); out = ARGS[8]; lim = parse(Float64, ARGS[9]); show = length(ARGS) > 9; BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    MK = K == 9 ? [Float64[]] : [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "$K ")]; SQ = Dict(4=>5, 6=>8, 8=>12, 10=>16, 12=>20, 14=>26); F0 = Dict(7=>18, 8=>22, 9=>26, 10=>30, 11=>36)
    p = setup(Float64, q, e, K, ords, nt, MK[1]); n = nun(p); v = start(p, rng); @assert length(v) == n; D = resid(p, v; detail=true); sv = svdvals(ForwardDiff.jacobian(z -> resid(p, z), v)); 
    @printf("q %d e %d K %d order %d stages %d, u %s, I %d w %d, unknowns %d equations %d generic rank %d\n", q, e, K, K+e+3, F0[K]+(K == 7 ? 5 : p.I)+SQ[q]+length(ords)+nt, length.(p.U0), p.I, D.w, n, length(D.r), count(sv .> 1e-9*sv[1])); flush(stdout)
    t0 = time(); best = Float64[]; ok = 0
    for t in 1:ns
        time()-t0 > lim && break
        P = setup_marks = length(MK) > 1 ? Prob{Float64}(p.c, p.U0, q, e, K, p.I, ords, nt, rand(rng, MK), p.nm) : p; f(z) = resid(P, z); v, r = lm(f, start(P, rng); it=IT, pat=PAT); push!(best, r); D = resid(P, v; detail=true); s = [a[2] for a in D.info]; dist = mindist([0.0; 1.0; D.x; s]); mm = isempty(D.mn) ? 1.0 : minimum(D.mn)
        if r < 1e-10
            sv = svdvals(ForwardDiff.jacobian(f, v)); good = dist > 1e-4 && mindist([0.0; D.m]) > 1e-3 && .05 < abs(D.d) < 4 && mm > 1e-5; global ok += good
            (good || show) && (@printf("t %d r %.0e dist %.1e cut %.1e rank %d %s d %.4f marks %s chain %s s %s\n", t, r, dist, mm, count(sv .> 1e-9*sv[1]), good ? "GOOD" : "-", D.d, round.(D.m, digits=4), round.(D.x, digits=4), round.(s, digits=4)); flush(stdout))
            good && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$(p.I),\"nt\":$nt,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(v)),\"dist\":$dist}"); end
        end
        t % 200 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:6]], " "), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, good %d, %.0f s\n", length(best), ok, time()-t0)
end
