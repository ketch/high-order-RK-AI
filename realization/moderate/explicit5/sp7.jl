# Second parts with a tight top level, branch A (NOTES.md, Section 3): W_1 = psi_1 J, W_0 = psi_0, their nodes are eliminated. From ../explicit4/sp.jl.
# Second parts, general: linear seed of order q and its endpoint, free stages with orders ords (functionals by projection), then nW stages of order e in reverse order of need:
#   W_k = P_k + sum_{i<k} alpha_i P_i + sum_{1<=i<k} beta_i psi_i, k = nW-1..0, with P_0 = psi_0, P_i = psi_i J, psi_i = psi p_i;  then the chain psi_1..psi_I (order e+1, nodes x_i).
# Conditions: W_k kills J U(e-1) and (t-y_k) U(e-1); psi_k J kills the rest of U(e) for k >= nW.  Unknowns: d, a (scale of the marks), x_1..x_I, stage parameters.
# julia sp.jl q e K ords|- nW marksfile nstarts seed out.jsonl seconds [g]     marksfile: lines "K m1 m2 ..." (marks divided by a, without 0 and 1).  Same output format as gen.jl plus "stages".
include("game.jl")
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
kcut(L, f) = (length(L) <= 1 && return empty(L); v = [dot(f, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p])
struct SP{T}; c::Ctx{T}; U0::Vector{Vector{Vector{T}}}; q::Int; e::Int; K::Int; I::Int; ords::Vector{Int}; nW::Int; nf::Int; left::Vector{Int}; mk::Vector{T}; end
SP(T, q, e, K, ords, nW, mk) = q == 0 ? (b = nums(ords); SP{T}(Ctx(T, e+3), Vector{Vector{T}}[], 0, e, K, K-length(mk), ords, nW, 1+sum(b[1])+length(ords), b[2][1:e+1], T.(mk))) : (c = Ctx(T, e+3); U0 = seedU(c, q, e); a = nfree(length.(U0), ords); SP{T}(c, U0, q, e, K, K-length(mk), ords, nW, a[1], a[2], T.(mk)))
withmk(p::SP{T}, mk) where T = SP{T}(p.c, p.U0, p.q, p.e, p.K, p.I, p.ords, p.nW, p.nf, p.left, T.(mk))
nun(p::SP) = 2+p.I+p.nf+p.nW-2
const SAMEY = get(ENV, "SAMEY", "0") == "1"      # 1: first W-stage has the node of the last free stage of order e-1 and its multiplication row vanishes there (branch y = y_r)
function start(p::SP, rng)
    if p.q == 0; f = [-2+3rand(rng)]; for k in nums(p.ords)[1]; f = [f; -.2+1.5rand(rng); randn(rng, k)]; end; return vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I), f, -.2 .+ 1.4rand(rng, p.nW-2) .+ (L1 ? [1.0; zeros(p.nW-3)] : zeros(p.nW-2))); end
    f = randn(rng, p.nf); i = 0; uu = length.(p.U0); for H in p.ords; f[i+1] = -.2+1.4rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
    vcat(.45+.6rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I), f, -.2 .+ 1.4rand(rng, p.nW-2) .+ (L1 ? [1.0; zeros(p.nW-3)] : zeros(p.nW-2)))
end
function indep(g, L)
    v = [dot(g, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p]
end
# q = 0: the second part starts with the end I alpha (11 stages, parameter D; ../explicit17to21/NOTES.md and ia.jl) instead of a seed. The first of the stage parameters is then D.
function nums(ords)
    u = [0,0,0,0,0,3,6,8,9,10,11,12,13,14]; ex = Int[]; for (k, j) in enumerate(ords); push!(ex, u[j]-2*u[j-1]+(j > 2 ? u[j-2] : 0)+(k == 1 && j == 7 ? 1 : 0)-1); for i in 1:j; u[i] = max(0, u[i]-1); end; end; ex, [0; u]
end
function opening(c::Ctx{T}, e, D::S) where {T,S}
    N = c.N; mon = zeros(T, N+1, N+1); x = zeros(T, N+1); x[1] = sqrt(T(12//10)); for k in 0:N; mon[:, k+1] = x; x = c.TM*x; end; for k in 0:N, j in k+2:N+1; mon[j, k+1] = 0; end; minv = inv(mon')
    E = -12*(D+1); pol(a) = mon[:, 1:length(a)]*a; z = zero(D); o = one(D); v0 = [z, o, z, E/6, -E/6, E/20]; om = [z; [v0[i]/i for i in eachindex(v0)]]; g = 12D*(D+1); orthn(L) = (Q = empty(L); for u in L; for r in 1:2, l in Q; u = u .- dot(l, u) .* l; end; push!(Q, nrm(u)); end; Q)
    nu = minv*S[k*(k-1)*(k-2)+(k == 3 ? 6D : z)+(k == 1 ? g : z) for k in 0:N]; U = [j < 7 ? Vector{S}[] : Vector{S}[S.(u) for u in killed([basis(zero(T), N, T)], j, N, T)] for j in 0:e]; U[7] = orthn([pol(v0), pol([z; v0]), pol(om)]); U[8] = cut(U[8], nrm(low(nu, 7))); U
end
function lower(p::SP{T}, v, i) where T
    p.q > 0 && return stages(p.c, p.U0, p.ords, v, i)
    c = p.c; S = eltype(v); U = opening(c, p.e, v[i+1]); i += 1; info = Tuple{Int,S,Vector{S}}[]; last = Vector{S}[]; ex = nums(p.ords)[1]
    for (k, H) in enumerate(p.ords)
        L = U[H]; last = L; x = v[i+1]; g = S.(T.(c.G[k, 1, :])); for a in 1:ex[k]; g = g .+ v[i+1+a] .* T.(c.G[k, a+1, :]); end; i += 1+ex[k]; g = low(g, H)
        B = U[H+1]; co(h) = S[dot(h, b) for b in B]; al = nrm(proj(co(g), vcat([co(J(c, u)) for u in L], [co(tx(c, u, x)) for u in L]))); g = sum(al[k] .* B[k] for k in eachindex(B)); push!(info, (H, x, g)); for j in 6:H; isempty(U[j+1]) || (U[j+1] = cut(U[j+1], g)); end
    end
    i, U, info, last
end
const L1 = get(ENV, "L1", "0") == "1"
const DMAX = parse(Float64, get(ENV, "DMAX", "4"))       # steps to larger d are rejected
function eqs(p::SP{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I, nW = p.e, p.I, p.nW; d = v[1]; .2 < val(d) < DMAX || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = v[3:2+I]; i = 2+I
    w(y) = (1-d*y)*prod(1-d*y-a for a in m); raw = [low(integral(c, 1/d, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1) for k in 0:I]; psi = nrm.(raw); PJ = [nrm(low(k == 1 ? psi[1] : vec(psi[k]'*c.JM), e)) for k in 1:nW]
    i, U, info, last = lower(p, v, i); y = [zeros(S, 2); v[i+1:i+nW-2]]; i += nW-2; r = S[]; L = U[e]; Le = U[e+1]; Jf = nothing; mn = T[]
    if !isempty(p.ords) && p.ords[end] == e-1 && length(last) == 1; Jf = nrm(J(c, last[1])); L = vcat([Jf], indep(Jf, L)); end
    for k in nW-1:-1:(L1 ? 3 : 2)
        g, q, s = elim(c, PJ[k+1], vcat(PJ[1:k], [low(psi[j+1], e) for j in 1:k-1]), L, y[k+1], Jf !== nothing && k == nW-1 && !SAMEY); append!(r, q); isempty(L) && (g = nrm(g)); push!(mn, val(s)); push!(info, (e, y[k+1], g)); L = kcut(L, g); Le = kcut(Le, g)
    end
    if L1                                                      # one element f of U(e-1) is left before the chain: W_2 = psi_2 J + a psi_1 J, W_1 = psi_1 J, W_0 = psi_0, 1 + a (y_1 - x_2) = 0 (NOTES.md, Section 6); v[i] = a
        @assert length(L) == 4; a = y[3]; n2(g, V) = sqrt(sum(dot(g, u)^2 for u in V)+T(1e-26)); R0J, R1J, R2J = [low(vec(raw[k]'*c.JM), e) for k in 1:3]; W2 = R2J .+ a .* R1J; q0 = low(raw[1], e)
        n = n2(W2, L); for u in L; push!(r, dot(W2, J(c, u))/n); end; push!(mn, val(n)/norm(val.(W2))); g4 = sum(dot(W2, u) .* u for u in L) ./ n; V3 = kcut(L, W2); y2 = (dot(R1J, g4)*(1+a*x[1])+x[2]*dot(R2J, g4)+a*dot(R0J, g4))/n
        n = n2(R1J, V3); for u in V3; push!(r, dot(R1J, J(c, u))/n); end; push!(mn, val(n)/norm(val.(R1J))); g3 = sum(dot(R1J, u) .* u for u in V3) ./ n; V2 = kcut(V3, R1J); y1 = x[1]+dot(R0J, g3)/n; push!(r, 1+a*(y1-x[2]))
        n = n2(q0, V2); for u in V2; push!(r, dot(raw[1], J(c, u))/n); end; push!(mn, val(n)/norm(val.(q0))); h = sum(dot(q0, u) .* u for u in V2) ./ n; f = kcut(V2, q0)[1]; push!(r, dot(raw[1], c.TM*f)/n); y0 = dot(raw[1], c.TM*h)/n
        for (yy, g) in ((y2, W2), (y1, R1J), (y0, q0)); push!(info, (e, yy, nrm(g))); Le = kcut(Le, nrm(g)); end
    else
    @assert length(L) == 2
    P = low(vec(raw[2]'*c.JM), e); q0 = low(raw[1], e); a = [dot(P, u) for u in L]; sa = sqrt(sum(abs2, a)); n1 = sa; for u in L; push!(r, dot(P, J(c, u))/n1); end; push!(mn, val(sa/norm(P)))
    f = (a[1] .* L[2] .- a[2] .* L[1]) ./ sa; f2 = (a[1] .* L[1] .+ a[2] .* L[2]) ./ sa; z0 = dot(q0, f); push!(r, dot(raw[1], J(c, f))/sqrt(z0^2+T(1e-14)*sum(abs2, q0))); push!(mn, val(z0/norm(q0)))
    y1 = x[1]+dot(raw[1], J(c, f2))/dot(raw[2], J(c, f2)); y0 = dot(raw[1], c.TM*f)/z0; push!(info, (e, y1, nrm(P))); push!(info, (e, y0, nrm(q0))); for g in (P, q0); Le = kcut(Le, nrm(g)); end
    end
    w0 = length(Le); for k in 1:I; isempty(Le) && break; if k >= nW; s = sqrt(sum(dot(psi[k+1], u)^2 for u in Le)+T(1e-14)); push!(mn, val(s)); for u in Le; push!(r, dot(psi[k+1], J(c, u))/s); end; end; Le = kcut(Le, nrm(low(psi[k+1], e))); end
    detail ? (r=r, d=d, m=m, x=x, info=info, w=w0, mn=mn, left=length(Le)) : r
end
"""necessary condition on h = (d, a, x): some u in P_e is killed by psi_0, psi_k J (k = 1..w), psi_1..psi_{w-1} and the seed's rows of order e. z: coordinates of u"""
function top(p::SP{T}, hz, w) where T
    S = eltype(hz); c = p.c; e, I = p.e, p.I; d = hz[1]; m = [hz[2]; hz[2] .* p.mk]; x = hz[3:2+I]; z = hz[3+I:end]; wt(y) = (1-d*y)*prod(1-d*y-a for a in m); L = [S[i == j ? 1 : 0 for j in 1:c.N+1] for i in 1:e+1]
    for k in 0:w; g = nrm(low(integral(c, 1/d, y -> wt(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)); L = kcut(L, nrm(low(k == 0 ? g : vec(g'*c.JM), e))); 0 < k < w && (L = kcut(L, nrm(low(g, e)))); end
    u = nrm(sum(z[i] .* L[i] for i in eachindex(L))); R = [basis(zero(T), c.N, T), basis(one(T), c.N, T)]; for i in 0:p.q-1-e; push!(R, integral(c, one(T), y -> y^i)); end; S[dot(nrm(low(r, e)), u) for r in R]
end
"necessary conditions on h = (d, a, x) from the last elements of U(e) (NOTES.md, Section 3): P_e, cut by psi_0..psi_k and psi_1 J..psi_(k+1) J, contains w-k elements killed by the seed's rows of order e. hz = [h; coordinates]"
function levels(p::SP, w); s = 1+(p.q >= p.e)+max(0, p.q-p.e); o = Tuple{Int,Int}[]; for j in 0:w-1; k = w-1-j; n = p.e+1-2(k+1); n-s >= j+1 && break; push!(o, (k, n)); end; o; end
function topk(p::SP{T}, hz, w) where T
    S = eltype(hz); c = p.c; e, I = p.e, p.I; d = hz[1]; .2 < val(d) < 1.6 || throw(DomainError(val(d), "d")); m = [hz[2]; hz[2] .* p.mk]; x = hz[3:2+I]; i = 2+I; wt(y) = (1-d*y)*prod(1-d*y-a for a in m)
    psi = [nrm(low(integral(c, 1/d, y -> wt(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I]; R = [basis(zero(T), c.N, T)]; p.q >= e && push!(R, basis(one(T), c.N, T)); for a in 0:p.q-1-e; push!(R, integral(c, one(T), y -> y^a)); end
    us = Vector{S}[]; r = S[]
    for (k, n) in levels(p, w)
        L = [S[a == b ? 1 : 0 for b in 1:c.N+1] for a in 1:e+1]; for a in 0:k; L = kcut(L, nrm(low(psi[a+1], e))); L = kcut(L, nrm(low(vec(psi[a+2]'*c.JM), e))); end
        u = sum(hz[i+a] .* L[a] for a in 1:n); i += n; for q in us; u = u .- dot(q, u) .* q; end; u = nrm(u); push!(us, u); for g in R; push!(r, dot(nrm(low(g, e)), u)); end
    end
    r
end
const TOP = get(ENV, "TOP", "0") == "1"; const TOP2 = get(ENV, "TOP", "0") == "2"
function start2(p::SP, rng, w)
    if TOP2
        for t in 1:500
            v = start(p, rng); hz = vcat(v[1:2+p.I], randn(rng, sum(b for (a, b) in levels(p, w)))); hz, r = lm(z -> topk(p, z, w), hz; it=80); r < 1e-9 && .3 < hz[1] < 1.5 && .1 < abs(hz[2]) < 1.5 && maximum(abs, hz[3:2+p.I] .- .5) < 2 && mindist([hz[3:2+p.I]; 0; 1]) > 1e-3 && return vcat(hz[1:2+p.I], v[3+p.I:end])
        end
        error("top conditions: no start")
    end
    TOP || return start(p, rng)
    for t in 1:200
        v = start(p, rng); hz = vcat(v[1:2+p.I], randn(rng, p.e+1-2w)); hz, r = lm(z -> top(p, z, w), hz; it=60); r < 1e-10 && .2 < hz[1] < 3 && .1 < abs(hz[2]) < 2 && maximum(abs, hz[3:2+p.I]) < 4 && return vcat(hz[1:2+p.I], v[3+p.I:end])
    end
    error("top conditions: no start")
end
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
const STOPN = parse(Int, get(ENV, "STOPN", "1000000"))      # stop after this many solutions
if abspath(PROGRAM_FILE) == @__FILE__
    q, e, K = parse.(Int, ARGS[1:3]); ords = ARGS[4] == "-" ? Int[] : parse.(Int, split(ARGS[4], ",")); nW = parse(Int, ARGS[5]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[6]) if startswith(l, "$K ")]; ns, sd = parse.(Int, ARGS[7:8]); out = ARGS[9]; lim = parse(Float64, ARGS[10]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    IT = parse(Int, get(ENV, "IT", "200")); PAT = parse(Int, get(ENV, "PAT", "12")); p = SP(Float64, q, e, K, ords, nW, MK[1]); v = start(p, rng); sv = svdvals(ForwardDiff.jacobian(z -> eqs(p, z), v)); D = eqs(p, v; detail=true)
    @printf("order %d (K %d e %d q %d ords %s nW %d), I %d w %d, U before W %s, %d sets of marks, unknowns %d equations %d generic rank %d\n", K+e+3, K, e, q, ords, nW, p.I, D.w, p.left[end-2:end], length(MK), nun(p), length(D.r), count(sv .> 1e-10*sv[1])); flush(stdout); @assert nun(p) == length(v)
    D0w = D.w; t0 = time(); best = Float64[]; ok = 0
    for t in 1:ns
        (time()-t0 > lim || ok >= STOPN) && break
        P = withmk(p, rand(rng, MK)); f(z) = eqs(P, z); v, r = lm(f, start2(P, rng, D0w); it=IT, pat=PAT); push!(best, r); if haskey(ENV, "DIAG") && r < 1e-4; D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(f, v)); @printf("diag %.0e d %.3f a %.3f x %s s %s mn %s sv %s size %.1f\n", r, D.d, D.m[1], round.(D.x, digits=3), round.([a[2] for a in D.info], digits=3), join([@sprintf("%.0e", z) for z in D.mn], " "), join([@sprintf("%.0e", z) for z in sv[1:end]], " "), maximum(abs, v)); flush(stdout); end
        if r < 1e-10
            D = eqs(P, v; detail=true); s = [a[2] for a in D.info]; dist = mindist([0.0; 1.0; D.x; s]); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1]); dm = minimum(abs(1-D.d*z-a) for z in [D.x; s] for a in [0; D.m])
            good = dist > 1e-4 && dm > 1e-5 && .05 < abs(D.d) < 4 && abs(D.m[1]) > .02 && D.left == 0 && maximum(abs, [D.x; s; D.m]) < 20; global ok += good
            (good || length(ARGS) > 10) && (@printf("t %d r %.0e dist %.1e %.1e rank %d sv %.0e %.0e %s d %.4f a %.4f chain %s s %s size %.0f\n", t, r, dist, dm, rk, sv[1], sv[min(rk, end)], good ? "GOOD" : "-", D.d, D.m[1], round.(D.x, digits=4), round.(s, digits=4), maximum(abs, v)); flush(stdout))
            good && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$(p.I),\"nW\":$nW,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(v)),\"dist\":$dist}"); end
        end
        t % 500 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, srt(best, 8), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, good %d, best %s, %.0f s\n", length(best), ok, srt(best, 8), time()-t0)
end
