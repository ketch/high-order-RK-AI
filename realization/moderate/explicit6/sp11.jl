# Second parts with a tight top level (../explicit5/sp5.jl), further reduced (NOTES.md, Section 5): the last free stage (order e-1, functional g) and the first stage of the top level (W, node y) are solved together:
#   W J = 0 on S = U(e-1) before g (linear in the coefficients of W), g = W(t-y) on S, node of g from g((t-y')f) = 0, f the last element of U(e-2).
# fast.jl: fast evaluation (SLOW=1 uses the first version of the equations, eqs_slow). Arguments and environment as for sp9.jl. ords contains the eliminated stage (its order must be e-1). The vector v differs from that of sp5.jl: use sp10hp.jl.
include("game.jl")
include("walk.jl")
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
kcut(L, f) = (length(L) <= 1 && return empty(L); v = [dot(f, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p])
struct SP{T}; c::Ctx{T}; U0::Vector{Vector{Vector{T}}}; q::Int; e::Int; K::Int; I::Int; ords::Vector{Int}; nW::Int; nf::Int; left::Vector{Int}; mk::Vector{T}; end
SP(T, q, e, K, ords, nW, mk) = (c = Ctx(T, e+3); U0 = seedU(c, q, e); a = nfree(length.(U0), ords); SP{T}(c, U0, q, e, K, K-length(mk), ords, nW, a[1], a[2], T.(mk)))
withmk(p::SP{T}, mk) where T = SP{T}(p.c, p.U0, p.q, p.e, p.K, p.I, p.ords, p.nW, p.nf, p.left, T.(mk))
flast(p::SP) = (u = length.(p.U0); f = 0; for H in p.ords; f = u[H+1]-2u[H]; for j in 0:H; u[j+1] = max(0, u[j+1]-1); end; end; f)        # parameters of the last free stage
nun(p::SP) = 2+p.I+p.nf-flast(p)+(p.nW-2)+(p.nW-4)      # d, a, x, free stages but the last, y_2..y_(nW-1), coefficients of the first W
const SAMEY = get(ENV, "SAMEY", "0") == "1"      # 1: first W-stage has the node of the last free stage of order e-1 and its multiplication row vanishes there (branch y = y_r)
function start(p::SP, rng)
    f = randn(rng, p.nf); i = 0; uu = length.(p.U0); for H in p.ords; f[i+1] = -.2+1.4rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
    vcat(.45+.6rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I), f[1:end-flast(p)], -.2 .+ 1.4rand(rng, p.nW-2), randn(rng, p.nW-4))
end
function indep(g, L)
    v = [dot(g, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p]
end
"functionals f -> integral over [0,h] of w(y) (y-x_(k+1))..(y-x_I) f(y) dy on P_j, k = 0..I; the basis is evaluated once"
function psis(c::Ctx{T}, h::S, w, x, j) where {T,S}
    I = length(x); n = length(c.gx); R = [zeros(S, c.N+1) for _ in 0:I]
    for q in 1:n; y = c.gx[q]*h; b = basis(y, c.N, T); z = c.gw[q]*h*w(y); for k in I:-1:0; r = R[k+1]; @inbounds for a in 1:j+1; r[a] += z*b[a]; end; k > 0 && (z *= y-x[k]); end; end
    R
end
const DMAX = parse(Float64, get(ENV, "DMAX", "4"))       # steps to larger d are rejected
function eqs_slow(p::SP{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I, nW = p.e, p.I, p.nW; d = v[1]; .2 < val(d) < DMAX || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = v[3:2+I]; i = 2+I
    w(y) = (1-d*y)*prod(1-d*y-a for a in m); raw = psis(c, 1/d, w, x, e+1); psi = nrm.(raw); PJ = [nrm(low(k == 1 ? psi[1] : vec(psi[k]'*c.JM), e)) for k in 1:nW]
    @assert p.ords[end] == e-1; i, U, info, last = stages(c, p.U0, p.ords[1:end-1], v, i); y = [zeros(S, 2); v[i+1:i+nW-2]]; i += nW-2; r = S[]; mn = T[]; F0 = U[e-1]; S6 = U[e]; @assert length(F0) == 1 && length(S6) == nW+1
    k = nW-1; B = vcat([PJ[k+1]], PJ[1:k], [low(psi[j+1], e) for j in 1:k-1]); nb = length(B); M = S[dot(b, J(c, u)) for b in B, u in S6]; h = S.(T.(c.G[30, 1, 1:nb])); for a in 1:nW-4; h = h .+ v[i+a] .* T.(c.G[30, a+1, 1:nb]); end; i += nW-4
    for _ in 1:2; h = h .- M*(qr(M, NoPivot()) \ h); end; W = sum(h[a] .* B[a] for a in 1:nb); yk = y[k+1]; g1 = nrm(sum(dot(W, tx(c, u, yk)) .* u for u in S6)); gf = dot(g1, F0[1]); push!(info, (e-1, dot(g1, c.TM*F0[1])/gf, g1)); push!(mn, val(gf)); L = cut(S6, g1); Le = U[e+1]
    s = sqrt(sum(dot(W, u)^2 for u in L)+T(1e-14)*sum(abs2, W)); W = W ./ s; push!(mn, val(s)/norm(val.(h))); push!(info, (e, yk, W)); L = kcut(L, W); Le = kcut(Le, W)
    for k in nW-2:-1:2
        g, q, s = elim(c, PJ[k+1], vcat(PJ[1:k], [low(psi[j+1], e) for j in 1:k-1]), L, y[k+1], false); append!(r, q); push!(mn, val(s)); push!(info, (e, y[k+1], g)); L = kcut(L, g); Le = kcut(Le, g)
    end
    @assert length(L) == 2
    P = low(vec(raw[2]'*c.JM), e); q0 = low(raw[1], e); a = [dot(P, u) for u in L]; sa = sqrt(sum(abs2, a)); n1 = sa; for u in L; push!(r, dot(P, J(c, u))/n1); end; push!(mn, val(sa/norm(P)))
    f = (a[1] .* L[2] .- a[2] .* L[1]) ./ sa; f2 = (a[1] .* L[1] .+ a[2] .* L[2]) ./ sa; z0 = dot(q0, f); push!(r, dot(raw[1], J(c, f))/sqrt(z0^2+T(1e-14)*sum(abs2, q0))); push!(mn, val(z0/norm(q0)))
    y1 = x[1]+dot(raw[1], J(c, f2))/dot(raw[2], J(c, f2)); y0 = dot(raw[1], c.TM*f)/z0; push!(info, (e, y1, nrm(P))); push!(info, (e, y0, nrm(q0))); for g in (P, q0); Le = kcut(Le, nrm(g)); end
    w0 = length(Le); for k in 1:I; isempty(Le) && break; if k >= nW; s = sqrt(sum(dot(psi[k+1], u)^2 for u in Le)+T(1e-14)); push!(mn, val(s)); for u in Le; push!(r, dot(psi[k+1], J(c, u))/s); end; end; Le = kcut(Le, nrm(low(psi[k+1], e))); end
    detail ? (r=r, d=d, m=m, x=x, info=info, w=w0, mn=mn, left=length(Le)) : r
end
include("fast.jl")
const SLOW = get(ENV, "SLOW", "0") == "1"
eqs(p::SP, v; detail=false) = SLOW ? eqs_slow(p, v; detail=detail) : eqf(p, v; detail=detail)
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
"Levenberg-Marquardt in the scaled variables v ./ w with geodesic acceleration (second directional derivative by a difference quotient); dependent equations do no harm"
function lmg(f, v; it=200, tol=1e-12, wmin=.2, la=1e-2, pat=12, geo=true, fac=.95)
    r = safe(f, v); r === nothing && return v, Inf; n = norm(r); slow = 0; n < tol && return v, n
    for k in 1:it
        M = try ForwardDiff.jacobian(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, n; w = max.(wmin, abs.(v)); A = M*Diagonal(w); F = svd(A); ur = F.U'*r; done = false
        for q in 1:12
            D = F.S ./ (F.S.^2 .+ la*n); s = -(F.V*(D .* ur)); m = maximum(abs, s); m > .5 && (s *= .5/m)
            if geo
                h = .1; t = safe(f, v .+ h .* w .* s); t === nothing && (la = max(la*6, 1e-10); continue); acc = (2/h) .* ((t .- r) ./ h .- A*s); a = -.5 .* (F.V*(D .* (F.U'*acc))); if 2norm(a) > .75norm(s); la = max(la*4, 1e-10); q < 12 && continue; else; s = s .+ a; end
            end
            t = safe(f, v .+ w .* s); nn = t === nothing ? Inf : norm(t)
            if nn < n; slow = nn > fac*n ? slow+1 : 0; v = v .+ w .* s; r = t; n = nn; la = max(la/5, 1e-14); done = true; break; end
            la = max(la*6, 1e-10)
        end
        (!done || slow > pat || maximum(abs, v) > 60 || n < tol) && break
    end
    v, n
end
const CH = haskey(ENV, "CHAIN") ? [parse.(Float64, split(l)) for l in eachline(ENV["CHAIN"])] : Vector{Float64}[]        # CHAIN=file: starting values of d, a, x from topwalk.jl
const GEO = get(ENV, "GEO", "1") == "1"; const R1 = parse(Float64, get(ENV, "R1", "1e-3")); const PAT2 = parse(Int, get(ENV, "PAT2", "100"))
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
const STOPN = parse(Int, get(ENV, "STOPN", "1000000"))      # stop after this many solutions
if abspath(PROGRAM_FILE) == @__FILE__
    q, e, K = parse.(Int, ARGS[1:3]); ords = ARGS[4] == "-" ? Int[] : parse.(Int, split(ARGS[4], ",")); nW = parse(Int, ARGS[5]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[6]) if startswith(l, "$K ")]; ns, sd = parse.(Int, ARGS[7:8]); out = ARGS[9]; lim = parse(Float64, ARGS[10]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    IT = parse(Int, get(ENV, "IT", "200")); PAT = parse(Int, get(ENV, "PAT", "12")); p = SP(Float64, q, e, K, ords, nW, MK[1]); v = start(p, rng); sv = svdvals(ForwardDiff.jacobian(z -> eqs(p, z), v)); D = eqs(p, v; detail=true)
    @printf("order %d (K %d e %d q %d ords %s nW %d), I %d w %d, U before W %s, %d sets of marks, unknowns %d equations %d generic rank %d\n", K+e+3, K, e, q, ords, nW, p.I, D.w, p.left[end-2:end], length(MK), nun(p), length(D.r), count(sv .> 1e-10*sv[1])); flush(stdout); @assert nun(p) == length(v)
    t0 = time(); best = Float64[]; ok = 0; n2 = 0
    for t in 1:ns
        (time()-t0 > lim || ok >= STOPN) && break
        if isempty(CH); P = withmk(p, rand(rng, MK)); s0 = start2(P, rng, p.left[end]-nW); else; l0 = rand(rng, CH); P = withmk(p, MK[Int(l0[1])]); s0 = start(P, rng); s0[1:2+p.I] = l0[2:end]; end; f(z) = eqs(P, z); v, r = lmg(f, s0; it=IT, pat=PAT, geo=GEO); if 1e-12 < r < R1; global n2 += 1; v, r = lmg(f, v; it=1000, pat=PAT2, la=1e-3, geo=GEO); end; push!(best, r); if haskey(ENV, "DIAG") && r < 1e-4; D = eqs(P, v; detail=true); sv = svdvals(ForwardDiff.jacobian(f, v)); @printf("diag %.0e d %.3f a %.3f x %s s %s mn %s sv %s size %.1f\n", r, D.d, D.m[1], round.(D.x, digits=3), round.([a[2] for a in D.info], digits=3), join([@sprintf("%.0e", z) for z in D.mn], " "), join([@sprintf("%.0e", z) for z in sv[1:end]], " "), maximum(abs, v)); flush(stdout); end
        if r < 1e-10
            st(v) = (D_ = eqs(P, v; detail=true); (D_, [a[2] for a in D_.info], admis(D_)..., isgood(D_))); D, s, dist, dm, good = st(v); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1])
            if !good && D.left == 0 && rk < length(v); @printf("zero at t %d r %.0e dist %.1e %.1e rank %d sv %.0e d %.4f a %.4f chain %s s %s\n", t, r, dist, dm, rk, sv[rk]/sv[1], D.d, D.m[1], round.(D.x, digits=4), round.(s, digits=4)); v, acc = improve(P, f, v, rk, rng, 300); v, r = lm(f, v; it=20); D, s, dist, dm, good = st(v); println("   $acc moves, then dist ", dist, " ", dm, "; residual $r"); flush(stdout); good = good && r < 1e-9; sv = svdvals(ForwardDiff.jacobian(f, v)); end; global ok += good
            (good || length(ARGS) > 10) && (@printf("t %d r %.0e dist %.1e %.1e rank %d sv %.0e %.0e %s d %.4f a %.4f chain %s s %s size %.0f\n", t, r, dist, dm, rk, sv[1], sv[min(rk, end)], good ? "GOOD" : "-", D.d, D.m[1], round.(D.x, digits=4), round.(s, digits=4), maximum(abs, v)); flush(stdout))
            good && open(out, "a") do h; println(h, "{\"q\":$q,\"e\":$e,\"K\":$K,\"I\":$(p.I),\"nW\":$nW,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(v)),\"dist\":$dist}"); end
        end
        t % 500 == 0 && (@printf("%d starts, second round %d, good %d, best %s, %.0f s\n", t, n2, ok, srt(best, 8), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, second round %d, good %d, best %s, %.0f s\n", length(best), n2, ok, srt(best, 8), time()-t0)
end
