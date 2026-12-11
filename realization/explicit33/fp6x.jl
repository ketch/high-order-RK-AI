# fp6x.jl: fp6.jl with the range of the random marks set by XA, XB (default .03, .97 as before)
# First parts, general (NOTES.md): seed of order q and its endpoint, free stages with orders ords (functionals by projection), then nT stages of order K in reverse order of need:
#   T_k = I_xk + sum_{i<k} (a_i I_xi + b_i E_xi), k = nT..1;  marks x_1..x_nT, and x_w, w = nT+1, a zero of Ju, u the last element of U(K).
# The coefficients a_i, b_i are eliminated (elim in game.jl). Conditions: T_k kills J U(K-1) and (t-y_k) U(K-1); quadratic conditions on the rows of order >= 2v if the seed has stage errors O(h^v) (profiles from prof.py).
# julia fp.jl q K ords nT profile|- v nprof nstarts seed out.jsonl seconds      nprof: number of profiles at h^v (the others are the new ones at h^(v+1))
include("game.jl")
const XA = parse(Float64, get(ENV, "XA", ".03")); const XB = parse(Float64, get(ENV, "XB", ".97"))      # (fp6x.jl, rk_explicit33) range of the random marks
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
ev(c, x) = basis(x, c.N, eltype(c.TM)); in_(c, x) = vec(ev(c, x)'*c.JM)
kcut(L, f) = (length(L) <= 1 && return empty(L); v = [dot(f, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p])
struct FP{T}; c::Ctx{T}; U0::Vector{Vector{Vector{T}}}; q::Int; K::Int; ords::Vector{Int}; nT::Int; nf::Int; left::Vector{Int}; pc::Vector{T}; pb::Vector{T}; pt::Vector{Vector{T}}; v::Int; np::Int; end
"profiles made orthogonal: t_i to the earlier ones, ta also to c t_i (allowed, since r (t_i t_k) = r C (t_i t_k) = 0)"
function orthprof(c, ts, np)
    out = eltype(ts)[]; mx(x) = x ./ maximum(abs, x)
    for (i, t) in enumerate(ts); B = i <= np ? out : vcat(out, [c .* u for u in out[1:np]]); if !isempty(B); M = reduce(hcat, B); for _ in 1:2; t = t .- M*(qr(M, NoPivot()) \ t); end; end; push!(out, mx(t)); end
    out
end
function FP(T, q, K, ords, nT, prof, v, np)
    c = Ctx(T, K+3); U0 = seedU(c, q, K); nf, u = nfree(length.(U0), ords); M = prof == "-" ? Vector{T}[] : [parse.(T, split(l)) for l in eachline(prof)]
    FP{T}(c, U0, q, K, ords, nT, nf, u, [m[1] for m in M], [m[2] for m in M], orthprof([m[1] for m in M], isempty(M) ? Vector{T}[] : [[m[i] for m in M] for i in 3:length(M[1])], np), v, np)
end
# NX further marks x_(nT+1).. (unknowns at the end of v), for which I_x has to vanish on what is left of U(K); then w = nT+NX+1
const PURE = parse(Int, get(ENV, "PURE", "1"))      # T_k = I_xk for k <= PURE; 2 is forced if one element of U(K-1) is left before the marks (NOTES.md, Section 4)
const NX = parse(Int, get(ENV, "NX", "0"))
nun(p::FP) = p.nf+2p.nT+NX
function start(p::FP, rng)
    f = randn(rng, p.nf); i = 0; uu = length.(p.U0); for H in p.ords; f[i+1] = -.2+1.4rand(rng); i += uu[H+1]-2uu[H]; for j in 0:H; uu[j+1] = max(0, uu[j+1]-1); end; end
    vcat(f, XA .+ (XB-XA) .* rand(rng, p.nT), -.2 .+ 1.4rand(rng, p.nT), .03 .+ .94rand(rng, NX))
end
const YMAX = parse(Float64, get(ENV, "YMAX", "1.6"))      # steps to nodes with |y-1/2| > YMAX are rejected
nodesof(p::FP, v) = (i = 0; fs = fpar(p); o = [(i += f; v[i-f+1]) for f in fs]; vcat(o, v[p.nf+1:p.nf+2p.nT]))
function eqs(p::FP{T}, v; detail=false, quad=true) where T
    S = eltype(v); for y in nodesof(p, v); abs(val(y)-.5) > YMAX && throw(DomainError(val(y), "node")); end; c = p.c; K = p.K; n = p.nT; _, U, info, last = stages(c, p.U0, p.ords, v, 0); x = v[p.nf+1:p.nf+n]; y = v[p.nf+n+1:p.nf+2n]; r = S[]; L = U[K]; jf = p.ords[end] == K-1 && length(last) == 1
    I = [low(in_(c, z), K) for z in x]; E = [low(ev(c, z), K) for z in x]; if jf; f = nrm(J(c, last[1])); L = vcat([f], indep(f, L)); end        # T_nT follows a completed level: it kills Jf
    for k in n:-1:1
        if (k == 1 || k <= PURE) && !isempty(L)          # T_1 = I_x1: I_x((t-y)v) = (x-y) I_x(v) - I_x(Jv), so y_1 = x_1 (v[..] for y_1 is not used)
            s = sqrt(sum(dot(I[k], u)^2 for u in L)+T(1e-14)); for u in L; push!(r, dot(I[k], J(c, u))/s); end; g = sum(dot(I[k], u) .* u for u in U[K+1]); push!(info, (K, x[k], g)); L = kcut(L, g); U[K+1] = kcut(U[K+1], g); continue
        end
        g, q, _ = elim(c, I[k], vcat(I[1:k-1], E[1:k-1]), L, y[k], jf && k == n); append!(r, q); g = sum(dot(g, u) .* u for u in U[K+1]); isempty(L) && (g = nrm(g)); push!(info, (K, y[k], g)); L = kcut(L, g); U[K+1] = kcut(U[K+1], g)
    end
    if NX > 0
        Le = U[K+1]; for z in E; Le = kcut(Le, nrm(z)); end
        for z in v[p.nf+2n+1:p.nf+2n+NX]; h = z^2*(1-z)^2*prod((z-a)^2 for a in x); for u in Le; push!(r, dot(ev(c, z), J(c, u))/h); end; x = [x; z]; Le = kcut(Le, nrm(low(ev(c, z), K))); end
    end
    nb = nun(p); Q = S[]; if quad && !isempty(p.pc); length(v) > nb ? rows(p, info; tau=v[nb+1:end], qe=Q) : (Q = quads(p, info)); end
    detail ? (r=r, quad=Q, x=x, info=info, U=U, f=last) : [r; Q]
end
"orthonormal basis of the complement of g in span(L), g in span(L)"
function indep(g, L)
    v = [dot(g, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p]
end
"numbers of parameters of the free stages. A stage with one parameter (its node y) has the functional f -> f'(0) for y = 0 and f'(1) for y = 1, and then all quadratic sums vanish.
Once this functional is available, it is also the only one for the one-parameter stages of the following levels, for every y. So the sums are divided by the product of 4y(1-y) over all one-parameter stages up to the present one (the equations for ta: before the present one)"
fpar(p::FP) = (u = length.(p.U0); map(p.ords) do H; f = u[H+1]-2u[H]; for j in 0:H; u[j+1] = max(0, u[j+1]-1); end; f; end)
"rows of all stages; values of the sums r (t_i t_j), r (t_i ta_j)"
function rows(p::FP{T}, info; tau=nothing, qe=nothing) where T
    c = p.c; S = eltype(info[1][3]); n0 = length(p.pc); nd = S[p.pc; one(T)]; ts = [S[t; zero(T)] for t in p.pt]; unit(i) = [j == i ? one(S) : zero(S) for j in 1:n0+1]; R = Tuple{Int,Vector{S},Vector{S}}[]
    push!(R, (99, S.(ev(c, zero(T))), unit(findfirst(iszero, p.pc)))); push!(R, (p.q, S.(ev(c, one(T))), unit(n0+1))); for i in 0:p.q-1; push!(R, (p.q-1-i, S.(integral(c, one(T), z -> z^i)), S[p.pb .* p.pc .^ i; zero(T)])); end
    e1 = zeros(T, c.N+1); e1[1] = sqrt(T(12//10)); out = []; nq = 0; np = p.np
    fs = fpar(p); for (l, (H, y, nu)) in enumerate(info)
        g = -(c.TM'*nu .- y .* nu)[1:H]; A = [(f[1:H], r) for (o, f, r) in R if o >= H-1]; M = reduce(hcat, [a[1] for a in A]); a = size(M, 2) <= H ? qr(M, NoPivot()) \ g : M'*((M*M') \ g); bad = norm(val.(M*a .- g))
        mp = zeros(S, length(nd)); for i in eachindex(A); for j in eachindex(A[i][2]); mp[j] += a[i]*A[i][2][j]; end; end
        m = [val(nd[j]) == val(y) ? zero(S) : mp[j]/(nd[j]-y) for j in eachindex(nd)]; n1 = dot(nu, e1); z = n1+sum(m)
        if tau !== nothing && H >= 2p.v                  # new stage with unknown profile values ta: sum m (t_i-ta_i) = nu(1) ta_i,  sum m (t_i-ta_i)(t_j-ta_j) = -nu(1) ta_i ta_j; no poles at z = 0 or at equal nodes
            ta = tau[nq*length(ts)+1:(nq+1)*length(ts)]; nq += 1; nn = sqrt(sum(abs2, nu)); dt = [t .- a for (t, a) in zip(ts, ta)]; nt = H >= 2p.v+1 ? length(ts) : np
            for i in eachindex(ts); push!(qe, (dot(m, dt[i])-n1*ta[i])/nn/(l <= length(fs) && fs[l] == 1 ? prod(4info[a][2]*(1-info[a][2]) for a in 1:l-1 if fs[a] == 1; init=one(y)) : one(y))); end
            pr = [(i, j) for i in 1:np for j in i:np]; H >= 2p.v+1 && append!(pr, [(i, j) for i in 1:np for j in np+1:length(ts)])
            for (i, j) in pr; push!(qe, (sum(m[k]*dt[i][k]*dt[j][k] for k in eachindex(m))+n1*ta[i]*ta[j])/nn/(l <= length(fs) && fs[l] == 1 ? prod(4info[a][2]*(1-info[a][2]) for a in 1:l if fs[a] == 1) : one(y))); end; for (t, a) in zip(ts, ta); push!(t, a); end
        else; for t in ts; push!(t, dot(m, t)/z); end; end; r = [-m; z]; push!(nd, y); push!(R, (H, nu, r)); push!(out, (H, val(y), val(z), bad, r, [t[end] for t in ts]))
    end
    out, ts
end
function quads(p::FP{T}, info) where T
    O, ts = rows(p, info); S = eltype(info[1][3]); q = S[]; np = p.np
    for (l, (H, y, z, bad, r, _)) in enumerate(O)
        nn = sqrt(sum(abs2, info[l][3])); s = NORM == 0 ? r[end]/(sqrt(sum(abs2, r))*nn) : r[end]/sqrt(r[end]^2+T(Z0)^2*nn^2)/nn
        H >= 2p.v || continue;         # times z, which removes the pole at z = 0 (with it, scaled equations have false zeros there)
        pr = [(i, j) for i in 1:np for j in i:np]; H >= 2p.v+1 && append!(pr, [(i, j) for i in 1:np for j in np+1:length(ts)])
        for (i, j) in pr; push!(q, sum(r[k]*ts[i][k]*ts[j][k] for k in eachindex(r))*s); end
    end
    q .* T(QS)
end
const NORM = parse(Int, get(ENV, "NORM", "1"))          # 1: the factor does not contain the norm of the row, which grows when nodes approach each other
const Z0 = parse(Float64, get(ENV, "Z0", "1"))
const QS = parse(Float64, get(ENV, "QSCALE", "1"))
"adds the profile values of the rows with quadratic conditions as unknowns"
extend(p::FP, v) = (O = rows(p, eqs(p, v; detail=true, quad=false).info)[1]; vcat(v, [a for o in O if o[1] >= 2p.v for a in o[6]]))
"equations per row of order H"
perrow(p::FP, H) = (n = length(p.pt); H < 2p.v ? 0 : n+p.np*(p.np+1)÷2+(H > 2p.v ? p.np*(n-p.np) : 0))
"zeros of Ju, u the last element of U(K), apart from the earlier marks"
function lastmark(p::FP, D)
    c = p.c; L = [u for u in D.U[p.K+1]]; for z in D.x; L = cut(L, nrm(low(ev(c, z), p.K))); end; length(L) == 1 || return Float64[]
    g(z) = dot(ev(c, z), J(c, L[1])); zs = Float64[]; G = range(-.5, 1.8, length=4000); w = g.(G)
    for i in 1:length(G)-1; if w[i]*w[i+1] < 0; a, b = G[i], G[i+1]; for _ in 1:60; m = (a+b)/2; g(a)*g(m) <= 0 ? (b = m) : (a = m); end; push!(zs, (a+b)/2); end; end
    filter(z -> minimum(abs.([0; 1; D.x] .- z)) > 1e-3, zs)
end
srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
const STOPN = parse(Int, get(ENV, "STOPN", "1000000"))      # stop after this many solutions
if abspath(PROGRAM_FILE) == @__FILE__
    q, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); nT = parse(Int, ARGS[4]); prof = ARGS[5]; vv, np, ns, sd = parse.(Int, ARGS[6:9]); out = ARGS[10]; lim = parse(Float64, ARGS[11]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    p = FP(Float64, q, K, ords, nT, prof, vv, np); lin(v) = eqs(p, v; quad=false); F(v) = eqs(p, v); v = start(p, rng); sv = svdvals(ForwardDiff.jacobian(F, v)); nl = length(lin(v))
    @printf("q %d K %d ords %s nT %d: U before T's %s, unknowns %d, equations %d + %d, generic rank %d\n", q, K, ords, nT, p.left, nun(p), nl, length(F(v))-nl, count(sv .> 1e-10*sv[1])); flush(stdout)
    t0 = time(); L1 = Float64[]; L2 = Float64[]; ok = 0; nlin = 0; L3 = Float64[]; nq = length(F(v))-nl; STG = haskey(ENV, "STG") ? parse.(Int, split(ENV["STG"], ",")) : collect(3:3:nq)
    for t in 1:ns
        (time()-t0 > lim || ok >= STOPN) && break
        v, r = lm(lin, start(p, rng); it=150); push!(L1, r); t in (20, 200, 2000) && (@printf("%d starts, linear part solved %d, best %s; %.0f s\n", t, nlin, srt(L1), time()-t0); flush(stdout)); r < 1e-9 || continue; x = v[p.nf+1:p.nf+nT]; NX > 0 && (x = [x; v[p.nf+2nT+1:p.nf+2nT+NX]]); (mindist([0; 1; x]) < 1e-3 || maximum(abs, v) > 40) && continue
        global nlin += 1; if nlin == 1 && !isempty(p.pc); O, _ = rows(p, eqs(p, v; detail=true).info); for o in O; @printf("  order %d node %.4f z %.1e defect %.0e t %s\n", o[1], o[2], o[3], o[4], string([@sprintf("%.1e", a) for a in o[6]])); end; println("  quadratic sums ", srt(abs.(eqs(p, v; detail=true).quad), 50)); end
        if !isempty(p.pc)
            v = extend(p, v); k = 0; for H in [p.ords; fill(p.K, p.nT)]; k += perrow(p, H); perrow(p, H) == 0 && continue; v, r = lmw(z -> F(z)[1:nl+k], v; rounds=3, it=40, pat=8, la=1e-3, tol=1e-4); r < 1e-2 || break; end; r < 1e-2 || (push!(L3, r); continue); v, r = lmw(F, v; pat=15, la=1e-3)
        end; push!(L2, r); length(L2) % 20 == 0 && (@printf("%d starts, linear %d, stopped early %d, then best %s, good %d; %.0f s\n", t, nlin, length(L3), srt(L2, 8), ok, time()-t0); flush(stdout)); if haskey(ENV, "DIAG") && r < 1e-4 && !isempty(p.pc); D = eqs(p, v; detail=true); O, _ = rows(p, D.info); @printf("diag r %.0e x %s y %s z %s t %s size %.1f\n", r, round.(D.x, digits=4), round.([o[2] for o in O], digits=4), join([@sprintf("%.0e", o[3]) for o in O], " "), join([@sprintf("%.0e", o[6][1]) for o in O], " "), maximum(abs, v)); flush(stdout); end; r < 1e-10 || continue
        D = eqs(p, v; detail=true); z = lastmark(p, D); nodes = [val(a[2]) for a in D.info]; DM = mindist([0; 1; D.x]); DN = mindist([0; 1; nodes; p.pc[2:end-1]][1:length(nodes)+2]); isempty(p.pc) || (DN = min(DN, minimum(abs(a-b) for a in p.pc for b in nodes)))
        J0 = svdvals(ForwardDiff.jacobian(F, v)); rk = count(J0 .> 1e-9*J0[1]); good = DM > 1e-3 && DN > 1e-5 && !isempty(z) && maximum(abs, v) < 60; zm = r2 = 1.0; if !isempty(p.pc); O, _ = rows(p, D.info); zm = minimum(abs(o[3])/sqrt(sum(abs2, o[5])) for o in O); r2 = norm(eqs(p, v[1:nun(p)]; detail=true).quad); end; good = good && zm > 1e-9; global ok += good
        @printf("t %d r %.0e (%.0e) z %.0e marks %.1e nodes %.1e rank %d sv %.0e %.0e %s x %s last %s y %s size %.1f\n", t, r, r2, zm, DM, DN, rk, J0[1], J0[min(rk, end)], good ? "GOOD" : "-", round.(D.x, digits=4), round.(z, digits=4), round.(nodes, digits=4), maximum(abs, v)); flush(stdout)
        good && open(out, "a") do h; println(h, "{\"q\":$q,\"K\":$K,\"ords\":[$(join(ords, ","))],\"nT\":$nT,\"NX\":$NX,\"prof\":\"$(basename(prof))\",\"vv\":$vv,\"np\":$np,\"v\":$(collect(v)),\"last\":$(z)}"); end
    end
    @printf("end: %d starts, linear %d, best %s; good %d, %.0f s\n", length(L1), nlin, srt(L2, 8), ok, time()-t0)
end
