# Second parts that start with an opening of ../explicit20to22 (15 stages, orders 7, 8, 8, 8 at the end, and a free row of order 9): U(7) = <u, b>, U(8) = <u, su, Ju, b, sb>, U(9) = <u, su, s^2 u, Ju, sJu, J^2 u, b, sb, s^2 b> (dimension 8), U(j) = sP_(j-1) for j >= 10.
# Then free stages (orders ords), nW stages of order e in reverse order of need, chain, as in sp11.jl. Top level tight (U(e-1) has nW elements before it; branch A of E5, Section 3) or loose (nW-1 elements).
# A stage of order H has u_H - 2u_(H-1) + u_(H-2) parameters: the relations between J U(H-1) and (s-x)U(H-1) are taken into account.
# julia sp12.jl openings|all e K ords nW marksfile nstarts seed out.jsonl seconds        openings: numbers in data/openings.json, e.g. 5 or 4,5
include("game.jl"); include("walk.jl"); include("prim.jl"); include("lmg.jl")
const JFB = get(ENV, "JFB", "1") == "1"; const DMAX = parse(Float64, get(ENV, "DMAX", "4")); srt(a, n=6) = join([@sprintf("%.0e", b) for b in sort(a)[1:min(end, n)]], " ")
struct SP{T}; c::Ctx{T}; U0::Vector{Matrix{T}}; op::Int; e::Int; K::Int; I::Int; ords::Vector{Int}; fs::Vector{Int}; nW::Int; tight::Bool; mk::Vector{T}; end
"data of the openings: v0 and b = (s^2 - P s + M) v0 in powers of s"
function opdata(T, k)
    t = read("data/openings.json", String); B = split(t, "\"fam\"")[2:end][k]; g(n) = parse(T, match(Regex("\"$n\": *\"([^\"]*)\""), B)[1]); v0 = parse.(T, [m[1] for m in eachmatch(r"\"([^\"]*)\"", match(r"\"v0\": *\[([^\]]*)\]", B)[1])]); v0, g("P"), g("M")
end
function orthcols(L::Vector{Vector{T}}, tol) where T; Q = Vector{T}[]; for u in L; n0 = norm(u); for _ in 1:3, l in Q; u = u .- dot(l, u) .* l; end; n = norm(u); n > tol*n0 && push!(Q, u ./ n); end; Q; end
function SP(T, op, e, K, ords, nW, mk)
    c = Ctx(T, e+3); N = c.N; mon = zeros(T, N+1, N+1); x = zeros(T, N+1); x[1] = sqrt(T(12//10)); for k in 0:N; mon[:, k+1] = x; x = c.TM*x; end; for k in 0:N, j in k+2:N+1; mon[j, k+1] = 0; end; pol(a) = mon[:, 1:length(a)]*a
    v0, P, M = opdata(T, op); JJ(a) = [zero(T); [a[i]/i for i in eachindex(a)]]; sh(a) = [zero(T); a]; pad(a, n) = [a; zeros(T, n-length(a))]; u = JJ(JJ(v0)); b = pad(sh(sh(v0)), 8) .- P .* pad(sh(v0), 8) .+ M .* pad(v0, 8)
    S7 = [u, b]; S8 = [u, sh(u), JJ(u), b, sh(b)]; S9 = [u, sh(u), sh(sh(u)), JJ(u), sh(JJ(u)), JJ(JJ(u)), b, sh(b), sh(sh(b))]; U0 = [Matrix{T}(undef, j+1, 0) for j in 0:e]; tol = T == Float64 ? 1e-9 : T(10)^-60
    for (j, L) in ((7, S7), (8, S8), (9, S9)); Q = orthcols([pol(pad(a, j+1)) for a in L], tol); @assert length(Q) == (2, 5, 8)[j-6] (j, length(Q)); U0[j+1] = reduce(hcat, [q[1:j+1] for q in Q]); end
    for j in 10:e; V = killed([basis(zero(T), N, T)], j, N, T); U0[j+1] = reduce(hcat, [q[1:j+1] for q in V]); end
    n = [size(a, 2) for a in U0]; fs = Int[]; for H in ords; f = n[H+1]-2n[H]+n[H-1]; @assert f >= 1 (H, n); push!(fs, f); for j in 0:H; n[j+1] = max(0, n[j+1]-1); end; end; @assert n[e] in (nW, nW-1) (n, nW)
    SP{T}(c, U0, op, e, K, K-length(mk), ords, fs, nW, n[e] == nW, T.(mk))
end
withmk(p::SP{T}, mk) where T = SP{T}(p.c, p.U0, p.op, p.e, p.K, p.I, p.ords, p.fs, p.nW, p.tight, T.(mk))
nun(p::SP) = 2+p.I+sum(p.fs)+(p.tight ? p.nW-2 : p.nW)                         # d, a, x, free stages, nodes y_(nW-1).. (tight: the last two follow)
start(p::SP, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I), [[-.2+1.5rand(rng); randn(rng, f-1)] for f in p.fs]..., -.2 .+ 1.5rand(rng, nun(p)-2-p.I-sum(p.fs)))
struct Wt{S}; d::S; m::Vector{S}; end
@inline function (w::Wt)(y); t = 1-w.d*y; z = t; for a in w.m; z *= t-a; end; z; end
function eqs(p::SP{T}, v::Vector{S}; detail=false) where {T,S}
    c = p.c; e, I, nW = p.e, p.I, p.nW; N1 = c.N+1; d = v[1]; .2 < val(d) < DMAX || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = v[3:2+I]; i = 2+I; TM, JM = c.TM, c.JM
    w = Wt{S}(d, m); raw = psis(c, 1/d, w, x, e+1); U = [Sub{S}(S.(a), size(a, 2), size(a, 1)) for a in p.U0]; h = Vector{S}(undef, 40); Hb = Vector{S}(undef, N1); C = Matrix{S}(undef, 40, 24); t1 = Vector{S}(undef, N1); t2 = Vector{S}(undef, N1); g = zeros(S, N1); co = Vector{S}(undef, 40); R = Matrix{S}(undef, 16, 16); co2 = Vector{S}(undef, 24)
    info = Tuple{Int,S,Vector{S}}[]; r = S[]; mn = Float64[]
    for k in 1:length(p.ords)
        H = p.ords[k]; L = U[H]; B = U[H+1]; f = p.fs[k]; xk = v[i+1]; for a in 1:H+1; s = S(T(c.G[k, 1, a])); for b in 1:f-1; s += v[i+1+b]*T(c.G[k, b+1, a]); end; g[a] = s; end; i += f
        for b in 1:B.n; co[b] = cdot(B, b, g); end
        for l in 1:L.n; u = view(L.A, :, l); tri!(t1, JM, u, H+1, H); tri!(t2, TM, u, H+1, H); @inbounds for a in 1:H; t2[a] -= xk*u[a]; end; for b in 1:B.n; C[b, l] = cdot(B, b, t1); C[b, L.n+l] = cdot(B, b, t2); end; end
        gsproj!(co, C, B.n, 2L.n, T == Float64 ? 1e-8 : 1e-40); s = zero(S); for b in 1:B.n; s += co[b]^2; end; push!(mn, sqrt(val(s))); s = 1/sqrt(s); @inbounds for a in 1:H+1; z = zero(S); for b in 1:B.n; z += B.A[a, b]*co[b]; end; g[a] = s*z; end
        detail && push!(info, (H, xk, [a <= H+1 ? g[a] : zero(S) for a in 1:N1])); for j in 0:H; U[j+1].n > 0 && fcut!(U[j+1], g, h, Hb); end
    end
    ny = p.tight ? nW-2 : nW; y = p.tight ? [zeros(S, 2); v[i+1:i+ny]] : v[i+1:i+ny]; i += ny; L = U[e]; Le = U[e+1]; psi = [nrmf(q, e+2, N1) for q in raw]; PJ = Vector{S}[nrmf(k == 1 ? psi[1] : trit!(t1, JM, psi[k], e+1, e+2), e+1, N1) for k in 1:nW]
    F0 = U[e-1]; jf = p.tight && F0.n == 1 && JFB; Jf = zeros(S, N1); if jf; tri!(Jf, JM, view(F0.A, :, 1), e, e-1); Jf = nrmf(Jf, e, N1); end        # one element f of U(e-2) is left: the second top stage W has to satisfy W(Jf) = 0 (NOTES.md, Section 8)
    for k in nW-1:-1:(p.tight ? 2 : 0)
        B = k == 0 ? [PJ[1]] : vcat([PJ[k+1]], PJ[1:k], psi[2:k]); n = length(B)-1; mm = L.n; yk = y[k+1]; W = zeros(S, N1)
        if mm == 0; W .= B[1]
        else
            jk = jf && k == nW-2; if jk; for l in 1:mm; h[l] = cdot(L, l, Jf); end; z = zero(S); for l in 1:mm; z += h[l]^2; end; push!(mn, sqrt(val(z))); h[1] += val(h[1]) >= 0 ? 1 : -1; b0 = zero(S); for l in 1:mm; b0 += h[l]^2; end; b0 = 2/b0; for a in 1:L.d; z = zero(S); for l in 1:mm; z += L.A[a, l]*h[l]; end; z *= b0; for l in 1:mm; L.A[a, l] -= z*h[l]; end; end; end
            for l in 1:mm; u = view(L.A, :, l); tri!(t1, JM, u, e+1, e); if jk && l == 1; for a in 1:e; t2[a] = u[a]; end; t2[e+1] = zero(S); else; tri!(t2, TM, u, e+1, e); @inbounds for a in 1:e; t2[a] -= yk*u[a]; end; end; for b in 0:n; s = dt(B[b+1], t1, e+1); z = dt(B[b+1], t2, e+1); if b == 0; co[l] = s; co[mm+l] = z; else; C[l, b] = s; C[mm+l, b] = z; end; end; end
            @assert n <= 2mm; n > 0 && lsq!(co2, C, co, 2mm, n, R); @inbounds for a in 1:e+1; s = B[1][a]; for b in 1:n; s += co2[b]*B[b+1][a]; end; W[a] = s; end
            s = S(T(1e-14)); for l in 1:mm; s += cdot(L, l, W)^2; end; s = 1/sqrt(s); for l in 1:2mm; push!(r, co[l]*s); end; W .*= s; push!(mn, 1/val(s))
        end; detail && push!(info, (e, yk, W)); L.n > 0 && fcut!(L, W, h, Hb); fcut!(Le, W, h, Hb)
    end
    if p.tight
        @assert L.n == 2; P = zeros(S, N1); trit!(P, JM, raw[2], e+1, e+2); q0 = copy(raw[1]); for a in e+2:N1; q0[a] = zero(S); end; u1, u2 = L.A[:, 1], L.A[:, 2]
        a1 = dt(P, u1, e); a2 = dt(P, u2, e); sa = sqrt(a1^2+a2^2); for u in (u1, u2); tri!(t1, JM, u, e+1, e); push!(r, dt(P, t1, e+1)/sa); end; push!(mn, val(sa)/norm(val.(P))); f = (a1 .* u2 .- a2 .* u1) ./ sa; f2 = (a1 .* u1 .+ a2 .* u2) ./ sa; z0 = dt(q0, f, e)
        tri!(t1, JM, f, e+1, e); push!(r, dt(raw[1], t1, e+1)/sqrt(z0^2+T(1e-14)*sum(abs2, q0))); push!(mn, abs(val(z0))/norm(val.(q0)))
        if detail; tri!(t1, JM, f2, e+1, e); tri!(t2, TM, f, e+1, e); push!(info, (e, x[1]+dt(raw[1], t1, e+1)/dt(raw[2], t1, e+1), nrmf(P, e+1, N1))); push!(info, (e, dt(raw[1], t2, e+1)/z0, nrmf(q0, e+1, N1))); end; fcut!(Le, P, h, Hb); fcut!(Le, q0, h, Hb)
    end; w0 = Le.n
    for k in 1:I
        Le.n == 0 && break; if k >= nW; s = S(T(1e-14)); for l in 1:Le.n; s += cdot(Le, l, psi[k+1])^2; end; s = 1/sqrt(s); push!(mn, 1/val(s)); for l in 1:Le.n; tri!(t1, JM, view(Le.A, :, l), e+2, e+1); push!(r, dt(psi[k+1], t1, e+2)*s); end; end; fcut!(Le, psi[k+1], h, Hb)
    end
    detail ? (r=r, d=d, m=m, x=x, info=info, w=w0, mn=mn, left=Le.n) : r
end
const STOPN = parse(Int, get(ENV, "STOPN", "1000000"))
function main()
    ops = ARGS[1] == "all" ? collect(1:6) : parse.(Int, split(ARGS[1], ",")); e, K = parse.(Int, ARGS[2:3]); ords = parse.(Int, split(ARGS[4], ",")); nW = parse(Int, ARGS[5]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[6]) if startswith(l, "$K ")]; ns, sd = parse.(Int, ARGS[7:8]); out = ARGS[9]; lim = parse(Float64, ARGS[10]); BLAS.set_num_threads(1); rng = MersenneTwister(sd)
    IT, PAT, PAT2 = [parse(Int, get(ENV, a, b)) for (a, b) in (("IT", "200"), ("PAT", "12"), ("PAT2", "100"))]; R1 = parse(Float64, get(ENV, "R1", "3e-3")); ps = [SP(Float64, o, e, K, ords, nW, MK[1]) for o in ops]; p = ps[1]; v = start(p, rng); D = eqs(p, v; detail=true); sv = svdvals(ForwardDiff.jacobian(z -> eqs(p, z), v))
    @printf("order %d (K %d e %d ords %s nW %d %s), stages of the second part before the chain %d, I %d w %d left %d, parameters %s, unknowns %d equations %d generic rank %d, openings %s\n", K+e+3, K, e, ords, nW, p.tight ? "tight" : "loose", 15+length(ords)+nW, p.I, D.w, D.left, p.fs, length(v), length(D.r), count(sv .> 1e-10*sv[1]), ops); flush(stdout); t0 = time(); best = Float64[]; ok = 0; n2 = 0
    for t in 1:ns
        (time()-t0 > lim || ok >= STOPN) && break; P = withmk(rand(rng, ps), rand(rng, MK)); f(z) = eqs(P, z); v, r = lmg(f, start(P, rng); it=IT, pat=PAT, geo=false); if 1e-12 < r < R1; n2 += 1; v, r = lmg(f, v; it=1000, pat=PAT2, la=1e-3, geo=false); end; push!(best, r)
        if r < 1e-10
            D = eqs(P, v; detail=true); good = isgood(D); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1]); pr(m) = (a = admis(D); @printf("%s t %d opening %d r %.0e dist %.1e %.1e rank %d sv %.0e mn %.0e d %.4f a %.4f chain %s s %s; %.0f s\n", m, t, P.op, r, a..., rk, sv[rk]/sv[1], minimum(abs, D.mn), D.d, D.m[1], round.(D.x, digits=4), round.([z[2] for z in D.info], digits=4), time()-t0); flush(stdout)); pr(good ? "GOOD" : "zero")
            if !good && D.left == 0 && rk < length(v); v, acc = improve(P, f, v, rk, rng, 200); v, r = lm(f, v; it=20); D = eqs(P, v; detail=true); good = isgood(D) && r < 1e-9; pr("   $acc moves "*(good ? "GOOD" : "-")); end; ok += good
            good && open(out, "a") do h; println(h, "{\"op\":$(P.op),\"e\":$e,\"K\":$K,\"I\":$(p.I),\"nW\":$nW,\"ords\":[$(join(ords, ","))],\"mk\":$(P.mk),\"v\":$(collect(v))}"); end
        end
        t % 500 == 0 && (@printf("%d starts, second round %d, good %d, best %s, %.0f s\n", t, n2, ok, srt(best, 8), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, second round %d, good %d, best %s, %.0f s\n", length(best), n2, ok, srt(best, 8), time()-t0)
end
abspath(PROGRAM_FILE) == @__FILE__() && main()
