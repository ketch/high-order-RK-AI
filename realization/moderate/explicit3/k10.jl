# First part with K = 10 (or K = q-2), seed of order q = K+2 and its endpoint, stages S, T, H (orders K-2, K-1, K-1), T1, T2, T3 (order K), marks x1..x4 (order K+1).
#   T3 = I_x1, T2 = I_x2 + a1 I_x1 + a2 E_x1, T1 = I_x3 + c1 I_x1 + c2 E_x1 + c3 I_x2 + c4 E_x2; then I_x4 vanishes on the last element of U(K).
# Branch A: lower nodes s1, s2, s3 and h. Branch B: T has the node s1 of S and vanishes on (t-s1)q; parameters s1, s3, eta.
# julia k10.jl K A|B nstarts seed out.jsonl seconds
include("game.jl")
const SUB = parse(Int, get(ENV, "SUB", "1"))
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
"basis of U(K-1) after S, T, H"
function lower(c, q, br, p)
    Jq = J(c, q); b = tx(c, q, p[1])
    br == 'A' ? [J(c, Jq), tx(c, Jq, p[3]), tx(c, b, p[2]) .+ p[4] .* Jq] : [J(c, b), tx(c, b, p[2]), J(c, Jq) .- p[3] .* b]
end
ev(c::Ctx{T}, x) where T = basis(x, c.N, T)
in_(c, x) = vec(ev(c, x)'*c.JM)                     # I_x as a functional
function eqs(c, q, br, K, v; detail=false)
    np = br == 'A' ? 4 : 3; p = v[1:np]; x = v[np+1:np+3]; y = v[np+4:np+5]; a = v[np+6:np+7]; g = v[np+8:np+11]; E = [nrm(u) for u in lower(c, q, br, p)]
    I1, I2, I3 = in_(c, x[1]), in_(c, x[2]), in_(c, x[3]); E1, E2 = ev(c, x[1]), ev(c, x[2]); T3 = I1; T2 = I2 .+ a[1] .* I1 .+ a[2] .* E1; T1 = I3 .+ g[1] .* I1 .+ g[2] .* E1 .+ g[3] .* I2 .+ g[4] .* E2
    n1 = nrm([dot(T1, u) for u in E]); n2 = nothing; r = eltype(v)[]; s1 = sqrt(sum(dot(T1, u)^2 for u in E)+1e-14)
    for (i, u) in enumerate(E); push!(r, dot(T1, i == 2 && SUB == 1 ? E[1] : J(c, u))/s1, dot(T1, tx(c, u, y[1]))/s1); end        # SUB = 1: component with y1 != node of H
    Q = kcut(E, T1); s2 = sqrt(sum(dot(T2, u)^2 for u in Q)+1e-14); for u in Q; push!(r, dot(T2, J(c, u))/s2, dot(T2, tx(c, u, y[2]))/s2); end
    u = kcut(Q, T2)[1]; s3 = sqrt(dot(T3, u)^2+1e-14); push!(r, dot(T3, J(c, u))/s3); y3 = dot(T3, c.TM*u)/dot(T3, u)
    detail ? (r, p, x, [y; y3], (T1, T2, T3), u) : r
end
kcut(L, f) = (v = [dot(f, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L)); [nrm(L[k] .- (b*h[k]) .* H) for k in eachindex(L) if k != p])
"values of x4: roots of Ju outside the known ones, u the last element of U(K)"
function fourth(c, K, qs, x, T)
    U = seedU(c, qs, K)[K+1]; L = U; for f in (T..., ev(c, x[1]), ev(c, x[2]), ev(c, x[3])); length(L) <= 1 && break; L = cut(L, nrm(low(f, K))); end
    g(z) = dot(ev(c, z), J(c, L[1])); zs = Float64[]; G = range(-.5, 1.8, length=4000); w = g.(G)
    for i in 1:length(G)-1; if w[i]*w[i+1] < 0; a, b = G[i], G[i+1]; for _ in 1:60; m = (a+b)/2; g(a)*g(m) <= 0 ? (b = m) : (a = m); end; push!(zs, (a+b)/2); end; end
    length(L), zs
end
"functional in the span of the polynomials B with the given values"
function dual(B, w)
    G = [dot(u, v) for u in B, v in B]; a = G \ w; sum(a[i] .* B[i] for i in eachindex(B))
end
struct Prof{T}; c::Vector{T}; b::Vector{T}; t::Vector{T}; end
readprof(T, f) = (M = [parse.(T, split(l)) for l in eachline(f)]; Prof{T}([m[1] for m in M], [m[2] for m in M], [m[3] for m in M]))
"""the three sums r_i t^2, i = T1, T2, T3: r_i the row of the stage, t the h^5 errors of all stages"""
function quad(c::Ctx{T}, q, br, K, P::Prof, v; detail=false) where T
    _, p, x, y, Ts, _ = eqs(c, q, br, K, v; detail=true); S = eltype(v); n0 = length(P.c); nd = S[P.c; one(T)]; t = S[P.t; zero(T)]; one_ = integral(c, one(T), z -> one(T))
    rows = Tuple{Int,Vector{S},Vector{S}}[]; unit(i) = [j == i ? one(S) : zero(S) for j in 1:n0+1]
    push!(rows, (99, S.(ev(c, zero(T))), unit(findfirst(iszero, P.c)))); push!(rows, (K+2, S.(ev(c, one(T))), unit(n0+1)))
    for i in 0:K+1; push!(rows, (K+1-i, S.(integral(c, one(T), z -> z^i)), S[P.b .* P.c .^ i; zero(T)])); end
    e1 = zeros(T, c.N+1); e1[1] = sqrt(T(12//10)); out = S[]; dg = []                                # the polynomial 1
    function stage(H, nu, y)
        g = -(c.TM'*nu .- y .* nu); R = [(low(f, H-1), r) for (o, f, r) in rows if o >= H-1]; m0 = low(g, H-1); G = [dot(a[1], b[1]) for a in R, b in R]; a = G \ [dot(r[1], m0) for r in R]
        bad = norm(val.(m0 .- sum(a[i] .* R[i][1] for i in eachindex(R)))); mp = [sum(a[i]*(j <= length(R[i][2]) ? R[i][2][j] : zero(S)) for i in eachindex(R)) for j in eachindex(nd)]
        m = [abs(val(nd[j]-y)) < 1e-9 ? zero(S) : mp[j]/(nd[j]-y) for j in eachindex(nd)]; z = dot(nu, e1)+sum(m); tn = dot(m, t)/z; r = [-m; z]
        push!(nd, y); push!(t, tn); push!(rows, (H, nu, r)); push!(dg, (H, val(y), val(z), val(tn), bad, maximum(abs, val.(m)))); H == K && push!(out, sum(r[j]*t[j]^2 for j in eachindex(t))/sqrt(sum(abs2, r)))
    end
    Jq = J(c, q); b = tx(c, q, p[1]); B = [b, Jq, J(c, Jq), J(c, b), c.TM*b]; z0 = zero(S); o1 = one(S)
    stage(K-2, dual([Jq, b, q], [z0, z0, o1]), p[1])
    if br == 'A'; stage(K-1, dual(B, [o1, z0, z0, z0, p[2]]), p[2]); stage(K-1, dual(B, [z0, o1, z0, p[3]-p[1], -p[4]]), p[3])
    else; stage(K-1, dual(B, [z0, o1, z0, z0, z0]), p[1]); stage(K-1, dual(B, [o1, z0, p[3], z0, p[2]]), p[2]); end
    for i in 1:3; stage(K, low(Ts[i], K), y[i]); end
    detail ? (out, dg) : out
end
if abspath(PROGRAM_FILE) == @__FILE__
    K = parse(Int, ARGS[1]); br = ARGS[2][1]; ns, sd = parse.(Int, ARGS[3:4]); out = ARGS[5]; lim = parse(Float64, ARGS[6]); BLAS.set_num_threads(1)
    qs = parse(Int, get(ENV, "QS", string(K+2))); c = Ctx(Float64, K+3); U0 = seedU(c, qs, K); @assert length.(U0[K-2:K+1]) == [1,3,5,7]; q = U0[K-2][1]; np = br == 'A' ? 4 : 3; n = np+11; rng = MersenneTwister(sd); f(v) = eqs(c, q, br, K, v); t0 = time(); best = Float64[]; ok = 0
    @printf("K %d branch %s unknowns %d equations 11\n", K, br, n)
    for t in 1:ns
        time()-t0 > lim && break
        v = vcat(-.2 .+ 1.4rand(rng, np), .05 .+ .9rand(rng, 3), -.2 .+ 1.4rand(rng, 2), randn(rng, 6)); v, r = lm(f, v; it=200); push!(best, r)
        if r < 1e-10
            _, p, x, y, T, u = eqs(c, q, br, K, v; detail=true); D = mindist([0; 1; x]); nodes = br == 'A' ? [p[1:3]; y] : [p[1:2]; y]; Ds = mindist([0; 1; nodes]); good = D > 1e-3 && maximum(abs, v) < 50; global ok += good
            z = good ? fourth(c, K, qs, x, T) : (0, Float64[]); sv = svdvals(ForwardDiff.jacobian(f, v)); rk = count(sv .> 1e-9*sv[1])
            (good || ok < 3 && t < 300) && (@printf("t %d r %.0e marks %.1e nodes %.1e rank %d %s x %s lower %s y %s x4 %s size %.1f\n", t, r, D, Ds, rk, good ? "GOOD" : "-", round.(x, digits=5), round.(p, digits=4), round.(y, digits=4), (z[1], round.(z[2], digits=4)), maximum(abs, v)); flush(stdout))
            good && open(out, "a") do h; println(h, "{\"K\":$K,\"br\":\"$br\",\"v\":$(collect(v)),\"x4\":$(z[2])}"); end
        end
        t % 1000 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:6]], " "), time()-t0); flush(stdout))
    end
    @printf("end: %d starts, good %d, %.0f s\n", length(best), ok, time()-t0)
end
