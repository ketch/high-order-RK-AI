# Second parts that start with the end I alpha (11 stages, checks/order14_nonlinear/CHECK.md, Section 2, unit c = 1) instead of a seed of order q.   NOTES.md, Section 3.
# Unknowns v = [D, d, marks (K = 9: four; otherwise the scale a), x_1..x_I, then for each free stage its node and coefficients]. The functionals of the free stages are obtained by projection.
# Equations: psi p_0 kills U(e); psi p_i J kills what is left of U(e) after i-1 chain stages (in an invariant form, see resid).
# julia ia.jl e K ords nstarts seed out.jsonl seconds
include("game.jl")
low(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
const IT = parse(Int, get(ENV, "IT", "300")); const NRM = parse(Int, get(ENV, "NRM", "0")); const PAT = parse(Int, get(ENV, "PAT", "15"))
struct IA{T}; c::Ctx{T}; mon::Matrix{T}; minv::Matrix{T}; V::Vector{Vector{Vector{T}}}; e::Int; K::Int; I::Int; ords::Vector{Int}; ex::Vector{Int}; mk::Vector{T}; nm::Int; end
"functional on the basis from its values on t^0..t^N"
fun(p, m) = p.minv*m
function nums(ords)                      # number of coefficients besides the node (formula of count2.py)
    u = [0,0,0,0,0,3,6,8,9,10,11,12,13,14]; ex = Int[]
    for (k, j) in enumerate(ords); push!(ex, u[j]-2*u[j-1]+(j > 2 ? u[j-2] : 0)+(k == 1 && j == 7 ? 1 : 0)-1); for i in 1:j; u[i] = max(0, u[i]-1); end; end
    ex, u
end
function IA(T, e, K, ords, mk)
    c = Ctx(T, e+3); N = c.N; mon = zeros(T, N+1, N+1); x = zeros(T, N+1); x[1] = sqrt(T(12//10)); for k in 0:N; mon[:, k+1] = x; x = c.TM*x; end
    for k in 0:N, j in k+2:N+1; mon[j, k+1] = 0; end
    V = [j < 8 && j != 7 ? Vector{T}[] : killed([basis(zero(T), N, T)], j, N, T) for j in 0:e]; nm = K == 9 ? 4 : 1; g = K == 9 ? 5 : length(mk)+2
    IA{T}(c, mon, inv(mon'), V, e, K, K+2-g, ords, nums(ords)[1], T.(mk), nm)
end
nun(p::IA) = 2+p.nm+p.I+sum(p.ex)+length(p.ords)
orthn(L) = (Q = empty(L); for u in L; for r in 1:2, l in Q; u = u .- dot(l, u) .* l; end; push!(Q, nrm(u)); end; Q)
function opening(p::IA{T}, D::S) where {T,S}
    N = p.c.N; e = -12*(D+1); pol(a) = p.mon[:, 1:length(a)]*a; z = zero(D); o = one(D); v0 = [z, o, z, e/6, -e/6, e/20]; om = [z; [v0[i]/i for i in eachindex(v0)]]; g = 12D*(D+1)
    m = S[k*(k-1)*(k-2)+(k == 3 ? 6D : z)+(k == 1 ? g : z) for k in 0:N]; nu = fun(p, m); U = [Vector{S}[S.(u) for u in L] for L in p.V]; U[7] = orthn([pol(v0), pol([z; v0]), pol(om)]); U[8] = cut(U[8], nrm(low(nu, 7))); U
end
function resid(p::IA{T}, v; detail=false) where T
    S = eltype(v); c = p.c; e, I = p.e, p.I; D, d = v[1], v[2]; i = 2; m = p.nm == 1 ? [v[3]; v[3] .* p.mk] : v[3:6]; i += p.nm; x = v[i+1:i+I]; i += I
    U = opening(p, D); info = Tuple{Int,S,Vector{S}}[]; mn = T[]
    for (k, H) in enumerate(p.ords)
        L = U[H]; y = v[i+1]; g = S.(T.(c.G[k, 1, :])); for a in 1:p.ex[k]; g = g .+ v[i+1+a] .* T.(c.G[k, a+1, :]); end
        i += 1+p.ex[k]; g = low(g, H); C = vcat([J(c, u) for u in L], [tx(c, u, y) for u in L]); g = proj(g, C); s = sqrt(sum(dot(g, u)^2 for u in U[H+1])); g = g ./ s; push!(info, (H, y, g)); push!(mn, isempty(L) ? 1.0 : sqrt(sum(val(dot(g, u))^2 for u in L)))
        for j in 6:H; isempty(U[j+1]) || (U[j+1] = cut(U[j+1], low(g, j))); end
    end
    w(y) = (1-d*y)*prod(1-d*y-a for a in m); r = S[]; L = U[e+1]; w0 = length(L)
    # invariant form: with l_i = p_0/(t-x_i)/(value at x_i) for i <= w (the other chain nodes act as marks), psi l_i J = sum_k E_ik psi l_k on U(e), psi p_0 = sum c_i psi l_i on U(e).
    # The chain exists if c = 0 and E_ik = 0 for k >= i.
    q0(y) = w(y)*prod(y-x[u] for u in w0+1:I; init=one(d)); fs = [integral(c, 1/d, y -> q0(y)*prod((y-x[u])/(x[i]-x[u]) for u in 1:w0 if u != i; init=one(d))) for i in 1:w0]; f0 = integral(c, 1/d, y -> q0(y)*prod(y-x[u] for u in 1:w0))
    NN = S[dot(low(f, e), u) for f in fs, u in L]; KK = S[dot(low(f, e+1), J(c, u)) for f in fs, u in L]; c0 = S[dot(low(f0, e), u) for u in L]; X = [KK; c0']/lu(NN)
    lw = sqrt(sum(abs2, X[i, k] for i in 1:w0 for k in 1:w0)); nl = NRM == 1 ? inv(lw) : NRM == 2 ? inv(sqrt(lw*one(d)/d*0.1)) : one(d)*3               # normalization of E (attractor E -> 0)
    for i in 1:w0; push!(r, X[w0+1, i]/prod(x[i]-x[u] for u in 1:w0 if u != i; init=one(d))*(NRM > 0 ? d : 1)); for k in i:w0; push!(r, nl*X[i, k]); end; end
    psi = detail ? [nrm(low(integral(c, 1/d, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))), e+1)) for k in 0:I] : Vector{S}[]
    if detail; for k in 1:I; isempty(L) && break; f = nrm(low(psi[k+1], e)); push!(mn, sqrt(sum(val(dot(f, u))^2 for u in L))); L = cut(L, f); end; end
    detail ? (r=r, D=D, d=d, m=m, x=x, info=info, psi=psi, w=w0, mn=mn, left=length.(U)) : r
end
function start(p::IA, rng)
    s = .8+.8rand(rng); v = vcat(-2+3rand(rng), .3+1.0rand(rng), p.nm == 1 ? [.3+.65rand(rng)] : .1 .+ .9rand(rng, 4)); v = vcat(v, (1 .- (-.1 .+ 1.2rand(rng, p.I))) ./ v[2])
    for k in eachindex(p.ords); v = vcat(v, -.2+1.6rand(rng)*s, randn(rng, p.ex[k])); end; v
end
marksets(K) = K == 9 ? [Float64[]] : [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "$K ")]
if abspath(PROGRAM_FILE) == @__FILE__
    function main()
        e, K = parse.(Int, ARGS[1:2]); ords = parse.(Int, split(ARGS[3], ",")); ns, sd = parse.(Int, ARGS[4:5]); out = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1); rng = MersenneTwister(sd); MK = marksets(K)
        p = IA(Float64, e, K, ords, MK[1]); rk = 0; F0 = Dict(7=>18, 8=>22, 9=>26, 10=>30, 11=>36)
        for t in 1:4; sv = svdvals(ForwardDiff.jacobian(z -> resid(p, z), start(p, rng))); rk = max(rk, count(sv .> 1e-9*sv[1])); end
        E = resid(p, start(p, rng); detail=true); @printf("order %d stages %d e %d K %d I %d w %d ords %s coefficients %s unknowns %d equations %d generic rank %d left %s\n", K+e+3, F0[K]+p.I+11+length(ords), e, K, p.I, E.w, ords, p.ex, nun(p), length(E.r), rk, E.left); flush(stdout); best = Float64[]; ok = 0; t0 = time()
        for t in 1:ns
            time()-t0 > lim && break
            P = IA{Float64}(p.c, p.mon, p.minv, p.V, e, K, p.I, ords, p.ex, rand(rng, MK), p.nm); f(z) = resid(P, z); v, r = lm(f, start(P, rng); it=IT, pat=PAT); push!(best, r)
            if r < 1e-10
                E = resid(P, v; detail=true); s = [a[2] for a in E.info]; dist = mindist([0.0; 1.0; E.x; s]); mm = minimum(E.mn); sv = svdvals(ForwardDiff.jacobian(f, v))
                good = dist > 1e-4 && mindist([0.0; E.m]) > 1e-3 && .05 < abs(E.d) < 6 && mm > 1e-9 && abs(E.D) > 1e-3 && abs(E.D+1) > 1e-3; ok += good
                (good || length(ARGS) > 7) && (@printf("t %d r %.0e dist %.1e cut %.1e rank %d %s D %.4f d %.4f marks %s chain %s s %s\n", t, r, dist, mm, count(sv .> 1e-9*sv[1]), good ? "GOOD" : "-", E.D, E.d, round.(E.m, digits=3), round.(E.x, digits=3), round.(s, digits=3)); flush(stdout))
                good && open(out, "a") do h; println(h, "{\"e\":$e,\"K\":$K,\"I\":$(p.I),\"ords\":[$(join(ords, ","))],\"mk\":[$(join(P.mk, ","))],\"v\":[$(join(v, ","))],\"dist\":$dist}"); end
            end
            t % 100 == 0 && (@printf("%d starts, good %d, best %s, %.0f s\n", t, ok, join([@sprintf("%.0e", b) for b in sort(best)[1:6]], " "), time()-t0); flush(stdout))
        end
        @printf("end: %d starts, good %d, best %s, %.0f s\n", length(best), ok, join([@sprintf("%.0e", b) for b in sort(best)[1:min(end, 8)]], " "), time()-t0)
    end
    main()
end
