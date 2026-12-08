# nl31.jl LINFILE SEED SECONDS OUT [K]: eight tree equations in the eight hidden parameters for the linear solutions of lin31b.jl (all, or number K)
include("o31.jl"); BLAS.set_num_threads(1); setprecision(BigFloat, 300)
function sample8(rng); r(a, b) = a+(b-a)*rand(rng)
    while true; a, b = r(-.4,1.6), r(-.4,1.6); min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 && abs(6a*b-4(a+b)+3) > .05 && return [a, b, r(-.5,2), r(-.5,2), r(-.5,2), r(-3,3), r(-.5,2), r(-.5,2)]; end; end
wt(h) = max.(.1, abs.(h)); ev8(v, h, G) = try q = tree8(v, h, G, all=true); all(isfinite, q[1]) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
"residuals times a smooth factor that removes the poles at eta = 0"
function reg8(v, h::Vector{T}, G) where T; r, s, d = tree8(v, h, G, all=true); f = one(T); for e in d.b[end-16:end]; f *= e/sqrt(e^2+1e-4); end; r*f; end
function step8(v, h, G, r, s); M = ForwardDiff.jacobian(h->tree8(v, h, G)[1]./s, h); all(isfinite, M) || return nothing; w = wt(h); M = M*Diagonal(w); q = maximum(abs.(M), dims=2)[:]; any(q .== 0) && return nothing; F = svd(M./q); -w.*(F.V*((F.U'*(r./s./q))./max.(F.S, 1e-13))), F.S; end
"smallest distance of nodes that must differ"
function gap8(v, h, G); H = right31(Vector{Float64}(v), h, G); a = [0; 1; G[1][1]; 1 .- v[7]*H.c[[2; 3; 5:17]]]; minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1); end
"damped Newton: the natural test (length of the simplified Newton step decreases)"
function newton8(v, h, G; it=80)
    q = ev8(v, h, G); q === nothing && return h, Inf, Inf; r, s, dd = q; eta = dd.b[end-16:end]; minimum(abs.(eta)) > 1e-6 || return h, Inf, Inf; st = step8(v, h, G, r, s); st === nothing && return h, Inf, Inf; d, S = st; m = norm(d./wt(h)); a = min(1., .2/m)
    for k in 1:it
        ok = false
        while a > 1e-4
            y = h+a*d; q = ev8(v, y, G); if q !== nothing && (e2 = q[3].b[end-16:end]; minimum(e2./eta) > .15 && minimum(abs.(e2)) > 1e-7); t = step8(v, y, G, q[1], q[2]); if t !== nothing; mm = norm(t[1]./wt(y)); if mm < m*(1-.05a) || (mm < 1e-9 && m < 1e-9); h = y; r, s = q[1], q[2]; eta = e2; d, S = t; a = min(1., max(a*2.5, 0.)); a = min(a, .4/mm); m = mm; ok = true; break; end; end; end
            a /= 3
        end
        (!ok || m < 1e-10) && break
    end
    h, norm(r./s), m
end
if abspath(PROGRAM_FILE) == @__FILE__
    fn, seed, Tm, out = ARGS[1], parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4]; isfile(out) && error("exists"); L = [(i, cs, Float64.(v), lift(mid31(v, cs), Float64)) for (i, (cs, v)) in enumerate(readl(fn))]; length(ARGS) > 4 && (L = L[[parse(Int, ARGS[5])]]); rng = MersenneTwister(seed); io = open(out, "w"); t0 = time(); tot = runs = nz_ = 0; st = Tuple{Float64,Int}[]
    while time()-t0 < Tm
        i, cs, v, G = rand(rng, L); B = Any[]
        for q in 1:100; global tot += 1; h = sample8(rng); r = ev8(v, h, G); r === nothing && continue; d = step8(v, h, G, r[1], r[2]); d === nothing && continue; push!(B, (norm(d[1]./wt(h)), h)); end; sort!(B, by=b->b[1])
        for (s0, h) in B[1:min(4,end)]
            global runs, nz_; runs += 1; y, r, m = newton8(v, h, G); isfinite(m) && push!(st, (r < 1e-2 ? m : 9.0, i)); (m < 1e-4 && r < 1e-7) || continue; gp = gap8(v, y, G); gp > 1e-7 || continue; nz_ += 1; _, _, d = tree8(v, y, G, all=true)
            println("ZERO lin ", i, " step0 ", round(s0, sigdigits=2), " res ", round(r, sigdigits=2), " step ", round(m, sigdigits=2), " gap ", round(gp, sigdigits=2), " max b ", round(maximum(abs.(d.b)), sigdigits=3), " min b ", round(minimum(abs.(d.b)), sigdigits=2), " h ", round.(y, digits=4), " time ", round(time()-t0)); println(io, i, " ", join(y, " ")); flush(io); flush(stdout)
        end
    end
    sort!(st); println("samples ", tot, " runs ", runs, " zeros ", nz_, " smallest last steps ", [(round(a, sigdigits=2), i) for (a, i) in st[1:min(10,end)]])
end
