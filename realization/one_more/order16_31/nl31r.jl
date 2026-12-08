# nl31r.jl LINFILE SEED SECONDS OUT [SG]: (SG: only starts that violate the sign condition by at most SG) seven tree equations in r2, r3, x6, x8, x10, w', w'' (th eliminated, see red8.jl), affine-invariant damped Newton; then th from the last equation
include("red8.jl")
full(k::Vector{T}, th=T(0.3)) where T = T[k[1:5]; th; k[6:7]]
function f7(v, k::Vector{T}, G) where T
    p = parts(v, full(k), G); D = sum.(p.D); S = sum.(p.S); a, b = p.de; n = sqrt(val(a)^2+val(b)^2); a /= n; b /= n; sD = [sum(abs.(val.(q))) for q in p.D]; sS = maximum(sum(abs.(val.(q))) for q in p.S); sT = sqrt(sum(val(p.T[i])^2 for i in 1:2))
    T[p.T; D; b*S[1]-a*S[2]; b*S[2]-a*S[3]], [sum(abs.(val.(q))) for q in (p.E1[1], p.E1[2])], sD, sS, p
end
function ev7(v, k, G); try r, a, b, c, p = f7(v, k, G); all(isfinite, r) || return nothing; s = [a; b; c; c]; e = [p.eta[[1:3; 6:17]]; p.eta[4]+p.eta[5]]; M = ForwardDiff.jacobian(k->f7(v, k, G)[1], k); all(isfinite, M) || return nothing; w = wt(k); M = M*Diagonal(w); q = vec(maximum(abs.(M), dims=2)); any(q .== 0) && return nothing; F = svd(M./q); (d = -w.*(F.V*((F.U'*(r./q))./max.(F.S, 1e-13))), rel = maximum(abs.(r)./s), e = e, sv = F.S[end]) catch x; x isa ERRS ? nothing : rethrow() end; end
function newton7(v, k, G; it=100, q=ev7(v, k, G))
    q === nothing && return k, Inf, Inf; m = norm(q.d./wt(k)); a = min(1., .2/m)
    for _ in 1:it
        ok = false
        while a > 1e-4; y = k+a*q.d; p = ev7(v, y, G)
            if p !== nothing && minimum(p.e./q.e) > .15; mm = norm(p.d./wt(y)); if mm < m*(1-.05a) || (mm < 1e-9 && m < 1e-9); k = y; q = p; m = mm; a = min(1., 2.5a, .4/mm); ok = true; break; end; end; a /= 3; end
        (!ok || m < 1e-10) && break
    end
    k, q.rel, m
end
const GN = let n = 8; J = SymTridiagonal(zeros(n), [k/sqrt(4k^2-1) for k in 1:n-1]); (1 .+ eigvals(J))./2; end
"sign condition of ../LEADS.md with k = 7 and r = 2: for every a the weights b(c-a) have at least #(Gauss nodes > a) + 2 positive and #(< a) + 2 negative signs.  Stages 4', 5' count as their sum and one free sign.  Returns the largest violation"
function signs(v, k, G)
    p = parts(v, full(k), G); r = [1:3; 6:17]; b = [p.b1; p.eta[r]; p.eta[4]+p.eta[5]]; c = [0; G[1][1]; p.y[r]; p.y[4]]; o = sort(c); pts = [o[1]-1; (o[1:end-1]+o[2:end])/2; o[end]+1]; w = 0
    for a in vcat(pts, GN .- 1e-9, GN .+ 1e-9); s = b.*(c.-a); w = max(w, count(>(a), GN)+2-count(>(0), s)-1, count(<(a), GN)+2-count(<(0), s)-1); end
    w
end
if abspath(PROGRAM_FILE) == @__FILE__
    SG = length(ARGS) > 4 ? parse(Int, ARGS[5]) : 99; hist = zeros(Int, 12)
    fn, seed, Tm, out = ARGS[1], parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4]; isfile(out) && error("exists"); L = [(i, Float64.(v), lift(mid31(v, cs), Float64)) for (i, (cs, v)) in enumerate(readl(fn))]; rng = MersenneTwister(seed); io = open(out, "w"); t0 = time(); tot = runs = nz_ = 0; st = Any[]
    while time()-t0 < Tm
        i, v, G = rand(rng, L); B = Any[]; for _ in 1:(SG < 99 ? 1000 : 100); global tot += 1; k = sample8(rng)[[1:5; 7:8]]; w = try signs(v, k, G) catch e; e isa ERRS ? 10 : rethrow() end; hist[w+1] += 1; w <= SG || continue; q = ev7(v, k, G); q === nothing || push!(B, (norm(q.d./wt(k)), k, q)); end; sort!(B, by=b->b[1])
        for (s0, k, q) in B[1:min(5,end)]; global runs, nz_; runs += 1; y, r, m = newton7(v, k, G, q=q); isfinite(m) && push!(st, (round(m, sigdigits=2), round(r, sigdigits=2), i)); (m < 1e-5 && r < 1e-4) || continue; nz_ += 1; z = ev7(v, y, G); gp = gap8(v, full(y), G)
            # th: the remaining equation S_pp + g(th) de_p^2 = 0
            f(th) = (p = parts(v, full(y, th), G); j = argmax(abs.(p.de)); sum(p.S[j == 1 ? 1 : 3])+p.g*p.de[j]^2); best = (Inf, 0.); for th in vcat(-20:.02:20); abs(th-1) < 1e-3 && continue; h8, r8, m8 = abs(th*50%50) < 1e-9 ? newton8(v, full(y, th), G, it=30) : (zeros(8), Inf, Inf); m8 < best[1] && r8 < 1e-6 && (best = (m8, h8[6])); best[1] < 1e-9 && break; end
            println("ZERO7 lin ", i, " rel ", round(r, sigdigits=2), " step ", round(m, sigdigits=2), " sv ", round(z.sv, sigdigits=2), " gap ", round(gp, sigdigits=2), " min eta ", round(minimum(abs.(z.e)), sigdigits=2), " max eta ", round(maximum(abs.(z.e)), sigdigits=2), " th ", best, " k ", round.(y, digits=4), " time ", round(time()-t0)); println(io, i, " ", join(full(y, best[2]), " ")); flush(io); flush(stdout)
        end
    end
    sort!(st, by=x->x[1]); println("violations of the sign condition 0, 1, 2, ...: ", hist); println("samples ", tot, " runs ", runs, " zeros ", nz_, " smallest last steps ", st[1:min(10,end)])
end
