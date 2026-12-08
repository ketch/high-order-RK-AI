# nl32.jl LINFILE SEED SECONDS OUT: ten tree equations on the family of linear solutions (15 visible + 6 hidden unknowns, 16 equations)
include("lin32.jl")
const NV = 15; const GMIN = 5e-4
function sampleh(rng)
    r(a, b) = a+(b-a)*rand(rng)
    while true
        a, b = r(-.3,1.5), r(-.3,1.5)
        min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 && abs(6a*b-4(a+b)+3) > .05 && return [a, b, r(-.5,2), r(-.5,2), r(-.5,2), r(-3,3)]
    end
end
"back to the linear manifold (only the visible unknowns move)"
function project(z, cs)
    v = z[1:NV]; f = v->lineq(v, cs)
    for k in 1:8
        r = safe(f, v); r === nothing && return nothing; k > 1 && norm(r) < 1e-11 && return [v; z[NV+1:end]]; M = ForwardDiff.jacobian(f, v); all(isfinite, M) || return nothing; w = max.(.1, abs.(v)); d = -w.*(svd(M*Diagonal(w))\r); m = maximum(abs.(d./w)); m > .3 && return nothing; v = v+d
    end
    r = safe(f, v); r !== nothing && norm(r) < 1e-8 ? [v; z[NV+1:end]] : nothing
end
T10(z, cs) = trees(z[1:NV], z[NV+1:end], cs)
wts(z) = max.(.1, abs.(z))
"Newton step (least norm) of the 16 equations at a point of the manifold"
function nstep(z, cs, r, s)
    f(z) = [lineq(z[1:NV], cs); trees(z[1:NV], z[NV+1:end], cs)[1]./s]; M = ForwardDiff.jacobian(f, z); all(isfinite, M) || return nothing; w = wts(z); M = M*Diagonal(w); q = [maximum(abs.(M[i,:])) for i in 1:16]
    F = svd(M./q); rhs = [zeros(6); r./s]./q; (d = -w.*(F.V*((F.U'*rhs)./max.(F.S, 1e-11))), sv = F.S)
end
tr10(z, cs) = try q = T10(z, cs); all(isfinite, q[1]) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
function newton(z, cs; it=60, smax=.25)
    q = tr10(z, cs); q === nothing && return z, Inf, Inf; r, s = q; n = norm(r./s); m = Inf; slow = 0
    for k in 1:it
        st = nstep(z, cs, r, s); st === nothing && return z, Inf, Inf; m = norm(st.d./wts(z)); mm = maximum(abs.(st.d./wts(z))); a = min(1., smax/mm); ok = false; nref = norm(r./s)
        while a > 2e-4
            y = project(z+a*st.d, cs)
            if y !== nothing && gaps(y[1:NV], cs)[1] > GMIN; p = tr10(y, cs); if p !== nothing; nn = norm(p[1]./s); if nn < nref*(1-.1a); slow = nn > .97nref ? slow+1 : 0; z = y; r, s = p; ok = true; break; end; end; end
            a /= 2.5
        end
        n = norm(r./s); (!ok || slow > 12) && break
        n < 1e-11 && m < 1e-6 && break
    end
    z, n, m
end
readlin(fn) = [(q = parse.(Float64, split(l)); (Int(q[1]), q[2:end])) for l in eachline(fn)]
if abspath(PROGRAM_FILE) == @__FILE__
    fn, seed, T, out = ARGS[1], parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4]; isfile(out) && error("exists"); L = [q for q in readlin(fn) if gaps(q[2], q[1])[1] > 4e-3]; println(length(L), " linear solutions"); rng = MersenneTwister(seed); io = open(out, "w"); t0 = time(); runs = tot = 0; stat = Float64[]
    while time()-t0 < T
        B = Any[]
        for q in 1:60
            global tot; cs, v = rand(rng, L); z = project([v; sampleh(rng)], cs); z === nothing && continue; tot += 1
            p = tr10(z, cs); p === nothing && continue; st = nstep(z, cs, p...); st === nothing && continue; push!(B, (norm(st.d./wts(z)), cs, z))
        end
        sort!(B, by=b->b[1])
        for (s0, cs, z) in B[1:min(6, end)]
            global runs; runs += 1; y, n, m = newton(z, cs); push!(stat, n)
            if n < 1e-8 && m < 1e-2
                r, s, d = trees(y[1:NV], y[NV+1:end], cs, all=true); gp, mu = gaps(y[1:NV], cs); println("ZERO ", cs, " step0 ", round(s0, sigdigits=2), " res ", round(n, sigdigits=2), " step ", round(m, sigdigits=2), " gap ", round(gp, sigdigits=2), " max weight ", round(maximum(abs.([d.b1; d.eta])), sigdigits=3), " min eta ", round(minimum(abs.(d.eta)), sigdigits=2), " time ", round(time()-t0)); println(io, cs, " ", join(y, " ")); flush(io); flush(stdout)
            end
        end
    end
    println("samples ", tot, " runs ", runs, " time ", time()-t0, " smallest ", round.(sort(stat)[1:min(8,end)], sigdigits=2))
end
