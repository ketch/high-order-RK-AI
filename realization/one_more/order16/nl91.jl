# nl91.jl STAGES SEED SECONDS OUT [LINFILE]: join equations and tree equations for the type (9,1), 31 or 32 stages
include("t91.jl"); BLAS.set_num_threads(1)
const GMIN = 1e-3
mingap(a) = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1)
function start32(rng); g() = randn(rng); r(a, b) = a+(b-a)*rand(rng); [r(.1,1.3), r(-.5,2.5), r(-.5,2), r(-.5,2.5), r(0,1.2), r(0,1.2), g(), r(.1,1.2), 1.5g(), r(-.3,1.5), r(-.3,1.5), r(-.3,1.5), g()]; end
function sampleh(rng)
    r(a, b) = a+(b-a)*rand(rng)
    while true; a, b = r(-.3,1.5), r(-.3,1.5); min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 && abs(6a*b-4(a+b)+3) > .05 && return [a, b, r(-.5,2), r(-.5,2), r(-.5,2), r(-3,3)]; end
end
nodes91(v) = (J = joined(v); n = J[1][1]; r = J[5]; w = length(r) == 6 ? [1; r[3:5]] : [1; r[3:4]]; [0; 1; n; J[4]; 1 .- r[1]*w])
gap91(v) = try mingap(nodes91(v)) catch e; e isa ERRS ? 0. : rethrow() end
wts(z) = max.(.1, abs.(z))
function project(z, nv)
    v = z[1:nv]
    for k in 1:8; r = safe(eqs, v); r === nothing && return nothing; k > 1 && norm(r) < 1e-11 && return [v; z[nv+1:end]]; M = ForwardDiff.jacobian(eqs, v); all(isfinite, M) || return nothing; w = wts(v); d = -w.*(svd(M*Diagonal(w))\r); maximum(abs.(d./w)) > .3 && return nothing; v = v+d; end
    r = safe(eqs, v); r !== nothing && norm(r) < 1e-8 ? [v; z[nv+1:end]] : nothing
end
tr91(z, nv) = try q = trees91(z[1:nv], z[nv+1:end]); all(isfinite, q[1]) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
function nstep(z, nv, r, s)
    f(z) = [eqs(z[1:nv]); trees91(z[1:nv], z[nv+1:end])[1]./s]; M = ForwardDiff.jacobian(f, z); all(isfinite, M) || return nothing; w = wts(z); M = M*Diagonal(w); q = [maximum(abs.(M[i,:])) for i in 1:size(M,1)]; F = svd(M./q); rhs = [zeros(length(q)-length(r)); r./s]./q; (d = -w.*(F.V*((F.U'*rhs)./max.(F.S, 1e-11))), sv = F.S)
end
function newton91(z, nv; it=60, smax=.25)
    q = tr91(z, nv); q === nothing && return z, Inf, Inf; r, s = q; n = norm(r./s); m = Inf; slow = 0
    for k in 1:it
        st = nstep(z, nv, r, s); st === nothing && return z, Inf, Inf; m = norm(st.d./wts(z)); a = min(1., smax/maximum(abs.(st.d./wts(z)))); ok = false; nref = norm(r./s)
        while a > 2e-4
            y = project(z+a*st.d, nv)
            if y !== nothing && gap91(y[1:nv]) > GMIN; p = tr91(y, nv); if p !== nothing; nn = norm(p[1]./s); if nn < nref*(1-.1a); slow = nn > .97nref ? slow+1 : 0; z = y; r, s = p; ok = true; break; end; end; end
            a /= 2.5
        end
        n = norm(r./s); (!ok || slow > 12) && break
        n < 1e-11 && m < 1e-6 && break
    end
    z, n, m
end
if abspath(PROGRAM_FILE) == @__FILE__
    NS, seed, Tm, out = parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4]; isfile(out) && error("exists"); nv = NS == 32 ? 13 : 9; rng = MersenneTwister(seed); L = Vector{Float64}[]; t0 = time(); n = 0
    if length(ARGS) > 4; for l in eachline(ARGS[5]); push!(L, parse.(Float64, split(l))); end; else
        while time()-t0 < Tm/4; global n += 1; v, r = lm(eqs, start32(rng); it=120); r < 1e-9 && gap91(v) > 4e-3 && push!(L, v); end; println("linear: starts ", n, " solutions with gap > 4e-3: ", length(L)); flush(stdout); end
    open(out*".lin", "w") do io; for v in L; println(io, join(v, " ")); end; end
    io = open(out, "w"); runs = tot = 0; stat = Tuple{Float64,Float64}[]; t0 = time()
    while time()-t0 < Tm
        B = Any[]
        for q in 1:60; global tot; z = project([rand(rng, L); sampleh(rng)], nv); z === nothing && continue; tot += 1; p = tr91(z, nv); p === nothing && continue; st = nstep(z, nv, p...); st === nothing && continue; push!(B, (norm(st.d./wts(z)), z)); end
        sort!(B, by=b->b[1])
        for (s0, z) in B[1:min(6, end)]
            global runs; runs += 1; y, r, m = newton91(z, nv); push!(stat, (m, r))
            if r < 1e-8 && m < 1e-2
                q, s, d = trees91(y[1:nv], y[nv+1:end], all=true); println("ZERO step0 ", round(s0, sigdigits=2), " res ", round(r, sigdigits=2), " step ", round(m, sigdigits=2), " gap ", round(mingap([0; y[1:0]; d.nd[2:end]; unique(x->round(x, digits=9), d.y)]), sigdigits=2), " max weight ", round(maximum(abs.([d.b1; d.eta])), sigdigits=3), " min eta ", round(minimum(abs.(d.eta)), sigdigits=2), " time ", round(time()-t0)); println(io, join(y, " ")); flush(io); flush(stdout)
            end
        end
    end
    sort!(stat); println("samples ", tot, " runs ", runs, " time ", time()-t0, " smallest last steps ", [round.(q, sigdigits=2) for q in stat[1:min(8,end)]])
end
