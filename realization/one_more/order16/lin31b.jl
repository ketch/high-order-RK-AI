# lin31b.jl OUT FILES: zeros of s31.py, refined on the nine equations; usable ones (real, different nodes) are written
include("o31.jl"); out = ARGS[1]; isfile(out) && error("exists"); io = open(out, "w"); setprecision(BigFloat, 300); L = Any[]; n = re = us = zw = 0
for f in ARGS[2:end], l in eachline(f)
    m = match(r"^Z (\S+) .*cDX \[(.*)\] nodes \[(.*)\] al be (\S+) (\S+)", l); m === nothing && continue; global n, re, us; n += 1; cs = parse(Float64, m[1]) > 0 ? 1 : 2; c, D, X = parse.(Float64, split(m[2], ",")); nd = parse.(Float64, split(m[3], ",")); al = parse(Float64, m[4])
    # a4: least squares over the nine equations, which are nearly linear in a4
    f9(a) = eq9([nd[1], nd[3], al, nd[4], nd[5], a, c, D, X], cs); best = (Inf, 0.); for a in vcat([s*10.0^e for s in (-1,1) for e in -5:.1:4], 0.); r = safe(f9, 0+a); r !== nothing && norm(r) < best[1] && (best = (norm(r), a)); end
    v, r = lm(v->eq9(v, cs), [nd[1], nd[3], al, nd[4], nd[5], best[2], c, D, X]; it=60, wmin=1e-3); (r < 1e-9 && maximum(abs.(v[7:9]-[c,D,X])) < 1e-2*(1+abs(D))) || continue; re += 1
    z = BigFloat.(v); ok = false; for k in 1:15; q = eq9(z, cs); J_ = ForwardDiff.jacobian(z->eq9(z, cs), z); d = J_\q; z -= d; maximum(abs.(d)) < 1e-60 && (ok = true; break); maximum(abs.(d)) > 1 && break; end; ok || continue
    G = mid31(z, cs); G === nothing && continue; a = Float64.([0; 1; G[1][1]; 1 .- [G[5], G[6], z[9], z[7]]]); gp = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1); gp > 1e-5 || continue; any(q->q[1] == cs && maximum(abs.(q[2]-z)) < 1e-8, L) && continue
    wb = try tree8(z, BigFloat[.31,.83,.43,1.3,.71,.6,.37,1.17], G, all=true)[3].b catch e; e isa ERRS ? nothing : rethrow() end; (wb === nothing || minimum(abs.(wb)) < 1e-25) && (push!(L, (cs, z)); global zw += 1; continue)      # a weight that is 0 for all hidden parameters
    push!(L, (cs, z)); us += 1; println(io, cs, " ", join(string.(z), " ")); println(us, " case ", cs, " gap ", round(gp, sigdigits=2), " v ", round.(Float64.(z), sigdigits=4), " a a' ", round.(Float64.([G[5], G[6]]), sigdigits=4))
end
println("read ", n, " refined ", re, " with a vanishing weight ", zw, " usable ", us)
