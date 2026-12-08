# lin35.jl SEED SECONDS OUT: zeros of eq35; lines: de v[1:13]
include("z35.jl"); BLAS.set_num_threads(1)
g = MersenneTwister(parse(Int, ARGS[1])); Tm = parse(Float64, ARGS[2]); out = ARGS[3]; isfile(out) && error("exists"); io = open(out, "w"); t0 = time(); n = z = re = 0
while time()-t0 < Tm; global n, z, re; n += 1; de = rand(g, 2:4); v, f = lm(v->10*left35(v, de)[4], start35(g), it=100); f < 1e-8 || continue; nd = left35(v, de)[1]; (minimum(abs(nd[i]-nd[k]) for i in 2:8 for k in 1:i-1) > 1e-4 && maximum(abs.(nd)) < 20) || continue; v, f = lm(v->eq35(v, de), v, it=250); f < 1e-9 || continue; z += 1; q = try info35(v, de) catch e; e isa ERRS || rethrow(); nothing end; q === nothing && continue; q.gap > 1e-4 || continue; re += 1
    println(re, " dead ", de, " f ", round(f, sigdigits=2), " v ", round.(v, digits=4), " ", map(x->x isa Number ? round(x, sigdigits=2) : x, q), " t ", round(time()-t0)); println(io, de, " ", join(v, " ")); flush(io); flush(stdout); end
println("END starts ", n, " zeros ", z, " kept ", re)
