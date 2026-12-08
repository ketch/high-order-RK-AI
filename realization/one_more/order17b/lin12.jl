# lin12.jl OPENFILE SEED SECONDS OUT: zeros of the nine join equations for type (12,2); lines: opening pr1 pr2 sg v[1:11]
include("z12.jl"); BLAS.set_num_threads(1)
const H0 = [.31,.83,.43,1.3,.71,.6,.37,1.17]
function info(wr, v, pr, sg; h=H0)
    c, D, X = v[9:11]; (.03 < abs(c) < 3 && 1e-3 < abs(D) < 8 && abs(D+1) > 1e-3 && abs(X) < 3 && maximum(abs.(v)) < 100) || return nothing
    nod, P = live12(wr, v, pr, sg); m = midL(nz.(Tpol(nod, P)), c, D); m === nothing && return (real=false,); a = [0; 1; nod; 1 .- [m[4], m[5], X, c]]; g = minimum(abs(a[i]-a[k]) for i in eachindex(a) for k in 1:i-1)
    q = trees17(wr, [tou(wr, v, pr, sg); h], all=true)[3]; mo = maximum(abs(sum(q.b.*q.n.^k)-one(q.b[1])/(k+1)) for k in 9:16)/maximum(abs.(q.b)); dead = maximum(abs(q.b[1+i]) for i in pr); bl = [q.b[i] for i in eachindex(q.b) if !(i-1 in pr)]
    (real=true, gap=Float64(g), mb=Float64(minimum(abs.(bl))), Mb=Float64(maximum(abs.(bl))), dead=Float64(dead), mo=Float64(mo), P=Float64(maximum(abs.(P))), a=Float64.(m[4:5]))
end
if abspath(PROGRAM_FILE) == @__FILE__
    O = [parse.(BigFloat, split(l)) for l in eachline(ARGS[1])]; g = MersenneTwister(parse(Int, ARGS[2])); Tm = parse(Float64, ARGS[3]); out = ARGS[4]; isfile(out) && error("exists"); io = open(out, "w"); t0 = time(); n = z = re = 0
    while time()-t0 < Tm; global n, z, re; n += 1; k = rand(g, eachindex(O)); wr = Float64.(O[k][7:9]); pr = rand(g, PRS); sg = rand(g, (1, -1)); v, f = lm(v->join12(wr, v, pr, sg), start12(g), it=150); f < 1e-9 || continue; z += 1
        q = try info(wr, v, pr, sg) catch e; e isa ERRS || rethrow(); nothing end; q === nothing && continue; q.real || continue; q.gap > 1e-4 || continue; re += 1
        println(re, " op ", k, " dead ", pr, " sg ", sg, " f ", round(f, sigdigits=2), " v ", round.(v, digits=4), " ", map(x->x isa Number ? round(x, sigdigits=2) : x, q), " t ", round(time()-t0)); println(io, k, " ", pr[1], " ", pr[2], " ", sg, " ", join(v, " ")); flush(io); flush(stdout)
    end
    println("END starts ", n, " zeros ", z, " kept ", re)
end
