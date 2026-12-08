# find39.jl SEED SECONDS OUT: live solutions with 39 stages: zeros of (e5, C, F) in u = d, x3, x4, c, D (2-parameter family), y1 free; keeps solutions with real nodes and a real left end
include("live.jl"); include("x1213.jl"); rd(x) = round.(x, digits=3); const EX = Union{SingularException,ArgumentError,LinearAlgebra.LAPACKException}
ba(u, cs) = base([u[1]*XS[cs][1], u[1]*XS[cs][2], u[2], u[3]], u[4], u[5]); defl(K) = (m = K.m; K.De/(abs(val(m[1]*m[3]))+val(m[2])^2))          # Delta = 0: useless component X' = node of 15' or 16'
f2(u, cs, pm) = (S = ba(u, cs); S === nothing ? fill(eltype(u)(NaN), 2) : (K = core(S, pm); [K.e5, K.Cd/defl(K)])); f3(u, cs, pm) = (S = ba(u, cs); S === nothing ? fill(eltype(u)(NaN), 3) : (K = core(S, pm); z = defl(K); [K.e5, K.Cd/z, 1e3*fin(S, K, one(eltype(u))*0.3).F/z]))
tn(f, u; k...) = try newt(f, u; k...) catch e; e isa EX ? nothing : rethrow() end
"all nodes that must differ (without those of the two openings)"
function score(S, K, u, cs, y1)
    W = fin(S, K, y1); length(W.ta) == 2 || return -Inf, nothing; l = x1213(cs, u[2]/u[1]); l[1] > 0 || return -Inf, nothing; nd = vcat(0.0, S.x, W.y, W.Xp, W.ta, 1.0, 1-S.c); g = minimum(abs(nd[i]-nd[j]) for i in 2:length(nd) for j in 1:i-1); log10(g)-0.5*max(0, log(maximum(abs.(nd)))), nd
end
if abspath(PROGRAM_FILE) == @__FILE__
    sd, sec, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; Random.seed!(sd); t0 = time(); n = n2 = n3 = ng = 0
    while time()-t0 < sec
        cs = rand(1:4); pm = rand(1:6); u = [0.1+0.8rand()/XS[cs][1]; 1.3rand()-0.15; 1.3rand()-0.15; 0.15+0.8rand(); (rand() < 0.5 ? -1 : 1)*exp(1.2randn())-1]; global n += 1; all(isfinite, f2(u, cs, pm)) || continue
        q = tn(v->f2(v, cs, pm), u; rk=2, mx=0.15, it=20); (q === nothing || q[2] > 1e-9) && continue; global n2 += 1; q = tn(v->f3(v, cs, pm), q[1]; rk=3, mx=0.15, it=40); (q === nothing || q[2] > 1e-9) && continue
        u = q[1]; S = ba(u, cs); S === nothing && continue; K = core(S, pm); (maximum(abs.([fin(S, K, y).F for y in (-0.7, 0.1, 0.6)])) < 1e-10 && abs(fin(S, K, 0.1).Xp-fin(S, K, 0.6).Xp) > 1e-5) || continue; global n3 += 1
        best = -Inf; by = 0.0; nd = nothing; for y in range(-0.4, 1.4, length=181); s, d = score(S, K, u, cs, y); s > best && ((best, by, nd) = (s, y, d)); end; best > -4 || continue; global ng += 1
        ng <= 12 && println("cs ", cs, " pm ", pm, " u ", rd(u), " y1 ", by, " score ", rd(best), " nodes ", rd(nd)); open(out, "a") do io; println(io, join([cs; pm; u; by; best], " ")); end
    end
    println("starts ", n, " two equations ", n2, " regular ", n3, " kept ", ng)
end
