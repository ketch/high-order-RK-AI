# find43.jl SEED SECONDS OUT: live solutions of order 19 with 43 stages: unknowns u = k, d, x3, x4, x5 (unit d), c, D (7), equations (e5, C, F) of live.jl with five live nodes; y1 free.  Discrete: zeros i1, i2 of G, permutation pm
include("live.jl"); include("leftS.jl"); rd(x) = round.(x, digits=3); const EX = Union{SingularException,ArgumentError,LinearAlgebra.LAPACKException}
defl(K) = (m = K.m; K.De/(abs(val(m[1]*m[3]))+val(m[2])^2)); tn(f, u; k...) = try newt(f, u; k...) catch e; e isa EX ? nothing : rethrow() end
function ba43(u, i); r = Groots(v0k(u[1])[1]); length(r) >= max(i[1], i[2]) || return nothing; d = u[2]; base([d*r[i[1]], d*r[i[2]], d*u[3], d*u[4], d*u[5]], u[6], u[7]); end
f2(u, i, pm) = (S = ba43(u, i); S === nothing ? fill(eltype(u)(NaN), 2) : (K = core(S, pm); [K.e5, K.Cd/defl(K)])); f3(u, i, pm) = (S = ba43(u, i); S === nothing ? fill(eltype(u)(NaN), 3) : (K = core(S, pm); z = defl(K); [K.e5, K.Cd/z, 1e3*fin(S, K, one(eltype(u))*0.3).F/z]))
"x8 of the opening: zeros of v0(x) h(1) - h(x) v0(1) other than 0, 1, k"
function x8s(k); v0, h, = v0k(k); p = v0*ev(h, 1.0)-h*ev(v0, 1.0); [x for x in rroots(p[2:end]) if abs(x-1) > 1e-6 && abs(x-k) > 1e-6]; end
function score(S, K, L, d, y1)
    W = fin(S, K, y1); length(W.ta) == 2 || return -Inf, nothing; a = [(-L.e1+sqrt(L.di))/2, (-L.e1-sqrt(L.di))/2]; nd = vcat(0.0, S.x, W.y, W.Xp, W.ta, 1.0, 1-S.c, d, d*L.k, d*a); g = minimum(abs(nd[i]-nd[j]) for i in 2:length(nd) for j in 1:i-1); log10(g)-0.5*max(0, log(maximum(abs.(nd)))), nd
end
if abspath(PROGRAM_FILE) == @__FILE__
    sd, sec, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; Random.seed!(sd); t0 = time(); n = n1 = n2 = n3 = ng = 0
    while time()-t0 < sec
        k = 2.6rand()-0.8; r = Groots(v0k(k)[1]); r = filter(x->abs(x) < 8, r); length(r) >= 2 || continue; isempty(x8s(k)) && continue; i = randperm(length(r))[1:2]; pm = rand(1:6); d = (0.1+0.9rand())/maximum(abs.(r[i])); u = [k; d; (1.3*rand(3).-0.15)/d; 0.15+0.8rand(); (rand() < 0.5 ? -1 : 1)*exp(1.2randn())-1]; global n += 1; all(isfinite, f2(u, i, pm)) || continue; global n1 += 1
        q = tn(v->f2(v, i, pm), u; rk=2, mx=0.15, it=20); (q === nothing || q[2] > 1e-9) && continue; global n2 += 1; q = tn(v->f3(v, i, pm), q[1]; rk=3, mx=0.15, it=40); (q === nothing || q[2] > 1e-9) && continue; u = q[1]; S = ba43(u, i); S === nothing && continue; K = core(S, pm)
        (maximum(abs.([fin(S, K, y).F for y in (-0.7, 0.1, 0.6)])) < 1e-10 && abs(fin(S, K, 0.1).Xp-fin(S, K, 0.6).Xp) > 1e-5) || continue; global n3 += 1; L = leftS(u[1], i[1], i[2], u[3], u[4], u[5]); (L !== nothing && L.di > 0 && !isempty(x8s(u[1]))) || continue
        best = -Inf; by = 0.0; nd = nothing; for y in range(-0.4, 1.4, length=181); s, e = score(S, K, L, u[2], y); s > best && ((best, by, nd) = (s, y, e)); end; best > -4 || continue; global ng += 1
        ng <= 5 && println("i ", i, " pm ", pm, " u ", rd(u), " y1 ", by, " score ", rd(best), " s ", rd(L.s)); open(out, "a") do io; println(io, join([i; pm; u; by; best], " ")); end
    end
    println("starts ", n, " real cubic ", n1, " two equations ", n2, " regular ", n3, " kept ", ng)
end
