# find43b.jl SEED SECONDS OUT: live solutions of order 19 with 43 stages.  Unknowns u = k, d, x3, x4, x5 (unit d), c, D, y2 (8); four equations (live2.jl); y1 is free.  Discrete: zeros i1, i2 of G; node y5 = zero number i5 of the quartic
include("live2.jl"); include("leftS.jl"); rd(x) = round.(x, digits=3); const EX = Union{SingularException,ArgumentError,LinearAlgebra.LAPACKException}
"left data (unit d) for u: L (leftS), y5, s6, basis of La"
function left5(u, ii); T = eltype(u); L = leftS(u[1], ii[1], ii[2], u[3], u[4], u[5]); L === nothing && return nothing; R = quart5(L.x, L.s); r = rroots(R.q); length(r) >= ii[3] || return nothing; y5 = r[ii[3]]; B, s6 = La5(L.x, L.s, y5, R); (; L, y5, s6, B); end
"La for the live system: scaled and orthonormalized (nested, stable)"
corea(u, G) = core2(gs([scl(f, u[2]) for f in G.B]), u[6], u[7])
f4(u, ii) = (T = eltype(u); G = left5(u, ii); G === nothing ? fill(T(NaN), 4) : eqs2(tabE(corea(u, G)), u[8]).eq)
x8s(k) = (v = v0k(k); p = v[1]*ev(v[2], 1.0)-v[2]*ev(v[1], 1.0); [x for x in rroots(p[2:end]) if abs(x-1) > 1e-6 && abs(x-k) > 1e-6])
Xpr(K, y1) = (K.m[3]-y1*K.m[2])/(K.m[2]-y1*K.m[1])
tq(u) = (D = u[2]^2-4u[1]*u[3]; D > 0 ? [(-u[2]+sqrt(D))/2u[3], (-u[2]-sqrt(D))/2u[3]] : Float64[])          # nodes of 15', 16'
function nodes43(u, G, K, e, y1); d = u[2]; a = [(-G.L.e1+sqrt(G.L.di))/2, (-G.L.e1-sqrt(G.L.di))/2]; vcat(0.0, d*G.L.x, d*G.y5, e.y4, e.y3, e.y2, y1, Xpr(K, y1), tq(e.u), 1.0, 1-u[6], d, d*u[1], d*a); end
gap(nd) = minimum(abs(nd[i]-nd[j]) for i in 2:length(nd) for j in 1:i-1); score(nd) = log10(gap(nd))-0.5*max(0, log(maximum(abs.(nd))))
if abspath(PROGRAM_FILE) == @__FILE__
    sd, sec, out = parse(Int, ARGS[1]), parse(Float64, ARGS[2]), ARGS[3]; Random.seed!(sd); t0 = time(); n = n1 = n2 = n3 = ng = 0; touch(out); ls = Float64[]
    while time()-t0 < sec
        k = 2.6rand()-0.8; r = Groots(v0k(k)[1]); r = filter(x->abs(x) < 8, r); length(r) >= 2 || continue; isempty(x8s(k)) && continue; i = randperm(length(r))[1:2]; d = (0.1+0.9rand())/maximum(abs.(r[i])); u = [k; d; (1.3*rand(3).-0.15)/d; 0.15+0.8rand(); (rand() < 0.5 ? -1 : 1)*exp(1.2randn())-1; 0.0]; global n += 1
        ii = [i; rand(1:4)]; G = try left5(u, ii) catch e; e isa EX ? nothing : rethrow() end; (G === nothing || G.L.di < 0) && continue; W = try tabE(corea(u, G)) catch e; e isa EX ? nothing : rethrow() end; W === nothing && continue; r2 = try rroots(cub2(W)) catch e; e isa EX ? Float64[] : rethrow() end; isempty(r2) && continue; global n1 += 1
        b = argmin([sum(abs2, eqs2(W, y).eq) for y in r2]); u[8] = r2[b]; abs(u[8]) < 4 || continue; q = try newt(v->f4(v, ii), u; rk=4, mx=0.2, it=60) catch e; e isa EX ? nothing : rethrow() end; q === nothing && continue; push!(ls, q[2]); q[2] < 1e-7 || continue; global n2 += 1
        u = q[1]; G = left5(u, ii); K = corea(u, G); e = eqs2(tabE(K), u[8]); dl = K.De/(abs(K.m[1]*K.m[3])+K.m[2]^2); n2 <= 25 && println("zero ", ii, " u ", rd(u), " eq ", round(maximum(abs.(e.eq)), sigdigits=2), " sv ", round.(q[3], sigdigits=2), " Delta ", round(dl, sigdigits=2), " y5 ", rd(u[2]*G.y5), " s6 ", rd(G.s6), " x ", rd(u[2]*G.L.x), " s ", rd(G.L.s), " y2 y3 y4 ", rd([e.y2, e.y3, e.y4]), " 15' 16' ", rd(tq(e.u))); flush(stdout)
        (G.L.di > 0 && length(tq(e.u)) == 2 && !isempty(x8s(u[1]))) || continue; global n3 += 1; best = -Inf; by = 0.0; for y in range(-0.4, 1.4, length=181); s = score(nodes43(u, G, K, e, y)); s > best && ((best, by) = (s, y)); end; best > -4.5 || continue; global ng += 1; open(out, "a") do io; println(io, join([ii; u; by; best], " ")); end
    end
    println("starts ", n, " with y2 ", n1, " Newton ", length(ls), " zeros ", n2, " real ends ", n3, " kept ", ng, " last corrections (deciles) ", round.(sort(ls)[max.(1, round.(Int, length(ls)*(0.1:0.2:0.9)))], sigdigits=2))
end
