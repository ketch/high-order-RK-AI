# find46.jl SEED SECONDS OUT: zeros of the live system of order 20 with 46 stages (live46.jl), in stages: equations 1..5, 1..7, 1..10; one-parameter family
include("blib.jl"); include("pol.jl"); include("live46.jl"); Random.seed!(parse(Int, ARGS[1])); t0 = time(); sec = parse(Float64, ARGS[2]); n = 0; nr = 0; nn = 0; ls = Float64[]; ls2 = Float64[]
const ANY = Union{EX,BoundsError,DomainError}; tr(f) = try f() catch e; e isa EX ? nothing : rethrow() end
function start()
    k = 2.6rand()-0.8; r = Groots(v0k(k)[1]); r = [i for i in eachindex(r) if abs(r[i]) < 8]; length(r) >= 2 || return nothing; i = r[randperm(length(r))[1:2]]; isempty(x8s(k)) && return nothing; g = Groots(v0k(k)[1]); d0 = (0.1+0.9rand())/maximum(abs.(g[i])); x = (1.3*rand(3).-0.15)/d0; L = leftS(k, i[1], i[2], x...); (L === nothing || L.di < 0) && return nothing; R = quart5(L.x, L.s); ys = rroots(R.q); isempty(ys) && return nothing; y5 = rand(ys)
    u = [k; x; d0; y5; 0.5; rand(); pi*rand(); 0.15+0.8rand(); (rand() < 0.5 ? -1 : 1)*exp(1.2randn())-1]; e(j, v) = (w = copy(u); w[5+j-1] = v; s = tr(()->sys46(w, i)); s === nothing ? NaN : s.eq); g5(q) = (w = copy(u); w[5] = q; s = tr(()->sys46(w, i)); s === nothing ? NaN : s.eq[2]); ds = zero1(g5, 0.3d0, 1.6d0, 14); isempty(ds) && return nothing; u[5] = rand(ds)
    g7(q) = (w = copy(u); w[7] = q; s = tr(()->sys46(w, i)); s === nothing ? NaN : s.eq[3]); y4 = zero1(g7, -0.3, 1.3, 24); isempty(y4) && return nothing; u[7] = rand(y4); u, i
end
const TOTS = zeros(Int, 6); far(u) = !(abs(u[8]) < 3 && 0.05 < u[10] < 1.6 && abs(u[11]) < 40 && abs(u[7]) < 3 && maximum(abs.(u[5]*u[2:4])) < 3 && abs(u[5]*u[6]) < 3)
while time()-t0 < sec
    global n += 1; q = tr(start); q === nothing && continue; u0, i = q; global nr += 1
    for _ in 1:40
        time()-t0 < sec || break; u = copy(u0); u[8:11] = [1.2rand()-0.1, pi*rand(), 0.15+0.8rand(), (rand() < 0.5 ? -1 : 1)*exp(1.2randn())-1]; TOTS[1] += 1; N(u, m, it) = (q = tr(()->newtp(u, i, m; it=it, tol=(m < 10 ? 1e-6 : 1e-10))); (q === nothing || far(q[1])) ? (u, Inf) : (q[1], q[2])); u, e = N(u, 5, 25); e < 1e-5 || continue; TOTS[2] += 1; u, e = N(u, 7, 60); e < 1e-5 || continue; TOTS[3] += 1
        cur = u; cb = Inf; wb = u
        for t in 1:25                # walk in the family of zeros of seven equations; each point: Newton's method for all ten
            time()-t0 < sec || break; y = cur; if t > 1; J = ForwardDiff.jacobian(v->sys46(v, i).eq[1:7], cur); Z = svd(J; full=true).V[:,8:11]; y, e = N(cur+Z*randn(4)*0.1*exp(randn()), 7, 25); e < 1e-5 || continue; end
            w, e = N(y, 10, 60); push!(ls, e); (e < cb || t == 1) && ((cb, cur, wb) = (e, y, w)); e < 0.02 && break
        end
        cb < 0.02 || continue; TOTS[4] += 1; v, eb = try newtbig(wb, i) catch e; e isa Union{EX,PosDefException} ? (wb, Inf) : rethrow() end; println("candidate ", round(cb, sigdigits=2), " in 200 bits ", round(eb, sigdigits=2), " moved ", round(Float64(norm(v-wb)), sigdigits=2)); flush(stdout); (eb < 1e-20 && !far(v)) || continue; TOTS[5] += 1; u = Float64.(v); s = sys46(v, i); J = svdvals(ForwardDiff.jacobian(v->sys46(v, i).eq, u)); F(x) = rd(Float64.(x))
        println("ZERO ", i, " sv ", round.(J[[1,6,8,9,10]], sigdigits=2), " u ", F(u), " x ", F(u[5]*s.L.x), " s ", F(s.L.s), " y5 ", F(u[5]*u[6]), " y1 y2 ", F(rq(s.qy)), " 17' 18' ", F(rq(s.qx)), " 19' 20' ", F([s.x3r, s.x4r]), " 15' 16' ", F(n1516(s)), " di ", s.L.di > 0); flush(stdout); open(ARGS[3], "a") do io; println(io, join([i; v], " ")); end
    end
end
println("starts ", n, " left ends ", nr, " runs, zeros of 5, of 7, candidates, zeros ", TOTS, " smallest corrections ", round.(sort(ls)[1:min(end, 12)], sigdigits=2))
