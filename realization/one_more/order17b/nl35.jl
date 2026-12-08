# nl35.jl LINFILE SEED SECONDS OUT [PLANT]: tree equations of the 35-stage structure for fixed linear solutions (lin35.jl): six sums S_pq (p, q live) modulo the mixing of 4', 5' (five equations), t(1') = t(2') = 0; unknowns r2, r3, x6, x8, x10, w', w''.
# PLANT = 1: right-hand sides from a random point (then all seven equations get the planted values); test of the solver.   Output: de v[1:13] h[1:8]
include("z35.jl"); const BITS = 200; setprecision(BigFloat, BITS)
hid8(h7::Vector{T}, th) where T = T[h7[1:5]; th; h7[6:7]]
function hpn(f, x; it=40, tol=big(10.)^(-45))
    for k in 1:it; r = f(x); all(isfinite, r) || return nothing; w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [sqrt(sum(abs2, M[i,:])) for i in eachindex(r)]; all(q .> 0) || return nothing; M = M./q; d = M'*(lu(M*M')\(r./q)); m = norm(d); m > 3 && return nothing; x -= w.*d; m < tol && return x; end; nothing
end
function data7(G, h7::Vector{T}, th=zero(T)) where T
    nod, P, t, c, D, X, lv = G; q = cols35(T.(nod), T.(P), T(c), T(D), T(X), hid8(h7, th)); S = T[sum(q.b.*q.t[a,:].*q.t[b,:]) for a in lv, b in lv]; tt = T[sum(T(t[p])*q.t[p,i] for p in lv) for i in 10:11]; de = T[q.t[p,13]-q.t[p,14] for p in lv]; sc = T[sqrt(sum(abs.(q.b).*q.t[p,:].^2)) for p in lv]; S, tt, de, sc, q
end
function eqs(G, h7, sc, k)
    S, tt, de, _, _ = data7(G, h7); e = de./sc; e = e/sqrt(sum(abs2, val.(e))); R = [S[i,j]/(sc[i]*sc[j]) for i in 1:3, j in 1:3]; i1, i2 = [i for i in 1:3 if i != k]; E(i, q) = e[k]*R[i,q]-e[i]*R[k,q]; [E(i1,i1), E(i1,k), E(i2,i2), E(i2,k), E(i1,i2), tt[1], tt[2]]
end
function samph7(g); r(a, b) = a+(b-a)*rand(g); while true; a, b = r(-.4,1.6), r(-.4,1.6); min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 && abs(6a*b-4(a+b)+3) > .05 && return [a, b, r(-.5,2), r(-.5,2), r(-.5,2), r(-.5,2), r(-.5,2)]; end; end
function lmhp(f, h; it=120, tol=1e-35)
    sf(h) = try q = f(h); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
    r = sf(h); r === nothing && return h, Inf; n = norm(r); la = big(1e-2); slow = 0
    for k in 1:it; M = try ForwardDiff.jacobian(f, h) catch e; e isa ERRS || rethrow(); return h, Inf end; all(isfinite, M) || return h, Inf; w = max.(big(.1), abs.(h)); M = M.*w'; A = M'*M; g = M'*r; s = maximum(A[i,i] for i in axes(A, 1)); ok = false
        for q in 1:10; d = -w.*((A+la*s*I)\g); m = maximum(abs.(d./w)); m > .3 && (d *= .3/m); z = sf(h+d); if z !== nothing && norm(z) < n; ok = true; h += d; slow = norm(z) > .99n ? slow+1 : 0; n = norm(z); r = z; la = max(la/10, big(1e-45)); break; end; la = la*8; end
        (!ok || n < tol || slow > 12) && break; end; h, n
end
"damped Gauss-Newton steps for f[1:5] on the manifold f[6:7] = 0, with projection after every step"
function lmproj(f, h; it=150, tol=1e-35)
    sf(h) = try q = f(h); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
    function proj(h); for _ in 1:8; r = sf(h); r === nothing && return nothing; norm(r[6:7]) < 1e-40 && return h, r; M = try ForwardDiff.jacobian(x->f(x)[6:7], h) catch e; e isa ERRS || rethrow(); return nothing end; all(isfinite, M) || return nothing; w = max.(big(.1), abs.(h)); M = M.*w'; d = M'*((M*M')\r[6:7]); norm(d) > .5 && return nothing; h -= w.*d; end; nothing; end
    z = proj(h); z === nothing && return h, Inf; h, r = z; n = norm(r[1:5]); la = big(1e-2); slow = 0
    for k in 1:it; M = try ForwardDiff.jacobian(f, h) catch e; e isa ERRS || rethrow(); return h, Inf end; all(isfinite, M) || return h, Inf; w = max.(big(.1), abs.(h)); M = M.*w'; B = M[6:7,:]; N = Matrix(qr(Matrix(B')).Q*Matrix{BigFloat}(I, 7, 7))[:,3:7]; A = M[1:5,:]*N; G = A'*A; g = A'*r[1:5]; s = maximum(G[i,i] for i in 1:5); ok = false
        for q in 1:10; d = -(N*((G+la*s*I)\g)); m = maximum(abs.(d)); m > .3 && (d *= .3/m); z = proj(h+w.*d); if z !== nothing && norm(z[2][1:5]) < n; ok = true; h, r = z; slow = norm(r[1:5]) > .99n ? slow+1 : 0; n = norm(r[1:5]); la = max(la/10, big(1e-45)); break; end; la = la*8; end
        (!ok || n < tol || slow > 12) && break; end; h, n
end
if abspath(PROGRAM_FILE) == @__FILE__
    g = MersenneTwister(parse(Int, ARGS[2])); Tm = parse(Float64, ARGS[3]); out = ARGS[4]; isfile(out) && error("exists"); plant = length(ARGS) > 4 && ARGS[5] == "1"; LS = Any[]
    for (i, l) in enumerate(readlines(ARGS[1])); q = split(l); de = parse(Int, q[1]); v = hpn(v->eq35(v, de), parse.(BigFloat, q[2:14])); v === nothing && (println("linear ", i, " does not converge"); continue); f = try info35(v, de) catch e; e isa ERRS || rethrow(); nothing end; (f === nothing || f.mo > 1e-25 || f.gap < 1e-4) && (println("linear ", i, " not usable ", f); continue)
        println("linear ", i, " dead ", de, " v ", round.(Float64.(v), digits=4), " ", map(x->x isa Number ? round(x, sigdigits=2) : x, f)); flush(stdout); nod, P, t, = left35(v, de); push!(LS, (i, de, v, (nod, P, t, v[11], v[12], v[13], [p for p in 1:4 if p != de]))); end
    println("usable ", length(LS)); flush(stdout); io = open(out, "w"); t0 = time(); n = c = 0; best = Float64[]
    while time()-t0 < Tm && length(LS) > 0; global n, c; i, de, v, G = rand(g, LS); h = BigFloat.(samph7(g)); st = try data7(G, h) catch e; e isa ERRS || rethrow(); continue end; sc = st[4]; k = argmax(abs.(st[3]./sc)); rhs = zeros(BigFloat, 7); if plant; hp = BigFloat.(samph7(g)); rhs = try eqs(G, hp, sc, k) catch e; e isa ERRS || rethrow(); continue end; end; n += 1
        f1(h) = eqs(G, h, sc, k)[6:7]-rhs[6:7]; f(h) = eqs(G, h, sc, k)-rhs; h, r1 = lmhp(f1, h, it=40); r1 < 1e-10 || continue; h, r = lmproj(f, h); push!(best, Float64(r)); (r < 1e-25) || (n % 20 == 0 && (println("starts ", n, " runs ", length(best), " zeros ", c, " median ", round(sort(best)[end÷2+1], sigdigits=2), " smallest ", round.(sort(best)[1:min(5,end)], sigdigits=2), " time ", round(time()-t0)); flush(stdout)); continue)
        h = try hpn(f, h) catch e; e isa ERRS || rethrow(); nothing end; h === nothing && continue; q = data7(G, h)[5]; bl = [abs(q.b[j]) for j in eachindex(q.b) if j-1 != de]; nd = q.n[[1:13; 15:length(q.n)]]; gp = minimum(abs(nd[i]-nd[k]) for i in eachindex(nd) for k in 1:i-1); c += 1; th = big(0.); if !plant; S, _, d = data7(G, h); j = argmax(abs.(d)); ka = S[j,j]/d[j]^2; b4, b5 = q.b[13], q.b[14]; rq = ka*b4/(b5*(ka-b4)); th = rq/(1+rq); println("sums ", Float64(maximum(abs.(data7(G, h, th)[1])))); end
        println("ZERO ", c, " linear ", i, " b ", round(Float64(minimum(bl)), sigdigits=2), " to ", round(Float64(maximum(bl)), sigdigits=2), " gap ", round(Float64(gp), sigdigits=2), " h ", round.(Float64.(hid8(h, th)), digits=4), " starts ", n, " time ", round(time()-t0)); println(io, de, " ", join(string.(v), " "), " ", join(string.(hid8(h, th)), " ")); flush(io); flush(stdout); end
    println("END starts ", n, " runs ", length(best), " zeros ", c)
end
