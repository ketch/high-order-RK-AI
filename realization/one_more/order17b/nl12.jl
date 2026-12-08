# nl12.jl OPENFILE LINFILE SEED SECONDS OUT [first last]: three tree equations sum b t_p t_q = 0 (p, q the two live defects) for the linear solutions of lin12.jl.
# The mixing th of 4', 5' enters as S + r b4 b5 de de'/(b4 - r b5), r = th/(1-th): two equations in r2, r3, x6, x8, x10, w', w'' remain, then r by a formula.  BITS-bit arithmetic, damped least-norm Newton steps.
# Output lines: opening pr1 pr2 sg v[1:11] h[1:8]
include("lin12.jl"); const BITS = 220; setprecision(BigFloat, BITS)
"least-norm Newton steps in high precision (weights max(.1,|x|))"
function hpn(f, x; it=40, tol=big(10.)^(-50))
    for k in 1:it; r = f(x); all(isfinite, r) || return nothing; w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [sqrt(sum(abs2, M[i,:])) for i in eachindex(r)]; all(q .> 0) || return nothing; M = M./q; d = M'*(lu(M*M')\(r./q)); m = norm(d); m > 3 && return nothing; x -= w.*d; m < tol && return x; end; nothing
end
hid(h7::Vector{T}, th) where T = T[h7[1:5]; th; h7[6:7]]
"two equations (th = 0), and the data for th"
function two(wr, u19, lv, h7::Vector{T}, nn=nothing) where T
    q = trees17(wr, T[T.(u19); hid(h7, zero(T))], all=true); S, sc, d = q; ix(a, b) = findfirst(==((min(a,b), max(a,b))), IQ); a, b = lv; de = d.t[:,4]-d.t[:,5]; s = T[S[ix(a,a)], S[ix(a,b)], S[ix(b,b)]]; na, nb = nn === nothing ? (sqrt(big(sc[ix(a,a)])), sqrt(big(sc[ix(b,b)]))) : nn; x, y = de[a]/na, de[b]/nb; n = sqrt(val(x)^2+val(y)^2); x, y = x/n, y/n
    s11, s12, s22 = s[1]/na^2, s[2]/(na*nb), s[3]/nb^2; T[y*s11-x*s12, y*s12-x*s22], s, de[[a,b]], d, (na, nb)
end
function samph7(g); r(a, b) = a+(b-a)*rand(g); while true; a, b = r(-.4,1.6), r(-.4,1.6); min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 && abs(6a*b-4(a+b)+3) > .05 && return [a, b, r(-.5,2), r(-.5,2), r(-.5,2), r(-.5,2), r(-.5,2)]; end; end
function solve2(f, h; it=60)
    sf(h) = try q = f(h); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
    r = sf(h); r === nothing && return h, Inf; n = norm(r); la = big(1e-2)
    for k in 1:it; M = ForwardDiff.jacobian(f, h); all(isfinite, M) || return h, Inf; w = max.(big(.1), abs.(h)); M = M.*w'; G = M*M'; ok = false
        for q in 1:9; d = -w.*(M'*((G+la*(G[1,1]+G[2,2])*I)\r)); m = maximum(abs.(d./w)); m > .3 && (d *= .3/m); s = sf(h+d); if s !== nothing && norm(s) < n; ok = true; h += d; slow = norm(s) > .999n; n = norm(s); r = s; la = max(la/10, big(1e-60)); slow && k > 15 && return h, n; break; end; la = max(8la, big(1e-12)); end
        (!ok || n < 1e-40) && break; end; h, n
end
if abspath(PROGRAM_FILE) == @__FILE__
    O = [parse.(BigFloat, split(l)) for l in eachline(ARGS[1])]; Ls = readlines(ARGS[2]); g = MersenneTwister(parse(Int, ARGS[3])); Tm = parse(Float64, ARGS[4]); out = ARGS[5]; isfile(out) && error("exists"); length(ARGS) > 6 && (Ls = Ls[parse(Int, ARGS[6]):min(end, parse(Int, ARGS[7]))])
    LS = Any[]; for (i, l) in enumerate(Ls); q = split(l); k, p1, p2, sg = parse.(Int, q[1:4]); v = parse.(BigFloat, q[5:15]); wr = O[k][7:9]; pr = (p1, p2); v = try hpn(v->join12(wr, v, pr, sg), v) catch e; e isa ERRS || rethrow(); nothing end; v === nothing && (println("linear ", i, " does not converge"); continue); f = try info(wr, v, pr, sg, h=BigFloat.(H0)) catch e; e isa ERRS || rethrow(); nothing end; (f === nothing || !f.real) && (println("linear ", i, " not usable"); continue)
        println("linear ", i, " op ", k, " dead ", pr, " sg ", sg, " v ", round.(Float64.(v), digits=4), " ", map(x->x isa Number ? round(x, sigdigits=2) : x, f)); flush(stdout); (f.mo < 1e-30 && f.dead < 1e-30 && f.gap > 1e-4) && push!(LS, (i, k, pr, sg, wr, v, tou(wr, v, pr, sg), [a for a in 1:4 if !(a in pr)])); end
    println("usable ", length(LS)); io = open(out, "w"); t0 = time(); n = c = 0; hist = Dict{Int,Vector{Int}}()
    while time()-t0 < Tm && length(LS) > 0; global n, c; n += 1; i, k, pr, sg, wr, v, u, lv = rand(g, LS); hs = get!(hist, i, [0, 0]); hs[1] += 1; h0 = BigFloat.(samph7(g)); nn = try two(wr, u, lv, h0)[5] catch e; e isa ERRS || rethrow(); continue end; f(h) = two(wr, u, lv, h, nn)[1]; h, r = solve2(f, h0);       # scales fixed at the start: otherwise points with a weight near 0 look like zeros
         r < 1e-30 || continue; h = try hpn(f, h) catch e; e isa ERRS || rethrow(); nothing end; h === nothing && continue
        _, s, de, d = two(wr, u, lv, h); ka = abs(de[1]) > abs(de[2]) ? s[1]/de[1]^2 : s[3]/de[2]^2; b4, b5 = d.b[13], d.b[14]; rq = ka*b4/(b5*(ka-b4)); th = rq/(1+rq); H = hid(h, th); S, sc, e = try trees17(wr, [u; H], all=true) catch e; e isa ERRS || rethrow(); continue end; rel = maximum(abs.(S)./max.(sc, 1e-300)); bl = [abs(e.b[i]) for i in eachindex(e.b) if !(i-1 in pr)]; nd = e.n[[1:13; 15:length(e.n)]]; gp = minimum(abs(nd[i]-nd[k]) for i in eachindex(nd) for k in 1:i-1)
        c += 1; hs[2] += 1; println("ZERO ", c, " linear ", i, " S ", Float64(maximum(abs.(S))), " b ", round(Float64(minimum(bl)), sigdigits=2), " to ", round(Float64(maximum(bl)), sigdigits=2), " gap ", round(Float64(gp), sigdigits=2), " h ", round.(Float64.(H), digits=4), " time ", round(time()-t0), " starts ", n); println(io, k, " ", pr[1], " ", pr[2], " ", sg, " ", join(string.(v), " "), " ", join(string.(H), " ")); flush(io); flush(stdout); end
    println("END starts ", n, " zeros ", c, " per linear solution (starts, zeros) ", sort(collect(hist)))
end
