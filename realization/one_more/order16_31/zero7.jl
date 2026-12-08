# zero7.jl LINFILE GRIDFILE ZFILE: Newton's method in 300-bit arithmetic for the seven equations (red8.jl) from the output of grid31.cpp, then th from the eighth (Moebius function of th/(1-th)); writes zeros for build31.jl
include("nl31r.jl"); setprecision(BigFloat, 300); L = readl(ARGS[1]); out = ARGS[3]; isfile(out) && error("exists"); io = open(out, "w"); n = 0
for l in eachline(ARGS[2]); global n; q = split(l); i = parse(Int, q[1]); y = parse.(BigFloat, q[3:9]); cs, v = L[i]; G = mid31(v, cs); n += 1; st = 1.; ok = false; hist = Float64[]
    try for it in 1:40; r = f7(v, y, G)[1]; M = ForwardDiff.jacobian(k->f7(v, k, G)[1], y); s = maximum(abs.(M), dims=2)[:]; d = -((M./s)\(r./s)); st = Float64(maximum(abs.(d)./max.(abs.(y), .01))); push!(hist, st); y += min(1., .2/st)*d; st < 1e-60 && (ok = true; break); st > 1e3 && break; end; catch e; e isa ERRS || rethrow(); end
    ok || (println(n, " lin ", i, " no convergence, steps ", round.(hist[1:min(6,end)], sigdigits=2)); continue)
    p = parts(v, full(y), G); j = argmax(abs.(p.de)); s(f) = (th = f/(1+f); pp = parts(v, full(y, th), G); sum(pp.S[j == 1 ? 1 : 3])+pp.g*pp.de[j]^2); f = BigFloat[.3, -2.7, 5.1]; a = s.(f)      # s = (A+B f)/(1+C f)
    A, B, C = [ones(3) f -a.*f]\a; ph = -A/B; th = ph/(1+ph); h = full(y, th); r, sca = tree8(v, h, G); w = tree8(v, h, G, all=true)[3].b; println(n, " lin ", i, " th ", Float64(th), " all eight, relative ", Float64(maximum(abs.(r)./sca)), " gap ", gap8(Float64.(v), Float64.(h), lift(G, Float64)), " weights ", Float64(minimum(abs.(w))), " to ", Float64(maximum(abs.(w))), " moved ", Float64(maximum(abs.(y-parse.(BigFloat, q[3:9])))), " y ", round.(Float64.(y), digits=5))
    println(io, i, " ", join(string.(h), " "))
end
close(io)
