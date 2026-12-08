# lin35c.jl SEED SECONDS OUT: zeros of eq8 (red35.jl); lines: de q[1:9] X y7 y8
include("red35.jl")
gapn(x) = minimum(abs(x[i]-x[k]) for i in eachindex(x) for k in 1:i-1)
okleft(n) = maximum(abs.(n)) < 6 && gapn([0; n]) > 1e-3
function smp(g, de, st); rr(a, b) = a+(b-a)*rand(g)
    u = [rr(.2,1.8), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.)]; st[1] += 1; u, f = lm(u->left2(u, de)[4], u, it=80); f < 1e-9 || return; L = safe2(()->left2(u, de)); L === nothing && return; okleft(L[1]) || return; st[2] += 1; C = Tuple{Float64,Vector{Float64}}[]
    for _ in 1:400; d, c, D = rr(.25,1.2), rr(.1,.9), .35randn(g); r = safe2(()->right5(L, d, c, D, de)); (r === nothing || !all(isfinite, r[1]) || abs(r[2]) > 3) && continue; push!(C, (norm(r[1]), [d, c, D])); end
    sort!(C, by=first); [[u; x[2]] for x in C[1:min(4, end)]]
end
safe2(f) = try f() catch e; e isa ERRS ? nothing : rethrow() end
function check(q, de)
    L = left2(q[1:6], de); r, X, s, p, j, m = right5(L, q[7], q[8], q[9], de); di = s^2-4p; di < 0 && return nothing; i = argmax([abs(j[1,1])+abs(j[2,1]), abs(j[1,2])+abs(j[2,2])]); ya, yb = (s+sqrt(di))/2, (s-sqrt(di))/2; n = [L[1]*q[7]; ya; yb]; (X=X, n=n, gap=gapn([0; n]), jm=norm(j))
end
if abspath(PROGRAM_FILE) == @__FILE__
    g = MersenneTwister(parse(Int, ARGS[1])); Tm = parse(Float64, ARGS[2]); out = ARGS[3]; isfile(out) && error("exists"); io = open(out, "w"); t0 = time(); st = zeros(Int, 5); fs = Float64[]; tl = t0
    while time()-t0 < Tm; global tl; de = rand(g, 2:4); S = smp(g, de, st); S === nothing && continue
        for q in S; st[3] += 1; q, f = lm(q->eq8(q, de), q, it=150); push!(fs, f); f < 1e-9 || continue; st[4] += 1; z = check(q, de); z === nothing && continue; (z.gap > 1e-4 && maximum(abs.(z.n)) < 10 && .03 < abs(q[8]) < 3 && abs(z.X) < 10) || (st[4] <= 20 && println("degenerate ", de, " q ", round.(q, digits=4), " X ", round(z.X, sigdigits=3), " n ", round.(z.n, digits=4)); continue); st[5] += 1
            println("ZERO ", st[5], " dead ", de, " f ", round(f, sigdigits=2), " q ", round.(q, digits=4), " X ", round(z.X, digits=4), " n ", round.(z.n, digits=4), " gap ", round(z.gap, sigdigits=2), " t ", round(time()-t0)); println(io, de, " ", join(q, " "), " ", z.X, " ", z.n[7], " ", z.n[8]); flush(io); flush(stdout); end
        if time()-tl > 60; tl = time(); println("starts, left, runs, zeros, kept ", st, " quantiles ", round.(sort(fs)[max.(1, round.(Int, length(fs)*[.01,.1,.5]))], sigdigits=2), " time ", round(time()-t0)); flush(stdout); end; end
    println("END ", st)
end
