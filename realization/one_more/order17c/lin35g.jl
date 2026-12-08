# lin35g.jl SEED SECONDS OUT: zeros of the good branch; lines: de sg q[1:9] X y7 y8
include("red35g.jl"); safe2(f) = try f() catch e; e isa ERRS ? nothing : rethrow() end
gapn(x) = minimum(abs(x[i]-x[k]) for i in eachindex(x) for k in 1:i-1)
okleft(n) = maximum(abs.(n)) < 6 && gapn([0; n]) > 1e-3
function smp(g, de, st); rr(a, b) = a+(b-a)*rand(g)
    u = [rr(.2,1.8), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.), rr(-.5,2.)]; st[1] += 1; u, f = lm(u->left2(u, de)[4], u, it=80); f < 1e-9 || return; L = safe2(()->left2(u, de)); L === nothing && return; okleft(L[1]) || return; st[2] += 1; C = Tuple{Float64,Vector{Float64}}[]
    for _ in 1:400; d, c, D = rr(.25,1.2), rr(.1,.9), .35randn(g); r = safe2(()->core5(L, d, c, D, de)); (r === nothing || !all(isfinite, r[1])) && continue; push!(C, (norm(r[1]), [d, c, D])); end; sort!(C, by=first); [[u; x[2]] for x in C[1:min(4, end)]]
end
if abspath(PROGRAM_FILE) == @__FILE__
    g = MersenneTwister(parse(Int, ARGS[1])); Tm = parse(Float64, ARGS[2]); out = ARGS[3]; isfile(out) && error("exists"); io = open(out, "w"); t0 = time(); st = zeros(Int, 7); fs = Float64[]; tl = t0
    rep() = println("starts, left, runs, zeros A, usable A, zeros B, kept ", st, " quantiles ", isempty(fs) ? "" : round.(sort(fs)[max.(1, round.(Int, length(fs)*[.01,.1,.5]))], sigdigits=2), " time ", round(time()-t0))
    while time()-t0 < Tm; global tl; de = rand(g, 2:4); S = smp(g, de, st); S === nothing && continue
        for q in S; st[3] += 1; q, f = lm(q->eqA(q, de), q, it=120); push!(fs, f); f < 1e-9 || continue; st[4] += 1; L = left2(q[1:6], de); K = core5(L, q[7], q[8], q[9], de); n = [L[1]*q[7]; K[3]]; (gapn([0; n]) > 1e-3 && maximum(abs.(n)) < 10 && .03 < abs(q[8]) < 3) || (st[4] <= 30 && println("A degenerate ", de, " ", round.(q, digits=4), " n ", round.(n, digits=4)); continue); st[5] += 1; s, p, di = xy8(K, 1); st[5] < 15 && println("A ", de, " q ", round.(q, digits=4), " n ", round.(n, digits=4), " s p di ", round.([s, p, di], sigdigits=3)); di > 0 || continue
            for sg in (1, -1); z, f = lm(q->eqB(q, de, sg), q, it=150); f < 1e-9 || continue; st[6] += 1; L = left2(z[1:6], de); e = E5g(L, z[7], z[8], z[9], de, sg); n = [0; 1; L[1]*z[7]; e[4]; e[5]; 1-e[3]; 1-z[8]]; gp = gapn(n); (gp > 1e-4 && maximum(abs.(n)) < 10 && .03 < abs(z[8]) < 3) || continue; st[7] += 1
                println("ZERO ", st[7], " dead ", de, " ", sg, " f ", round(f, sigdigits=2), " q ", round.(z, digits=4), " X ", round(e[3], digits=4), " n ", round.(n[3:10], digits=4), " gap ", round(gp, sigdigits=2), " t ", round(time()-t0)); println(io, de, " ", sg, " ", join(z, " "), " ", e[3], " ", e[4], " ", e[5]); flush(io); flush(stdout); end; end
        if time()-tl > 60; tl = time(); rep(); flush(stdout); end; end
    println("END"); rep()
end
