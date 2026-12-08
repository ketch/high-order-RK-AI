# julia rsw.jl WORD opening K marksfile seed NAME seconds: zeros of redw.jl, all equations at once, by Newton paths (nf.jl) from random points. Output data/NAME.zeros.jsonl (for hpw.jl). Environment: NST (steps), NZ, RR; METH=lm: Levenberg-Marquardt (lmd) instead
include(get(ENV, "RED", "redw")*".jl"); include("dd.jl"); include("nf.jl")
function main()
    wd = ARGS[1]; op = parse(Int, ARGS[2]); K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; sd = parse(Int, ARGS[5]); name = ARGS[6]; lim = parse(Float64, ARGS[7]); NST = parse(Int, get(ENV, "NST", "400")); NZ = parse(Float64, get(ENV, "NZ", "1e9")); lm = get(ENV, "METH", "nf") == "lm"
    BLAS.set_num_threads(1); rng = MersenneTwister(sd); P = RK(Float64, op, wd, K, mk); Q = RK(DD, op, wd, K, DD.(mk)); G = groups(P); n = G[end]; f = QF(P, n); g = ddres(z -> eqs(Q, z)); cnt = Dict{Symbol,Int}(); t0 = time(); tp = t0; t = 0; nz = 0; st = 0; best = Inf; med = Float64[]; println("word $wd e $(P.e) K $K unknowns $(length(start(P, rng))) groups $G"); flush(stdout)
    while time()-t0 < lim && nz < NZ
        t += 1; v = isdefined(Main, :startc) ? startc(P, rng) : start(P, rng); z, r, k, why = lm ? (lmd(f, g, v; it=300, pat=12, tol=1e-12)..., 0, :lm) : nflow(f, g, v; nst=NST, renorm=z -> hnorm(P, z)); st += k; push!(med, r); best = min(best, r)
        if r < 1e-5; z, r = lmd(f, g, z; it=50, pat=10, la=1e-8, tol=1e-12); why = r < 1e-10 ? :zero : :stop; end; cnt[why] = get(cnt, why, 0)+1
        if why == :zero
            D = eqs(Q, DD.(z); detail=true); s = Float64.(D.sizes); sv = svdvals(jaco(f, z)); cx = maximum(abs.(imag.(enodes(P, D))); init=0.0); good = cx == 0 && minimum(abs, s) > 1e-9; nz += good
            @printf("%s t %d r %.0e steps %d sv %.0e %.0e sizes %s d %.3f a %.3f x %s complex %.1e; %.0f s\n", good ? "zero" : "degenerate", t, r, k, sv[1], sv[end], join([@sprintf("%.0e", a) for a in s], " "), z[1], z[2], round.(z[3:1+P.p.I], digits=3), cx, time()-t0); flush(stdout)
            open("data/$name.$(good ? "zeros" : "degen").jsonl", "a") do h; println(h, "{\"op\":$op,\"w\":\"$wd\",\"e\":$(P.e),\"K\":$K,\"I\":$(P.p.I),\"mk\":$mk,\"RR\":\"$RR\",\"v\":$z}"); end
        end
        if time()-tp > 30; tp = time(); println("$t starts, ", join(["$a $b" for (a, b) in cnt], ", "), "; best $(round(best, sigdigits=2)), median residual $(round(sort(med)[length(med)÷2+1], sigdigits=2)), steps per start $(st÷t), zeros $nz, $(round(Int, time()-t0)) s"); flush(stdout); end
    end
end
main()
