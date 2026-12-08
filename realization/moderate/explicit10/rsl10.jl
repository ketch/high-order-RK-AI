# julia rsl10.jl WORD opening K marks seed NAME seconds: zeros of the semi-lifted equations (sl.jl) with the damped Newton iteration nle; a zero is polished with redq.jl and written to data/NAME.zeros.jsonl (for hpl.jl)
# NIT, LMIN, SMAX: parameters of nle; NZ: stop after NZ zeros
include("sl.jl"); en(a, b) = parse(Float64, get(ENV, a, b)); const NIT = Int(en("NIT", "300")); const LMIN = en("LMIN", "1e-4"); const SMAX = en("SMAX", ".5"); const NZ = en("NZ", "1e9"); const LM0 = Int(en("LM0", "0"))
function main()
    wd = ARGS[1]; op = parse(Int, ARGS[2]); K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; rng = MersenneTwister(parse(Int, ARGS[5])); name = ARGS[6]; lim = parse(Float64, ARGS[7]); BLAS.set_num_threads(1)
    s = SL(Float64, op, wd, K, mk); f = SF(s); q = s.q; Q = RK(DD, op, wd, K, DD.(mk)); G = groups(q)[end]; GI = groups(q; ind=true)[end]; h = QF(q, G); g = ddres(z -> eqs(Q, z)); v = start(s, rng); r = f(v); println("word $wd e $(q.e) m $(q.m) b $(s.b) unknowns $(length(v)) equations $(length(r)); redq: $(length(start(q, rng))), $GI"); t1 = @elapsed(for _ in 1:10; f(v); end)/10; jaco(f, v); t2 = @elapsed(for _ in 1:10; jaco(f, v); end)/10
    M = jaco(f, v); M2 = ForwardDiff.jacobian(f, v); println("residual $(1e3t1) ms, Jacobian $(1e3t2) ms, error of the Jacobian ", maximum(abs, M .- M2), " sv ", round.(svdvals(M)[[1, end]], sigdigits=2)); flush(stdout); why = Dict{Symbol,Int}(); st = 0; t = 0; nz = 0; nd = 0; best = Float64[]; t0 = time(); tp = t0
    while time()-t0 < lim && nz < NZ
        t += 1; v = start(s, rng); LM0 > 0 && ((v, _) = lmd(f, f, v; it=LM0, pat=5)); v, d, k, y = nle(f, f, v; it=NIT, tol=1e-9, lmin=LMIN, smax=SMAX, vmax=60.0); st += k; why[y] = get(why, y, 0)+1; isfinite(d) && push!(best, d)
        if y == :ok || d < 1e-5
            M = jaco(f, v); sv = svdvals(M); z = try tored(s, v) catch x; x isa ERRS ? nothing : rethrow() end; z === nothing && continue; r0 = safe(g, z); z1, r1 = lmd(h, g, z; it=100, pat=20, la=1e-8); sv2 = svdvals(jaco(h, z1)); D = eqs(Q, DD.(z1); detail=true); ss = Float64.(D.sizes); im1 = maximum(abs.(imag.(enodes(q, eqs(q, z1; detail=true)))); init=0.0); good = r1 < 1e-10 && sv2[GI] > 1e-7 && minimum(ss) > 1e-9 && im1 == 0; nz += good; nd += !good
            @printf("%s t %d steps %d step %.0e sv %.0e %.0e; redq %.0e -> %.0e, moved %.0e, sv %.0e %.0e imag %.1g v %s sizes %s; %.0f s\n", good ? "zero" : "degenerate", t, k, d, sv[1], sv[end], r0 === nothing ? NaN : norm(r0), r1, maximum(abs, z1 .- z), sv2[1], sv2[GI], im1, round.(z1, digits=3), join([@sprintf("%.0e", a) for a in ss], " "), time()-t0); flush(stdout)
            good && open("data/$name.zeros.jsonl", "a") do o; println(o, "{\"op\":$op,\"w\":\"$wd\",\"e\":$(q.e),\"K\":$K,\"I\":$(q.p.I),\"mk\":$mk,\"RR\":\"$RR\",\"v\":$z1}"); end
        end
        if time()-tp > 30; tp = time(); b = sort(best); println("$t starts, $st steps, $why, zeros $nz, degenerate $nd, least Newton steps ", join([@sprintf("%.0e", a) for a in b[1:min(6, end)]], " "), " $(round(Int, time()-t0)) s"); flush(stdout); end
    end
end
main()
