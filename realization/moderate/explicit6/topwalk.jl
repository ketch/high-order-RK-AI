# Starting values for sp11.jl: chains (d, a, x_1..x_I) that satisfy the conditions on the chain alone (E5, Section 6: 3 equations for a tight second part), found by least squares and then spread by a random walk inside their solution set.
# julia topwalk.jl q e K ords nW marksfile seed out.txt seconds nsteps      out.txt: lines "index of the marks, d, a, x_1.."
include("sp11.jl")
function tw()
    q, e, K = parse.(Int, ARGS[1:3]); ords = parse.(Int, split(ARGS[4], ",")); nW = parse(Int, ARGS[5]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[6]) if startswith(l, "$K ")]; rng = MersenneTwister(parse(Int, ARGS[7])); out = ARGS[8]; lim = parse(Float64, ARGS[9]); ns = parse(Int, ARGS[10]); BLAS.set_num_threads(1)
    t0 = time(); nz = 0; nw = 0; t = 0
    okc(h, p) = (x = h[3:2+p.I]; m = [0; h[2]; h[2] .* p.mk]; .35 < h[1] < 1.4 && .15 < h[2] < 1.4 && maximum(abs, x .- .5) < 1.3 && mindist([x; 0; 1]) > 3e-3 && minimum(abs(1-h[1]*z-a) for z in x for a in m) > 3e-3)
    while time()-t0 < lim
        t += 1; im = rand(rng, eachindex(MK)); p = SP(Float64, q, e, K, ords, nW, MK[im]); w = p.left[end]-nW; n = sum(b for (a, b) in levels(p, w)); f(z) = topk(p, z, w); v = start(p, rng); z, r = lmg(f, [v[1:2+p.I]; randn(rng, n)]; it=80, geo=false, pat=10); r < 1e-10 && okc(z, p) || continue
        sv = svdvals(ForwardDiff.jacobian(f, z)); s = [a > 1e-8*sv[1] for a in sv]; rk = count(s); nz += 1; acc = 0; st = .1; rk0 = rk
        @printf("%d start %d: chain %s rank %d of %d x %d, singular values %s; %.0f s\n", nz, t, round.(z[1:2+p.I], digits=3), rk, size(sv, 1), length(z), join([@sprintf("%.0e", a) for a in sv[max(1, rk-1):min(end, rk+2)]], " "), time()-t0); flush(stdout)
        open(out, "a") do h
            for k in 1:ns
                M = ForwardDiff.jacobian(f, z); ww = max.(.2, abs.(z)); F = svd(M*Diagonal(ww); full=true); d = F.V[:, rk+1:end]*randn(rng, length(z)-rk); d ./= maximum(abs, d[1:2+p.I]); u, ok = correct(f, z .+ st .* ww .* d, rk; tol=1e-11); ok = ok && okc(u, p); st = clamp(ok ? 1.3st : .7st, 1e-4, .5)
                if ok; z = u; acc += 1; acc % 5 == 0 && (nw += 1; println(h, join([im; z[1:2+p.I]], " "))); end
            end
        end
        println("   walk: $acc of $ns steps accepted, last step length ", round(st, sigdigits=2), ", points written $nw"); flush(stdout)
    end
    println("end: $t starts, $nz zeros, $nw points")
end
tw()
