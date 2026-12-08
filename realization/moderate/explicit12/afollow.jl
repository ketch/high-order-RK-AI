# julia afollow.jl pool.jsonl WORD op K marks: equation (A) at the points of E11, Section 7: effect of the arbitrary signs of the homogeneous coordinates on its value; then (A) is led to 0 along a ray (nf.jl) while all other equations stay solved
include("redu1.jl"); include("dd.jl"); include("nf.jl"); BLAS.set_num_threads(1)
wd = ARGS[2]; op = parse(Int, ARGS[3]); K = parse(Int, ARGS[4]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[5]) if startswith(l, "$K ")][1]; P = RK(Float64, op, wd, K, mk); Q = RK(DD, op, wd, K, DD.(mk)); G = groups(P); n = G[end]; iA = G[end-1]; f = QF(P, n); g = ddres(z -> eqs(Q, z)); n0 = 1+P.p.I; hb = cumsum([0; P.hom]); println("groups $G, (A) is equation $iA")
for (i, l) in enumerate(readlines(ARGS[1]))
    v = parse.(Float64, split(match(r"\"v\":\[([^\]]*)\]", l)[1], ",")); r = g(v); A = r[iA]; fl = [let u = copy(v); u[n0+hb[k]+1:n0+hb[k+1]] .*= -1; g(u)[iA]/A; end for k in eachindex(P.hom)]; D = eqs(Q, DD.(v); detail=true)
    t = @elapsed (z, rr, k, why) = nflow(f, g, v; nst=400, tol=1e-9, renorm=x -> hnorm(P, x)); s = safe(g, z); if rr < 1e-6; z, rr = lmd(f, g, z; it=40, pat=10, la=1e-8, tol=1e-13); end
    @printf("point %d: A %.4f, rest %.0e, factor of A under z -> -z by group %s; path: %s, %d steps, %.0f s, A %.2e, residual %.1e, change of v %.2f, max|v| %.1f\n", i, A, norm(r[setdiff(1:n, iA)]), round.(fl, digits=3), why, k, t, s === nothing ? NaN : s[iA], rr, maximum(abs, hnorm(P, z)-hnorm(P, v)), maximum(abs, z))
    s = rr < 1e-9 ? Float64.(eqs(Q, DD.(z); detail=true).sizes) : Float64[]; isempty(s) || println("   sizes ", round.(s, sigdigits=2)); flush(stdout)
    if rr < 1e-9; F = svd(jaco(f, z)*Diagonal(max.(.2, abs.(z)))); println("   ZERO, singular values ", round.(F.S[[1, end-1, end]], sigdigits=2)); open("data/aflw.zeros.jsonl", "a") do h; println(h, "{\"op\":$op,\"w\":\"$wd\",\"e\":$(P.e),\"K\":$K,\"I\":$(P.p.I),\"mk\":$mk,\"RR\":\"$RR\",\"v\":$z}"); end; end
end
