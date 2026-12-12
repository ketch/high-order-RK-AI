# to2.jl (rk_explicit34): to.jl with random starts repeated until the equations can be evaluated (complex dropped node etc.)
# julia to.jl WORD opening K marks seed seconds: test of redo.jl: numbers of unknowns and equations, derivatives against difference quotients in 300 bits, and the groups solved one after the other from random starts; singular values at the solutions (ranks)
include(get(ENV, "RED", "redo")*".jl"); include("dd.jl"); (@isdefined initg) || (initg(q, v, g, rng) = v); BLAS.set_num_threads(1); wd = ARGS[1]; K = parse(Int, ARGS[3]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[4]) if startswith(l, "$K ")][1]; rng = MersenneTwister(parse(Int, ARGS[5])); P = RK(Float64, parse(Int, ARGS[2]), wd, K, mk); Q = RK(DD, parse(Int, ARGS[2]), wd, K, DD.(mk)); G = groups(P); n = length(start(P, rng))
function gstart(); for _ in 1:10000; v = start(P, rng); ok = try; eqs(P, v); true; catch x; x isa ERRS || x isa DomainError || rethrow(); false; end; ok && return v; end; error("no start"); end
println("layout ", layout(wd), " unknowns $n (scalings: $(length(P.hom))), groups $G, I ", P.p.I); v = gstart(); r = eqs(P, v); rd = Float64.(eqs(Q, DD.(v))); println("equations ", length(r), " error of double precision ", norm(r-rd)/norm(rd)); M = jaco(QF(P, G[end]), v); s = randn(rng, n); h = 1e-9; dq = (Float64.(eqs(Q, DD.(v) .+ DD.(h .* s)) .- eqs(Q, DD.(v) .- DD.(h .* s))))./2h; println("derivatives ", norm(M*s-dq)/norm(dq)); flush(stdout)
t0 = time(); lim = parse(Float64, ARGS[6]); cnt = zeros(Int, length(G), 2); shown = zeros(Int, length(G))
while time()-t0 < lim
    v = gstart()
    for j in eachindex(G)
        f = QF(P, G[j]); g = ddres(z -> eqs(Q, z; nmax=G[j])[1:G[j]]); ok = false
        for t in 1:15; cnt[j, 2] += 1; u = v .+ (t == 1 ? 0.0 : .05t) .* randn(rng, n); if j > 1 && t > 1; u, r = lmd(QF(P, G[j-1]), ddres(z -> eqs(Q, z; nmax=G[j-1])[1:G[j-1]]), u; it=50); r < 1e-9 || continue; end; u = try; initg(P, u, j, rng); catch x; x isa ERRS || x isa DomainError || rethrow(); u; end; z, r = lmd(f, g, u; it=300); if r < 1e-10 && maximum(abs, z) < 30; v = z; ok = true; break; end; end
        ok || break; cnt[j, 1] += 1; if shown[j] < 2; shown[j] += 1; s = svdvals(jaco(f, v)*Diagonal(max.(.2, abs.(v)))); println("group $j, equations $(G[j]): singular values ", join([@sprintf("%.0e", x) for x in s], " ")); flush(stdout); end
    end
end
println("solved/tries ", [(cnt[j, 1], cnt[j, 2]) for j in eachindex(G)])
