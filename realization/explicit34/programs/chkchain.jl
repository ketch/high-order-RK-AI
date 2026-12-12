# chkchain.jl (rk_explicit34): rank of the chain equations (group 1) of redo.jl/redup.jl at random points and at solutions, in BigFloat
# julia chkchain.jl WORD K marksfile seed ntries
include(get(ENV, "RED", "redo")*".jl"); include("dd.jl"); using ForwardDiff; setprecision(256)
wd = ARGS[1]; K = parse(Int, ARGS[2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; rng = MersenneTwister(parse(Int, ARGS[4]))
P = RK(Float64, 5, wd, K, mk); Q = RK(DD, 5, wd, K, DD.(mk)); Bq = RK(BigFloat, 5, wd, K, BigFloat.(mk)); G = groups(P); n1 = G[1]; ic = parts(P)[1]
println("word $wd K $K I $(P.p.I) e $(P.e) m $(P.m) chain equations $n1, chain unknowns $(length(ic))")
fB(x) = chain(Bq, x).r
sv(x) = (J = ForwardDiff.jacobian(fB, BigFloat.(x)); svdvals(Float64.(J)))
for t in 1:parse(Int, ARGS[5])
    v = start(P, rng); x = v[ic]
    try; println("random point: residual ", Float64(maximum(abs, fB(BigFloat.(x)))), " Float64 vs BigFloat ", Float64(maximum(abs, chain(P, x).r .- fB(BigFloat.(x)))), " sv ", join([@sprintf("%.1e", s) for s in sv(x)], " ")); catch e; println("error ", sprint(showerror, e)[1:min(end,600)]); continue; end
    z, r = lmd(QF(P, n1), ddres(y -> eqs(Q, y; nmax=n1)[1:n1]), v; it=300)
    r < 1e-10 || (println("  no solution r=$r"); continue)
    x = z[ic]; println("  solution r=$r x=", round.(x, digits=4), " sv ", join([@sprintf("%.1e", s) for s in sv(x)], " "))
    # refine in BigFloat by Newton (least squares) and recompute
    xb = BigFloat.(x); for _ in 1:30; J = ForwardDiff.jacobian(fB, xb); xb = xb .- pinv(Float64.(J); rtol=1e-8)*Float64.(fB(xb)); end
    println("  refined residual ", Float64(maximum(abs, fB(xb))), " sv ", join([@sprintf("%.1e", s) for s in sv(xb)], " "))
end
