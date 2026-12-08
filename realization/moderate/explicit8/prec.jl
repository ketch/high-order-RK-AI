# julia prec.jl e K marksfile: where does redh.jl lose digits? Relative errors (double precision against 300 bits) of the functionals of the stages and of the spaces, at random points improved by 60 steps
include("redh.jl"); e, K = parse.(Int, ARGS[1:2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; BLAS.set_num_threads(1); setprecision(300)
P = RG(Float64, 5, e, K, mk); Q = RG(BigFloat, 5, e, K, BigFloat.(mk)); rng = MersenneTwister(3); f(z) = eqs(P, z); er(a, b) = @sprintf("%.0e", Float64(norm(a .- b)/norm(b)))
for t in 1:6
    v, r = lmg(f, start(P, rng); geo=false, it=60, pat=60); a = eqs(P, v; detail=true); b = eqs(Q, BigFloat.(v); detail=true)
    println("|r| ", @sprintf("%.1e", r), " errors: r ", er(a.r, b.r), " parts ", join([@sprintf("%.0e", abs(Float64(x-y))) for (x, y) in zip(a.r, b.r)], " "), "\n   stages ", join(["$(x[1])$(x[2]) $(er(x[3], y[3]))"*(x[1] == :single ? "" : "/$(er(x[4], y[4])) F $(er(x[5], y[5]))") for (x, y) in zip(a.L, b.L)], ", "), "\n   last U ", er(a.S2, b.S2), " sizes ", join([@sprintf("%.0e", z) for z in a.sizes], " "), " psi ", join([er(x, y) for (x, y) in zip(a.raw, b.raw)], " ")); flush(stdout)
end
