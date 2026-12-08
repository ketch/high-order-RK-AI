# julia th.jl e K marksfile: sizes, time, and the Jacobian of redh.jl against difference quotients in 300 bits, at a random point and after 30 steps of the iteration; boxed variables
include("redh.jl"); using InteractiveUtils; e, K = parse.(Int, ARGS[1:2]); mk = [parse.(Float64, split(l)[2:end]) for l in eachline(ARGS[3]) if startswith(l, "$K ")][1]; BLAS.set_num_threads(1); setprecision(300)
P = RG(Float64, 5, e, K, mk); Q = RG(BigFloat, 5, e, K, BigFloat.(mk)); rng = MersenneTwister(3); f(z) = eqs(P, z); F(z) = eqs(Q, z)
io = IOBuffer(); code_warntype(io, eqs, (typeof(P), Vector{Float64})); txt = String(take!(io)); println("boxed variables: ", join(unique([m.match for m in eachmatch(r"\S+::Core\.Box", txt)]), " "))
for t in 1:4
    v = start(P, rng); t > 1 && ((v, _) = lmg(f, v; geo=false, it=30, pat=30)); r = f(v); M = ForwardDiff.jacobian(f, v); tm = @elapsed for _ in 1:20; ForwardDiff.jacobian(f, v); end; te = @elapsed for _ in 1:50; f(v); end
    V = BigFloat.(v); R = F(V); u = randn(rng, length(v)); h = big"1e-30"; d = Float64.((F(V .+ h .* u) .- F(V .- h .* u)) ./ 2h); sv = svdvals(M)
    @printf("e %d unknowns %d equations %d |r| %.2e, error of r %.1e, of the derivative %.1e (relative), singular values %.1e .. %.1e, Jacobian %.2f ms, evaluation %.3f ms, sizes %s\n", e, length(v), length(r), norm(r), norm(Float64.(R)-r)/norm(r), norm(M*u-d)/norm(d), sv[1], sv[end], 50tm, 20te, join([@sprintf("%.0e", z) for z in eqs(P, v; detail=true).sizes], " ")); flush(stdout)
end
