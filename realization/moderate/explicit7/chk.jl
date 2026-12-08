# julia chk.jl 11|12 K marksfile: rank of the Jacobian at random points, with the directions that do not change the equations (two precisions)
include("red12.jl")
w = parse(Int, ARGS[1]); K = parse(Int, ARGS[2]); mk = parse.(Float64, split(first(l for l in eachline(ARGS[3]) if startswith(l, "$K ")))[2:end]); setprecision(256); R = w == 11 ? R11 : R12
for op in (5, 2), sd in 1:2
    p = R(BigFloat, op, K, mk); pf = R(Float64, op, K, mk); v = start(pf, MersenneTwister(sd)); f(z) = eqs(p, z); t = @elapsed(J = ForwardDiff.jacobian(f, BigFloat.(v))); fl(z) = eqs(pf, z); Jf = ForwardDiff.jacobian(fl, v); tf = @elapsed(for _ in 1:20; ForwardDiff.jacobian(fl, v); end)
    s = eigen(Symmetric(Float64.(J'*J))); sv = svdvals(Float64.(J)); @printf("opening %d seed %d: unknowns %d equations %d, double and 256 bits differ by %.1e (residual %.1e), %.2f ms per Jacobian\n singular values %s\n", op, sd, length(v), size(J, 1), norm(Jf-J)/norm(J), norm(fl(v)-f(BigFloat.(v))), 50tf, join([@sprintf("%.0e", z) for z in sv], " "))
    N = svd(Float64.(J); full=true).V[:, count(sv .> 1e-11*sv[1])+1:end]; P = sum(abs2, N; dims=2)[:]; println(" weights of the unknowns in the null space (dimension $(size(N, 2))): ", join(["$a:$(round(b, digits=3))" for (a, b) in zip(names(p), P) if b > 1e-6], " ")); flush(stdout)
end
