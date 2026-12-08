# julia t7.jl opening: red7.jl in double precision against 300 bits (values, derivatives), time of one Jacobian
include("red7.jl"); include("dd.jl"); setprecision(300); op = parse(Int, ARGS[1]); MK = [parse.(Float64, split(l)[2:end]) for l in eachline("marks.txt") if startswith(l, "10 ")][1]
P = R7(Float64, op, 10, MK); Q = R7(BigFloat, op, 10, MK); DP = R7(DD, op, 10, MK); rng = MersenneTwister(1); n = 0
while n < 5
    v = start(P, rng); r = safe(z -> eqs(P, z), v); r === nothing && continue; global n += 1; R = eqs(Q, BigFloat.(v)); M = ForwardDiff.jacobian(z -> eqs(P, z), v); H = BigFloat(10)^-40; u = randn(rng, length(v)); dR = (eqs(Q, BigFloat.(v) .+ H .* u) .- R) ./ H
    @printf("r %s | error %.0e | double-double %.0e | derivative error %.0e of %.0e\n", join([@sprintf("%.1e", x) for x in r], " "), norm(Float64.(r .- R)), norm(Float64.(BigFloat.(eqs(DP, DD.(v))) .- R)), norm(M*u .- Float64.(dR)), norm(M*u))
end
v = start(P, rng); f = z -> eqs(P, z); ForwardDiff.jacobian(f, v); t = @elapsed for _ in 1:200; ForwardDiff.jacobian(f, v); end; println("Jacobian ", 1e3t/200, " ms")
fd = ddres(z -> eqs(DP, z)); fd(v); t = @elapsed for _ in 1:200; fd(v); end; println("double-double residual ", 1e3t/200, " ms"); t = @elapsed for _ in 1:200; f(v); end; println("residual ", 1e3t/200, " ms")
