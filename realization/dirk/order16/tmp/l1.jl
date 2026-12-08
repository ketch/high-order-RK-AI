include("../half16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); t0=time(); n=0
f(q) = t7([q[1:2]; zero(q[1])+.1; zero(q[1])+.15; q[3:7]], q[8], q[9]).E
while time()-t0 < parse(Float64,ARGS[2])
    global n += 1
    q = [rand(rng); 3randn(rng); randn(rng)*.4; rand(rng)*1.2; rand(rng)*1.2; randn(rng)*.4; rand(rng)*1.2; rand(rng)*1.2; rand(rng)*1.2]
    r = try; lm(f,q;maxit=100); catch e; continue; end
    q, res, it = r
    if res < 1e-10
        H = t7([q[1:2];.1;.15;q[3:7]],q[8],q[9]); sv = svdvals(ForwardDiff.jacobian(f,q))
        @printf("th %.4f x: %s  k6 %.3f k8 %.3f k10 %.3f t %.3g %.3g sv5 %.1e\n", q[2], string(round.(H.x[5:10],digits=4)), H.k[6],H.k[8],H.k[10],H.t9,H.t10,sv[5])
    end
end
println("starts ",n)
