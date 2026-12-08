# d45.jl SEED N LEFT POOL.. : where does Levenberg-Marquardt stop for the middle block of 45 stages
src = replace(read(joinpath(@__DIR__,"m45.jl"),String),"\nmain()\n"=>"\n"); A = copy(ARGS); empty!(ARGS); append!(ARGS,[A[1],"0","/dev/null",A[3:end]...]); include_string(Main,src,joinpath(@__DIR__,"m45.jl"))
let n = 0
while n<parse(Int,A[2])
    w = start(P,rng); w===nothing && continue; h = rand(rng,LE); h = h*((.6+.8rand(rng))/maximum(abs,h[11:14])); X = h[11:14]; q = [ra();kk();ra();kk();ra();randn(rng,2);kk();ra();randn(rng,3);kk();ra();randn(rng,4);[ra() for _ in 1:5]]; f(q) = g45(w,[q[1:18];X;q[19:23]]); n += 1; rs = Float64[]
    for k in 1:8; r = lm(f,q;maxit=100,tol=1e-12,stepmax=.3); q = r[1]; push!(rs,r[2]); (r[2]<1e-11 || r[3]<100) && break; end
    z = [w;q[1:18];X;q[19:23]]; s = svdvals(ForwardDiff.jacobian(f,q)); W5 = W5of(midr(right17(w),q[1:18])); pr = round.(f(q),sigdigits=1); println("start ",n," residuals ",round.(rs,sigdigits=2)," sv ",round.(s,sigdigits=1),"\n  x ",round.(X,digits=3)," y ",round.(q[19:23],digits=3)," a ",round.(q[1:18],digits=2),"\n  diag ",round.(diagL([X;q[19:23]],W5),digits=3)," sep L, W5 ",round(svdvals(hcat(hc(flagL([X;q[19:23]])[1:5]),W5))[end],sigdigits=2)," res ",pr); flush(stdout)
end
end
