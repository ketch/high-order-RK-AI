include("../sys13.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); t0 = time(); n = 0; tr = 0; nc = 0; tmax = parse(Float64,ARGS[2]); io = open(ARGS[3],"a")
while time()-t0<tmax
    c = .02 .+.96rand(rng,5); sep([0;c])<.04 && continue; r = lm(leq,c;maxit=60,stepmax=.1); c = r[1]; global tr += 1; (r[2]<1e-11 && sep([0;c])>.01 && maximum(abs.(c.-.5))<.7) || continue; global nc += 1
    sv0 = svdvals(ForwardDiff.jacobian(leq,c)); r13 = left5(c).e[2]; nc<=6 && println("leq ok ",round.(c,digits=3)," sv ",round.(sv0,sigdigits=2)," e2 ",r13," it ",r[3])
    for q in completions(c)
        res = norm(ft(q)); nds,k = nd(q); s = sep(nds); (res<1e-7 && s>3e-3 && maximum(abs.(nds.-.5))<1) || continue; global n += 1; sv = svdvals(ForwardDiff.jacobian(ft,q))
        n<=25 && @printf("res %.0e sep %.1e k %.3f nodes %s max %.0f sv %s\n",res,s,k,string(round.(nds,digits=3)),maximum(abs,q),string(round.(sv[9:13],sigdigits=2))); println(io,join(q," ")); flush(io); flush(stdout)
    end
end
println("starts ",tr," left ",nc," zeros ",n)
