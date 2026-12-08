# qa.jl IN LINES.. : live data of joint zeros w (53): nodes, weights, t, contributions to the five tree sums
using Random, Printf; rng = MersenneTwister(1); include("../tree22.jl")
for l in parse.(Int,ARGS[2:end])
    w = zofw(rdd.(split(readlines(ARGS[1])[l]))); setz!(w); a = projD(Fz,w,RZ,pinvF(Fz,f64(w),RZ)); println("== zero ",l," projected ",a[2]); z = a[1]; t0 = time(); b = better(z,40.); z = b[1]; println("merit ",b[2:end]); Q = lv(z); P = precond5(f6(Q)); n = [Q.cl;Q.y]; e = f64([Q.b1;Q.eta]); t = f64([Q.t;Q.tr./Q.eta]); X = hcat([[[i==a ? 1. : 0. for i in 1:6];-f64(Q.rho[:,a]./Q.eta)] for a in 2:6]...)*P'
    println("whitened sums ",round.(P*f64(raw5(Q)),sigdigits=3)," t2 ",sum(e.*t.^2)/sum(abs.(e).*t.^2)," k ",round.(f64(Q.Z.k),sigdigits=3))
    for i in eachindex(e); @printf("%3d y %8.4f b %10.2e t %10.2e b t^2 %10.2e   %s\n",i,Float64(n[i]),e[i],t[i],e[i]*t[i]^2,join([@sprintf("%9.2e",e[i]*t[i]*X[i,k]) for k in 1:5]," ")); end
    t0 = time(); for _ in 1:20; lv(f64(z)); end; t1 = time(); for _ in 1:20; lv(z); end; t2 = time(); for _ in 1:20; Fz(f64(z)); end; t3 = time(); for _ in 1:5; pinvF(Fz,f64(z),RZ); end; t4 = time(); println("times: live F64 ",(t1-t0)/20," DD ",(t2-t1)/20," Fz ",(t3-t2)/20," pinvF ",(t4-t3)/5); flush(stdout)
end
