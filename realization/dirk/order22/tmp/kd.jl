# kd.jl JOINED : how the five tree sums depend on k3', k4': singular values of the differences for random (k3',k4'), in double-double arithmetic; which weights change
include("../full47.jl"); include("../natN22.jl"); using Random, Printf
rng = MersenneTwister(1); W = [rdd.(split(l)) for l in eachline(ARGS[1])]
for (i,w) in enumerate(W[1:min(end,8)])
    a = trycatch(()->projD(FJ47,w,RJ47,pinvF(FJ47,f64(w),RJ47))); (a!==nothing && a[2]) || continue; w = a[1]; println("residual ",Float64(norm(FJ47(w))))
    f(k) = (x = copy(w); x[36:37] = DD.(k); Q = live47(x[1:37]); (r=f64(raw5(Q)), b=f64([Q.b1;Q.eta]), tr=f64(Q.tr./Q.eta))); R = [f((.05 .+.5rand(rng,2)).*rand(rng,[-1,1],2)) for _ in 1:40]; x = copy(w); P = precond5((Q = live47(x[1:37]); (b1=f64(Q.b1),eta=f64(Q.eta),t=f64(Q.t),tr=f64(Q.tr),rho=f64(Q.rho)))); A = reduce(hcat,[P*(r.r-R[1].r) for r in R[2:end]]); A = reduce(hcat,[A[:,j]/norm(A[:,j]) for j in axes(A,2)]); S = svd(A); println("zero ",i," singular values of the directions ",round.(S.S,sigdigits=3)," first direction ",round.(S.U[:,1],digits=4)," whitened sums ",round.(P*R[1].r,sigdigits=3))
    ch = [maximum(abs(r.b[j]/R[1].b[j]-1) for r in R) for j in 1:32]; println("   weights that change: ",[j for j in 1:32 if ch[j]>1e-10]); flush(stdout)
end
