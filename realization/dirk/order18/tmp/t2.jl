# t2.jl FILE : rank of the four tree equations on the 7-parameter family, and a trace of newtS
include("../newtS.jl"); BLAS.set_num_threads(1)
Z = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]
for (i,z) in enumerate(Z)
    i%2==0 && continue; Q = live(z); P = precond(Q); N = tang(fl,z,RK); D = P*ForwardDiff.jacobian(raw4,z)*N; println(i," T ",round.(P*raw4(z;Q=Q),sigdigits=2)," sv ",round.(svdvals(D),sigdigits=2)," sv fl ",round.(svdvals(ForwardDiff.jacobian(fl,z))[[1,16,17]],sigdigits=2))
    for m in (5,20,80); a = trycatch(()->newtS(z;maxit=m)); a===nothing && (println("   exception"); break); Qa = live(a[1]); b = [Qa.b1;Qa.eta]; println("   maxit ",m," it ",a[3]," r ",a[2]," max z ",round(maximum(abs,a[1]),digits=2)," sep ",round(sep(allnodes(Qa)),sigdigits=2)," |b| ",round(minimum(abs,b),sigdigits=2)," ",round(maximum(abs,b),sigdigits=2)," sv ",round.(svdvals(a[4]),sigdigits=2)); end; flush(stdout)
end
