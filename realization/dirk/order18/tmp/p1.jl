# p1.jl SEED SECONDS OUT WALKFILES.. : least squares for fl, the whitened tree sums and a penalty (weights near 0 or large, close nodes) whose factor decreases to 0; then newtS
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function pen(Q); b = [Q.b1;Q.eta]; nd = sort(allnodes(Q)); T = Q.tr./Q.eta; [[sqrt(1e-9+log(1+1e-6/(x^2+1e-40))) for x in b]; [sqrt(1e-9+log(1+(x/5)^2)) for x in b]; [sqrt(1e-9+log(1+1e-4/(nd[i+1]-nd[i]+1e-12)^2)) for i in 1:length(nd)-1]; [sqrt(1e-9+log(1+(x/10)^2)) for x in T]]; end
function solve(z)
    for mu in (.05,.02,.01,.004,.0015,.0005,.0001)
        for rep in 1:2; P = precond(live(z)); f(x) = (Q = live(x); [10fl(x);P*raw4(x;Q=Q);mu*pen(Q)]); z,_,_ = lm(f,z;maxit=8,stepmax=.2,tol=1e-13); all(isfinite,z) || return nothing; end
    end
    z,ok = proj(fl,z,RK); ok || return nothing; newtS(z;maxit=40,good=z->(Q = live(z); sep(allnodes(Q))>1e-4 && maximum(abs,Q.eta)<1e4))
end
function main()
    W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f) if length(split(l))==23] for f in ARGS[4:end]]); t0 = time(); io = open(ARGS[3],"a"); n = 0; ns = 0; fin = Float64[]; tl = time(); println("points ",length(W)); flush(stdout)
    while time()-t0<tmax
        z = rand(rng,W); n += 1; a = trycatch(()->solve(z)); a===nothing && continue; push!(fin,a[2]); if a[2]<1e-9; ns += 1; z2 = a[1]; Q = live(z2); ms,_ = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io)
            @printf("SOL %d run %d r %.0e sep %.0e |b| %.0e..%.0e mom %.0e\n  nodes %s\n",ns,n,a[2],sep(allnodes(Q)),minimum(abs,b),maximum(abs,b),maximum(abs,ms),string(round.(allnodes(Q),digits=3))); flush(stdout); end
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," runs ",n," arrived ",length(fin)," sol ",ns," best ",round.(first(sort(filter(>(1e-9),fin)),4),sigdigits=2)); flush(stdout); end
    end
end
main()
