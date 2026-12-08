# rr.jl SEED SECONDS OUT ZEROS POOLS... : linear zeros with a real right end; output z (19)
include("../full.jl"); include("../sys13.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
Z = filter(q->maximum(abs,q)<8,rd(ARGS[4])); P = reduce(vcat,rd.(ARGS[5:end])); ok = Int[]
function main()
    t0 = time(); io = open(ARGS[3],"a"); n = 0; tr = 0; best = Float64[]; PG = hc([p[11:16] for p in P]); w = [1/(.05+median_(abs.(PG[i,:]))) for i in 1:6]; println("zeros ",length(Z)," pool ",length(P))
    c = Tuple{Float64,Int,Int}[]; for i in shuffle(rng,1:length(Z))[1:min(end,6000)]; d = vec(sum(abs2,w.*(PG.-Z[i][6:11]);dims=1)); for j in partialsortperm(d,1:3); push!(c,(d[j],i,j)); end; end; sort!(c); println("distances ",[round(sqrt(c[k][1]),digits=3) for k in (1,10,100,1000)]); flush(stdout)
    for (d,i,j) in c
        time()-t0>tmax && break; q = Z[i]; p = P[j]; z = [q[1:5];p[1:2];.1;.15;p[3:10];q[12:13]]; tr += 1; res = 1.
        for ch in 1:8; z,res,it = lm(fl,z;maxit=15,stepmax=.2); (res<1e-9 || it<15 || maximum(abs,z)>20 || (ch==3 && res>.01)) && break; end
        push!(best,res); res<1e-9 || continue; Q = live(z); s = sep([Q.cl;Q.y[[1;5:13]]]); (s>2e-3 && maximum(abs,z)<10) || continue; n += 1; m,a,b,_ = consist(z)
        n<=30 && @printf("ZERO %d try %d d %.2f res %.0e sep %.1e mom %.0e bt %.0e by %.0e GG %s min|eta| %.0e max z %.1f nodes %s\n",n,tr,sqrt(d),res,s,maximum(abs,m),maximum(abs,a)/maximum(abs,Q.tr),maximum(abs,b)/maximum(abs,Q.yr),string(round.(GG(z),digits=3)),minimum(abs,Q.eta),maximum(abs,z),string(round.(allnodes(Q)[[1:8;11:16;end]],digits=3)))
        n<=3 && println("   sv ",round.(svdvals(ForwardDiff.jacobian(fl,z))[12:19],sigdigits=2)); println(io,join(z," ")); flush(io); flush(stdout)
    end
    println("tries ",tr," zeros ",n," best nonzero ",round.(sort(filter(>(1e-9),best))[1:min(end,8)],sigdigits=2))
end
median_(v) = sort(v)[length(v)÷2+1]
main()
