# m2.jl SEED SECONDS OUT FILES... : walk in the 7-parameter linear family with the merit function of ../order17/tmp/n1.jl; from each accepted point with probability 1/4 newtS; output z (23) of solutions, accepted points in OUT.walk
include("../newtS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); Z = unique(z->round.(z,digits=4),reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end] if isfile(f)])); BLAS.set_num_threads(1)
function merit(z); Q = live(z); e = abs.([Q.b1;Q.eta]); T = abs.(Q.tr./Q.eta)/maximum(abs,Q.t); s = allnodes(Q); d = sep(s); (.15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/d)^2)+.3*log(1+maximum(T))+.1*sum(max(0,abs(y-.5)-.6)^2 for y in s)+.02*sum(max.(0,abs.(z).-2).^2)), Q; end
function goodfrom(z0); Q0 = live(z0); s0 = min(5e-4,sep(allnodes(Q0))/5); m0 = max(1e3,10maximum(abs,Q0.eta)); z->(Q = live(z); sep(allnodes(Q))>s0 && maximum(abs,z)<12 && maximum(abs,Q.eta)<m0); end
function main()
    t0 = time(); io = open(ARGS[3],"a"); iw = open(ARGS[3]*".walk","a"); cur = [(trycatch(()->merit(z)[1]),z) for z in Z]; cur = filter(x->x[1]!==nothing && isfinite(x[1]),cur); sort!(cur,by=first); cur = cur[1:min(end,40)]; st = .05*ones(length(cur)); k = 0; println("starts ",length(Z)," merit ",[round(x[1],digits=1) for x in cur]); flush(stdout); tl = time(); acc = 0; nr = 0; ns = 0; fin = Float64[]
    while time()-t0<tmax
        i = rand(rng,1:length(cur)); m,z = cur[i]; k += 1; a = trycatch(()->(Nt = tang(fl,z,RK); (z2,ok) = proj(fl,z+Nt*(st[i]*randn(rng,7)),RK); ok ? (merit(z2)[1],z2) : nothing)); (a===nothing || !isfinite(a[1])) && (st[i] *= .8; continue)
        if a[1]<m || rand(rng)<exp(-(a[1]-m)/.1); cur[i] = a; st[i] = min(st[i]*1.3,.5); acc += 1; println(iw,join(a[2]," ")); else st[i] = max(st[i]*.85,1e-4); end
        if rand(rng)<.1; z1 = copy(cur[i][2]); nr += 1; r = trycatch(()->newtS(z1;maxit=100,good=goodfrom(z1))); if r!==nothing; push!(fin,r[2]); if r[2]<1e-9; ns += 1; z2 = r[1]; Q = live(z2); ms,bt = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io)
            @printf("SOL %d run %d it %d r %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,nr,r[3],r[2],sep(allnodes(Q)),minimum(abs,b),maximum(abs,b),maximum(abs,ms),string(round.(svdvals(r[4]),sigdigits=2)),string(round.(allnodes(Q),digits=3))); flush(stdout); end; end; end
        if time()-tl>20; tl = time(); flush(iw); println("t ",round(time()-t0)," steps ",k," acc ",acc," merit ",[round(x[1],digits=1) for x in cur][1:min(end,12)]," runs ",nr," best ",round.(first(sort(filter(>(1e-9),fin)),3),sigdigits=2)); flush(stdout); end
    end
end
main()
