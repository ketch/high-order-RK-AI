# m3.jl SEED SECONDS OUT JOINED.. (output of j7.jl) : walk with the merit function in the 5-parameter family {fl = 0, left end of leftT.jl fits}, Newton's method for the four tree equations; 32 unknowns w = z (23), y (9); output w
include("../newtS.jl"); include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end]]); BLAS.set_num_threads(1); const RW = 27
ins(y) = [gp(y[1:6]);y[7];zero(y[1]);y[8:9]]; FJ(w) = [fl(w[1:23]);zres(ins(w[24:32]),zdata(w[1:6]))]; rawJ(w) = raw4(w[1:23])
leftnodes(w) = lefthalf(ins(w[24:32]),w[1:6]).x
function merit(w); z = w[1:23]; Q = live(z); e = abs.([Q.b1;Q.eta]); T = abs.(Q.tr./Q.eta)/maximum(abs,Q.t); s = allnodes(Q); d = sep(s); dl = sep(leftnodes(w)[[1;5:14]]); .15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/d)^2)+.5*log(1+(.01/dl)^2)+.3*log(1+maximum(T))+.1*sum(max(0,abs(y-.5)-.6)^2 for y in s)+.02*sum(max.(0,abs.(w).-2).^2); end
function goodfrom(w0); Q0 = live(w0[1:23]); s0 = min(5e-4,sep(allnodes(Q0))/5); m0 = max(1e3,10maximum(abs,Q0.eta)); w->(Q = live(w[1:23]); sep(allnodes(Q))>s0 && sep(leftnodes(w)[[1;5:14]])>1e-4 && maximum(abs,w)<12 && maximum(abs,Q.eta)<m0); end
function newtJ(z; maxit=100, good=z->true, smax0=.15, tol=1e-11)
    la = 1e-3; smax = smax0; Q = live(z[1:23]); P = precond(Q); v = P*rawJ(z); D = zeros(0,0)
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it,D
        Nt = tang(FJ,z,RW); D = P*ForwardDiff.jacobian(rawJ,z)*Nt; all(isfinite,D) || return z,norm(v),it,D; S = svd(D); st = false
        for tr in 1:14
            d = -Nt*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(FJ,z+d,RW)
            if ok && good(z2); v2 = P*rawJ(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); z = z2; la = max(la/6,1e-14); st = true; break; end; end
            la *= 4; smax = max(smax/2,1e-6)
        end
        st || return z,norm(v),it,D
        smax = min(4smax,smax0); Q = live(z[1:23]); P = precond(Q); v = P*rawJ(z)
    end
    z,norm(v),maxit,D
end
function main()
    t0 = time(); io = open(ARGS[3],"a"); cur = [(trycatch(()->merit(z)),z) for z in W]; cur = filter(x->x[1]!==nothing && isfinite(x[1]),cur); sort!(cur,by=first); cur = cur[1:min(end,40)]; st = .05*ones(length(cur)); k = 0; println("starts ",length(W)," merit ",[round(x[1],digits=1) for x in cur][1:min(end,10)]); flush(stdout); tl = time(); acc = 0; nr = 0; ns = 0; fin = Float64[]
    while time()-t0<tmax && ns<parse(Int,get(ENV,"MAXSOL","1000"))
        i = rand(rng,1:length(cur)); m,z = cur[i]; k += 1; a = trycatch(()->(Nt = tang(FJ,z,RW); (z2,ok) = proj(FJ,z+Nt*(st[i]*randn(rng,5)),RW); ok ? (merit(z2),z2) : nothing)); (a===nothing || !isfinite(a[1])) && (st[i] = max(.8st[i],1e-4); continue)
        if a[1]<m || rand(rng)<exp(-(a[1]-m)/.1); cur[i] = a; st[i] = min(st[i]*1.3,.5); acc += 1; else st[i] = max(st[i]*.85,1e-4); end
        if rand(rng)<.15; z1 = cur[i][2]; nr += 1; r = trycatch(()->newtJ(z1;good=goodfrom(z1))); if r!==nothing; push!(fin,r[2]); if r[2]<1e-9; ns += 1; z2 = r[1]; Q = live(z2[1:23]); ms,bt = consist(Q); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io); nL = leftnodes(z2)
            @printf("SOL %d run %d it %d r %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,nr,r[3],r[2],sep([nL;Q.y]),minimum(abs,b),maximum(abs,b),maximum(abs,ms),string(round.(svdvals(r[4]),sigdigits=2)),string(round.([nL;reverse(Q.y)],digits=3))); flush(stdout); end; end; end
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," steps ",k," acc ",acc," merit ",[round(x[1],digits=1) for x in cur][1:min(end,10)]," runs ",nr," best ",round.(first(sort(filter(>(1e-9),fin)),3),sigdigits=2)); flush(stdout); end
    end
end
main()
