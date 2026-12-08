# yq.jl SEED SECONDS OUT JOINED.. : tree equations of 39 stages with natnewt (natN.jl) from a walk in the family of joint zeros; mode of the first argument < 0: the given points themselves, with output of all steps
include("../joint39.jl"); include("../natN.jl"); using Random, Printf
sd = parse(Int,ARGS[1]); rng = MersenneTwister(abs(sd)); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); W = reduce(vcat,[[rdd.(split(l)) for l in eachline(f)] for f in ARGS[4:end] if isfile(f)])
lv(w) = live39(w[1:28]); alln(Q) = f64([Q.cl;reverse(Q.y)]); lsep(w) = sep(leftn39(f64(w))[2][[1;5:17]])
function goodfrom(w0); Q0 = lv(w0); s0 = min(1e-4,sep(alln(Q0))/10); l0 = min(2e-5,lsep(w0)/10); w->(d = leftn39(f64(w))[1]; d>0 && lsep(w)>l0 && maximum(abs,f64(w))<30 && (q = trycatch(()->lv(w)); q!==nothing && sep(alln(q))>s0)); end
function merit(w); Q = lv(w); e = abs.([Q.b1;Q.eta]); T = abs.(Q.tr./Q.eta)/maximum(abs,Q.t); s = alln(Q); .15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/sep(s))^2)+.5*log(1+(.01/lsep(w))^2)+.3*log(1+maximum(T))+.1*sum(max(0,abs(y-.5)-.6)^2 for y in s)+.02*sum(max.(0,abs.(w).-2).^2); end
function report(io, z, r, tag); Q = lv(z); b = f64([Q.b1;Q.eta]); nL = leftn39(f64(z))[2]; println(io,join(string.(z)," ")); flush(io); @printf("SOL %s it %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",tag,r[3],r[2],sep([nL;f64(Q.y)]),minimum(abs,b),maximum(abs,b),maximum(abs,consist39(Q)[1]),string(round.(r[4],sigdigits=2)),string(round.([nL;reverse(f64(Q.y))],digits=3))); flush(stdout); end
function main()
    io = open(ARGS[3],"a"); t0 = time(); g(w) = raw39(w)
    if sd<0; for (i,w) in enumerate(W); t = time(); r = i==1 ? natnewt(FJ39,g,w,RJ39;pr=true,good=goodfrom(w),tmax=100.) : trycatch(()->natnewt(FJ39,g,w,RJ39;pr=true,good=goodfrom(w),tmax=100.)); r===nothing && continue; println("point ",i," |c| ",r[2]," it ",r[3]," time ",round(time()-t,digits=1)); flush(stdout); r[2]<1e-12 && report(io,r[1],r,string(i)); time()-t0>tmax && break; end; return; end
    M = [(w,trycatch(()->merit(f64(w)))) for w in W]; M = [a for a in M if a[2]!==nothing && isfinite(a[2])]; println("starts ",length(M)); cur = [f64(a[1]) for a in M]; n = ns = 0; fin = Float64[]; c0 = Float64[]; tl = time()
    while time()-t0<tmax
        if time()-tl>30; tl = time(); println("t ",round(time()-t0)," runs ",n," sol ",ns," |c| at start ",round.(first(sort(c0),3),sigdigits=2)," at end ",round.(first(sort(filter(>(1e-12),fin)),4),sigdigits=2)); flush(stdout); end
        i = rand(rng,1:length(cur)); w = cur[i]; for _ in 1:rand(rng,0:6); a = trycatch(()->proj(FJ39,w+tang(FJ39,w,RJ39)*(.05*randn(rng,5)),RJ39;tol=1e-10)); (a!==nothing && a[2]) || continue; m = trycatch(()->merit(a[1])); (m!==nothing && isfinite(m) && m<M[i][2]+3) && (w = a[1]); end; cur[i] = w
        z0,ok,_ = projD(FJ39,DD.(w),RJ39,pinvF(FJ39,w,RJ39)); ok || continue; c = Tuple{Float64,Vector{DD}}[]
        for _ in 1:60; x = copy(z0); x[27:28] = DD.([.02+.6rand(rng),.02+.6rand(rng)].*rand(rng,[-1,1],2)); r = trycatch(()->(Q = lv(x); norm(f64(DD.(precond((b1=f64(Q.b1),eta=f64(Q.eta),t=f64(Q.t),tr=f64(Q.tr),rho=f64(Q.rho))))*raw4(x;Q=Q))))); (r===nothing || !isfinite(r)) && continue; push!(c,(r,x)); end; isempty(c) && continue; sort!(c,by=first)
        for q in c[1:min(end,3)]; n += 1; r = trycatch(()->natnewt(FJ39,g,q[2],RJ39;good=goodfrom(q[2]),tmax=40.,maxit=40)); r===nothing && continue; push!(fin,r[2]); n<=6 && (println("run ",n," start r ",round(q[1],sigdigits=2)," |c| ",round(r[2],sigdigits=2)," it ",r[3]," sv ",round.(r[4],sigdigits=2)); flush(stdout)); r[2]<1e-12 && (ns += 1; report(io,r[1],r,"$ns run $n start $i")); end
    end
    println("end runs ",n," sol ",ns)
end
main()
