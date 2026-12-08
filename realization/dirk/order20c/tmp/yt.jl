# yt.jl SEED SECONDS OUT JOINED.. (yj.jl) : walk with a merit function in the 5-parameter family of joint zeros (39 stages), free choice of k3', k4' (w[27], w[28]), preconditioned Newton's method for the four tree equations; output w (39).  After ../../order18b/tmp/m4.jl
include("../joint39.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end] if isfile(f)])
lv(w) = live39(w[1:28]); alln(Q) = [Q.cl;reverse(Q.y)]; lsep(w) = sep(leftn39(w)[2][[1;5:17]])
function merit(w); Q = lv(w); e = abs.([Q.b1;Q.eta]); T = abs.(Q.tr./Q.eta)/maximum(abs,Q.t); s = alln(Q); .15*sum(log(1+(1e-2/x)^2) for x in e)+.3*log(1+maximum(e))+.5*log(1+(.02/sep(s))^2)+.5*log(1+(.01/lsep(w))^2)+.3*log(1+maximum(T))+.1*sum(max(0,abs(y-.5)-.6)^2 for y in s)+.02*sum(max.(0,abs.(w).-2).^2); end
function goodfrom(w0); Q0 = lv(w0); s0 = min(5e-4,sep(alln(Q0))/5); m0 = max(1e3,10maximum(abs,Q0.eta)); l0 = min(1e-4,lsep(w0)/5); w->(Q = lv(w); sep(alln(Q))>s0 && lsep(w)>l0 && maximum(abs,w)<15 && maximum(abs,Q.eta)<m0 && leftn39(w)[1]>0); end
function newtJ(z; maxit=100, good=z->true, smax0=.15, tol=1e-11)
    la = 1e-3; smax = smax0; Q = lv(z); P = precond(Q); v = P*raw4(z;Q=Q); D = zeros(0,0)
    for it in 1:maxit
        norm(v)<tol && return z,norm(v),it,D
        Nt = tang(FJ39,z,RJ39); D = P*ForwardDiff.jacobian(raw39,z)*Nt; all(isfinite,D) || return z,norm(v),it,D; S = svd(D); st = false
        for tr in 1:14
            d = -Nt*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); z2,ok = proj(FJ39,z+d,RJ39;tol=1e-10)
            if ok && good(z2); v2 = P*raw39(z2); if all(isfinite,v2) && norm(v2)<norm(v)*(1-1e-3); z = z2; la = max(la/6,1e-14); st = true; break; end; end
            la *= 4; smax = max(smax/2,1e-6)
        end
        st || return z,norm(v),it,D
        smax = min(4smax,smax0); Q = lv(z); P = precond(Q); v = P*raw4(z;Q=Q)
    end
    z,norm(v),maxit,D
end
function main()
    t0 = time(); io = open(ARGS[3],"a"); near = open(ARGS[3]*".near","a"); nr = ns = 0; fin = Float64[]; tl = time(); W2 = [(w,trycatch(()->merit(w))) for w in W]; W2 = [a for a in W2 if a[2]!==nothing && isfinite(a[2])]; println("starts ",length(W)," merit ",round.(sort([a[2] for a in W2])[1:min(end,10)],digits=1)); flush(stdout); cur = [a[1] for a in W2]
    while time()-t0<tmax
        i = rand(rng,1:length(cur)); w = cur[i]; for _ in 1:rand(rng,0:4); a = trycatch(()->proj(FJ39,w+tang(FJ39,w,RJ39)*(.04*randn(rng,5)),RJ39;tol=1e-10)); (a!==nothing && a[2]) || continue; m = trycatch(()->merit(a[1])); (m!==nothing && isfinite(m) && m<W2[i][2]+4) && (w = a[1]); end; rand(rng)<.5 && (cur[i] = w)
        c = Tuple{Float64,Vector{Float64}}[]; for _ in 1:120; x = copy(w); x[27:28] = [.02+.6rand(rng),.02+.6rand(rng)].*rand(rng,[-1,1],2); r = trycatch(()->(Q = lv(x); (norm(precond(Q)*raw4(x;Q=Q)),merit(x)))); (r===nothing || !isfinite(r[1]) || !isfinite(r[2])) && continue; push!(c,(log10(r[1])+.25r[2],x)); end; isempty(c) && continue; sort!(c,by=first)
        for q in c[1:min(end,3)]
            nr += 1; r = nr==1 ? newtJ(q[2];good=goodfrom(q[2])) : trycatch(()->newtJ(q[2];good=goodfrom(q[2]))); r===nothing && continue; push!(fin,r[2]); nr<=5 && (println("run ",nr," r ",round(r[2],sigdigits=2)," it ",r[3]," sv ",round.(svdvals(r[4]),sigdigits=2)); flush(stdout)); (1e-9<=r[2]<3e-7 && nr>1) && (println(near,join(r[1]," ")); flush(near)); r[2]<1e-9 || continue; ns += 1; z2 = r[1]; Q = lv(z2); b = [Q.b1;Q.eta]; println(io,join(z2," ")); flush(io); nL = leftn39(z2)[2]
            @printf("SOL %d run %d start %d it %d r %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,nr,i,r[3],r[2],sep([nL;Q.y]),minimum(abs,b),maximum(abs,b),maximum(abs,consist39(Q)[1]),string(round.(svdvals(r[4]),sigdigits=2)),string(round.([nL;reverse(Q.y)],digits=3))); flush(stdout)
        end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," runs ",nr," sol ",ns," best ",round.(first(sort(filter(>(1e-9),fin)),4),sigdigits=2)); flush(stdout); end
    end
end
main()
