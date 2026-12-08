# yj.jl SEED SECONDS OUT LIVE.. (ym.jl) LEFT.. (wa.jl, wb.jl; names start with w) : joins live zeros and left ends by continuation in the difference of (x,s); output w (39)
include("../joint39.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
feat(d) = (t = unit([1;d[5:7]]); [d[1:4]/(sum(abs,d[1:4])/4);t])
rightn(q) = (Z = right39(q); 1 .-Z.x)
okn(w) = ((d,nl) = leftn39(w); r = rightn(w[1:28]); d>0 && sep([nl[[1;5:17]];r[[1;5:22]]])>2e-6 && maximum(abs,w)<20)
function path(w, de)
    f(x,s) = fj39(x,(1-s)*de); s = 0.; h = .05; nj = 0; wo = w; so = 0.; first = true
    while s<1
        nj>200 && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; g(u) = f(u,s2)
        for it in 1:5; r = g(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(g,x)); d = S.V[:,1:RJ39]*((S.U[:,1:RJ39]'*r)./S.S[1:RJ39]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
function main()
    fs = [f for f in ARGS[4:end] if isfile(f)]; Z = reduce(vcat,[rd(f) for f in fs if !startswith(basename(f),"w")]); L = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in fs if startswith(basename(f),"w")])); K = hc([feat(h[[9,11,14,17,12,15,18]]) for h in L]); io = open(ARGS[3],"a"); t0 = time(); pl = perms([1,2,3,4]); n = ns = 0; ss = Float64[]; tl = time(); println("live ",length(Z)," left ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)); flush(stdout); end
        z = rand(rng,Z); q = [z[1:26];.02+.4rand(rng);.02+.4rand(rng)]; dist(q) = minimum(minimum(sum(abs2,K.-feat(xs([q[p];q[5:28]]));dims=1)) for p in pl); d0 = Inf; st = .04; nw = rand(rng,0:40)            # walk towards the left ends
        for _ in 1:nw; a = trycatch(()->proj(f39,q+tang(f39,q,RK39)*(st*randn(rng,7)),RK39;tol=1e-10)); (a===nothing || !a[2] || maximum(abs,a[1])>10) && (st = max(.7st,1e-4); continue); y = rightn(a[1]); sep([0;a[1][1:4];y[[1;5:22]]])>3e-5 || continue; d1 = dist(a[1]); if d1<d0*1.02; q = a[1]; d0 = d1; st = min(1.4st,.2); else st = max(.85st,1e-4); end; end
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); k = feat(xs([q[p];q[5:28]])); d = vec(sum(abs2,K.-k;dims=1)); for j in partialsortperm(d,1:min(3,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,6*rand(rng)^2))]; q[1:4] = q[pl[a]]; h = L[j]; f = sum(abs,q[1:4])/sum(abs,h[[9,11,14,17]]); hd = [h[[9,11,14,17]]*f;h[[12,15,18]]]; de = hd-xs(q); w = [q;lofh(h,f)]; n += 1
        n==1 && println("start residual ",norm(fj39(w,de))," sv ",round.(svdvals(ForwardDiff.jacobian(u->fj39(u,de),w))[32:36],sigdigits=2)); r = n==1 ? path(w,de) : trycatch(()->path(w,de)); r===nothing && continue; w,s = r; push!(ss,s); s==1 || continue; ns += 1; println(io,join(w," ")); flush(io); nl = leftn39(w)[2]; nr = rightn(w[1:28]); Q = live39(w[1:28]); mo = maximum(abs,consist39(Q)[1])
        @printf("ALL %d d %.2f res %.0e sep %.0e moments %.0e |b| %.0e..%.0e tree %.1e sv %s\n  nodes %s\n",ns,d,norm(FJ39(w)),sep([nl;nr]),mo,minimum(abs.([Q.b1;Q.eta])),maximum(abs.([Q.b1;Q.eta])),norm(precond(Q)*raw4(w;Q=Q)),string(round.(svdvals(ForwardDiff.jacobian(FJ39,w))[33:35],sigdigits=2)),string(round.([nl;reverse(nr)],digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
