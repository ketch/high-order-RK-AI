# zj.jl SEED SECONDS OUT LIVE.. (zr.jl) LEFT.. (sa.jl, sw.jl; names start with s) : joins live zeros and left ends (43 stages) by continuation in the difference of (x,q); output w (45)  (after yj.jl)
include("../joint43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
rootsq(q) = (e = eigvals([0 0 -q[1];1 0 -q[2];0 1 -q[3]]); maximum(abs,imag(e))<1e-9*maximum(abs,e) ? sort(real(e)) : nothing)
feat(x, y) = [x;y]/(sum(abs,x)/5)
rightn(q) = 1 .-right43(q).x
okn(w) = ((d,nl) = leftn43(w); r = rightn(w[1:29]); d>0 && sep([nl[[1;5:21]];r[[1;5:22]]])>2e-6 && maximum(abs,w)<30)
function path(w, de; s0=0.)
    f(x,s) = fj43(x,(1-s)*de); s = s0; h = .05; nj = 0; wo = w; so = s0; first = true
    while s<1
        nj>1500 && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; g(u) = f(u,s2)
        for it in 1:5; r = g(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(g,x)); d = S.V[:,1:RJ43]*((S.U[:,1:RJ43]'*r)./S.S[1:RJ43]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
"stopped paths: random steps in the zero set at the same s, then the path is continued (at most m times, given up without progress)"
function paths(w, de; m=4)
    w,s = path(w,de); bad = 0
    for _ in 1:m
        (s==1 || bad>4) && break; F(x) = fj43(x,(1-s)*de); x = w; for _ in 1:4; a = trycatch(()->proj(F,x+tang(F,x,RJ43)*(.05*randn(rng,45-RJ43)),RJ43;tol=1e-9)); (a!==nothing && a[2] && trycatch(()->okn(a[1]))===true) && (x = a[1]); end; r = trycatch(()->path(x,de;s0=s)); r===nothing && continue; bad = r[2]>s+.01 ? 0 : bad+1; r[2]>=s && ((w,s) = r)
    end
    w,s
end
function main()
    fs = [f for f in ARGS[4:end] if isfile(f)]; Z = reduce(vcat,[rd(f) for f in fs if !startswith(basename(f),"s")]); L0 = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in fs if startswith(basename(f),"s")])); L = Vector{Float64}[]; K0 = Vector{Float64}[]
    for h in L0; y = rootsq(q43(h)); y===nothing && continue; for e in (1,-1); g = e*h; g[IX[2:5].+1] = h[IX[2:5].+1]; push!(L,g); push!(K0,feat(e*h[IX],sort(e*y))); end; end; K = hc(K0); io = open(ARGS[3],"a"); t0 = time(); pl = perms([1,2,3,4,5]); n = ns = 0; ss = Float64[]; ds = Float64[]; tl = time(); println("live ",length(Z)," left ",length(L0)," with real q, both signs of the scale ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)," d ",round.(first(sort(ds),3),digits=2)); flush(stdout); end
        z = rand(rng,Z); q = [z[1:27];.02+.4rand(rng);.02+.4rand(rng)]; fq(q,p) = feat(q[p],sort(q[6:8])); near(q) = (b = (Inf,0,0); for (a,p) in enumerate(pl); d = vec(sum(abs2,K.-fq(q,p);dims=1)); j = argmin(d); d[j]<b[1] && (b = (d[j],a,j)); end; b); d0,_,_ = near(q); st = .04
        for _ in 1:rand(rng,0:60); a = trycatch(()->proj(f43,q+tang(f43,q,RK43)*(st*randn(rng,8)),RK43;tol=1e-10)); (a===nothing || !a[2] || maximum(abs,a[1])>10) && (st = max(.7st,1e-4); continue); y = trycatch(()->rightn(a[1])); (y!==nothing && sep([0;a[1][1:5];y[[1;5:22]]])>3e-5) || continue; d1 = near(a[1])[1]; if d1<d0*1.02; q = a[1]; d0 = d1; st = min(1.4st,.2); else st = max(.85st,1e-4); end; end
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); d = vec(sum(abs2,K.-fq(q,p);dims=1)); for j in partialsortperm(d,1:min(2,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,6*rand(rng)^2))]; q[1:5] = q[pl[a]]; h = L[j]; f = sum(abs,q[1:5])/sum(abs,h[IX]); de = dofh43(h,f)-dof(q); w = [q;lofh43(h,f)]; n += 1; push!(ds,d)
        n<=2 && println("start residual ",norm(fj43(w,de))," sv ",round.(svdvals(ForwardDiff.jacobian(u->fj43(u,de),w))[36:41],sigdigits=2)); r = n==1 ? paths(w,de) : trycatch(()->paths(w,de)); r===nothing && continue; w,s = r; push!(ss,s); s==1 || continue; ns += 1; println(io,join(w," ")); flush(io); nl = leftn43(w)[2]; nr = rightn(w[1:29]); Q = live43(w[1:29]); mo = maximum(abs,consist43(Q)[1])
        @printf("ALL %d d %.2f res %.0e sep %.0e moments %.0e |b| %.0e..%.0e tree %.4f sv %s\n  nodes %s\n",ns,d,norm(FJ43(w)),sep([nl;nr]),mo,minimum(abs.([Q.b1;Q.eta])),maximum(abs.([Q.b1;Q.eta])),tree43(Q),string(round.(svdvals(ForwardDiff.jacobian(FJ43,w))[37:40],sigdigits=2)),string(round.([nl;reverse(nr)],digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
