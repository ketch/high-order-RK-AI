# zk.jl (as zj.jl, but descent for the difference of (x,q) inside the product of the two zero sets instead of a continuation).  zk.jl SEED SECONDS OUT LIVE.. (zr.jl) LEFT.. (sa.jl, sw.jl; names start with s) : joins live zeros and left ends (43 stages) by continuation in the difference of (x,q); output w (45)  (after yj.jl)
include("../joint43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
rootsq(q) = (e = eigvals([0 0 -q[1];1 0 -q[2];0 1 -q[3]]); maximum(abs,imag(e))<1e-9*maximum(abs,e) ? sort(real(e)) : nothing)
feat(x, y) = [x;y]/(sum(abs,x)/5)
rightn(q) = 1 .-right43(q).x
okn(w) = ((d,nl) = leftn43(w); r = rightn(w[1:29]); d>0 && sep([nl[[1;5:21]];r[[1;5:22]]])>2e-6 && maximum(abs,w)<30)
"v (54) = q (29) | h without k18 (25); rank 21+18, 15 parameters; difference g (8)"
Fv(v) = [f43(v[1:29]);res43(h26(v[30:54]))]
dsc(x, y) = [x;cub3(y)]
gv(v) = (h = h26(v[30:54]); d = dofh43(h,1); e = dof(v[1:29]); s = sum(sqrt(x^2+1e-8) for x in e[1:5])/5; D = d-e; [D[1:5]/s;D[6]/s^3;D[7]/s^2;D[8]/s])
wof(v) = [v[1:29];lofh43(h26(v[30:54]),1)]
good(v) = trycatch(()->((d,nl) = nodes43(h26(v[30:54])); r = rightn(v[1:29]); d>0 && sep(nl[[1;5:21]])>1e-5 && sep([0;v[1:5];r[[1;5:22]]])>1e-5 && maximum(abs,v)<60))===true
function main()
    fs = [f for f in ARGS[4:end] if isfile(f)]; Z = reduce(vcat,[rd(f) for f in fs if !startswith(basename(f),"s")]); L0 = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in fs if startswith(basename(f),"s")])); L = Vector{Float64}[]; K0 = Vector{Float64}[]
    for h in L0; y = rootsq(q43(h)); y===nothing && continue; for e in (1,-1); g = e*h; g[IX[2:5].+1] = h[IX[2:5].+1]; push!(L,g); push!(K0,feat(e*h[IX],sort(e*y))); end; end; K = hc(K0); io = open(ARGS[3],"a"); t0 = time(); pl = perms([1,2,3,4,5]); n = ns = 0; ss = Float64[]; ds = Float64[]; tl = time(); println("live ",length(Z)," left ",length(L0)," with real q, both signs of the scale ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," smallest difference ",round.(sort(ss)[1:min(end,6)],sigdigits=2)," d ",round.(first(sort(ds),3),digits=2)); flush(stdout); end
        z = rand(rng,Z); q = [z[1:27];.02+.4rand(rng);.02+.4rand(rng)]; fq(q,p) = feat(q[p],sort(q[6:8])); near(q) = (b = (Inf,0,0); for (a,p) in enumerate(pl); d = vec(sum(abs2,K.-fq(q,p);dims=1)); j = argmin(d); d[j]<b[1] && (b = (d[j],a,j)); end; b); d0,_,_ = near(q); st = .04
        for _ in 1:rand(rng,0:60); a = trycatch(()->proj(f43,q+tang(f43,q,RK43)*(st*randn(rng,8)),RK43;tol=1e-10)); (a===nothing || !a[2] || maximum(abs,a[1])>10) && (st = max(.7st,1e-4); continue); y = trycatch(()->rightn(a[1])); (y!==nothing && sep([0;a[1][1:5];y[[1;5:22]]])>3e-5) || continue; d1 = near(a[1])[1]; if d1<d0*1.02; q = a[1]; d0 = d1; st = min(1.4st,.2); else st = max(.85st,1e-4); end; end
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); d = vec(sum(abs2,K.-fq(q,p);dims=1)); for j in partialsortperm(d,1:min(2,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,6*rand(rng)^2))]; q[1:5] = q[pl[a]]; h = L[j]; f = sum(abs,q[1:5])/sum(abs,h[IX]); hs = f*h; hs[IX[2:5].+1] = h[IX[2:5].+1]; v = [q;h25(hs)]; n += 1; push!(ds,d); good(v) || continue
        run(v) = descend(Fv,gv,v,39;maxit=120,smax=.15,tol=1e-10,good=good,stall=1e-3); r = n<=2 ? run(v) : trycatch(()->run(v)); r===nothing && continue; v,s,it = r; n<=12 && (println("run ",n," d ",round(norm(gv([q;h25(hs)])),digits=3)," -> ",round(s,sigdigits=2)," it ",it); flush(stdout)); push!(ss,s); s<1e-6 || continue; r = trycatch(()->proj(FJ43,wof(v),RJ43;tol=1e-10)); (r===nothing || !r[2] || trycatch(()->okn(r[1]))!==true) && continue; w = r[1]; s = 1
         ns += 1; println(io,join(w," ")); flush(io); nl = leftn43(w)[2]; nr = rightn(w[1:29]); Q = live43(w[1:29]); mo = maximum(abs,consist43(Q)[1])
        @printf("ALL %d d %.2f res %.0e sep %.0e moments %.0e |b| %.0e..%.0e tree %.4f sv %s\n  nodes %s\n",ns,d,norm(FJ43(w)),sep([nl;nr]),mo,minimum(abs.([Q.b1;Q.eta])),maximum(abs.([Q.b1;Q.eta])),tree43(Q),string(round.(svdvals(ForwardDiff.jacobian(FJ43,w))[37:40],sigdigits=2)),string(round.([nl;reverse(nr)],digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
