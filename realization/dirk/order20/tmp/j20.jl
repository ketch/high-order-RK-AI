# j20.jl SEED SECONDS OUT ZEROS,.. (hb output) LEFT.. (b3 output) : joins live zeros and left ends by continuation in the difference of x; output w (40)
include("../joint20.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
okn(w) = (N = nodes20(w); N[1]>0 && sep([N[2][[1;5:18]];N[3][5:22]])>2e-6 && maximum(abs,w)<20)
function path(w, de; maxj=200)
    s = 0.; h = .05; nj = 0; wo = w; so = 0.; first = true
    while s<1
        nj>maxj && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; f(u) = fj20(u,(1-s2)*de)
        for it in 1:5; r = f(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(f,x)); d = S.V[:,1:RJ20]*((S.U[:,1:RJ20]'*r)./S.S[1:RJ20]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); L = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in ARGS[5:end] if isfile(f)])); K = hc([h[11:14]/(sum(abs,h[11:14])/4) for h in L]); t0 = time(); io = open(ARGS[3],"a"); pl = perms([1,2,3,4]); n = 0; ns = 0; ss = Float64[]; tl = time(); println("live ",length(Z)," left ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)); flush(stdout); end
        z = copy(rand(rng,Z)); for _ in 1:rand(rng,0:3); a = trycatch(()->proj(f20,z+tang(f20,z,RK20)*(.05randn(rng,9)),RK20)); (a!==nothing && a[2] && maximum(abs,a[1])<10) && (z = a[1]); end
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); k = z[p]/(sum(abs,z[1:4])/4); d = vec(sum(abs2,K.-k;dims=1)); for j in partialsortperm(d,1:min(3,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,5*rand(rng)^2))]; z[1:4] = z[pl[a]]; h = L[j]; f = sum(abs,z[1:4])/sum(abs,h[11:14]); de = h[11:14]*f-z[1:4]; w = [z;scaleq(h,f)]; n += 1
        n==1 && println("start residual ",norm(fj20(w,de))," rank ",round.(svdvals(ForwardDiff.jacobian(u->fj20(u,de),w))[28:32],sigdigits=2)); r = trycatch(()->path(w,de)); r===nothing && continue; w,s = r; push!(ss,s); s==1 || continue; ns += 1; N = nodes20(w); nd = [N[2];reverse(N[3])]; println(io,join(w," ")); flush(io)
        @printf("ALL %d d %.2f res %.0e sep %.0e (without 2..4: %.0e) sv %s\n  nodes %s\n",ns,d,norm(fj20(w,zeros(4))),sep(nd),sep([N[2][[1;5:18]];N[3]]),string(round.(svdvals(ForwardDiff.jacobian(u->fj20(u,zeros(4)),w))[29:31],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns," s ",round.(sort(ss,rev=true)[1:min(end,20)],digits=2))
end
main()
