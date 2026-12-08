# j48.jl SEED SECONDS OUT ZEROS,.. (l44.jl with five live nodes: q (34) | exl) LEFT.. (x22.jl) : joins zeros of the middle block (48 stages, order 22) and left ends by continuation in the difference of x; output z (53) | exl
include("../joint48.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
# variables v (53) = x (5) | w (16) | levels (13) | left end without x and a_1 (19)
hofv(v, de) = [v[35:49];v[1:5]+de;zero(v[1]);v[50:53]]
Fv(v, de, EX) = [G44x(v[1:34],5,EX;nx=5);resX5(hofv(v,de))]
zofv(v) = [v[35:49];v[1:5];v[50:53];v[6:34]]
scaleh(h, f) = [h[1:14].*f;h[15];h[22:25].*f]
okn(v) = (N = nodesX(hofv(v,zeros(5))); q = v[2:34]; N[1]>0 && sep([N[2][[1;5:22]];q[22];q[24];q[27];q[30];q[33];(1 .-q[[16,17,18,20,21,23,25,28,31]])])>1e-5 && maximum(abs,v)<30)
function path(v, de, EX; maxj=200)
    s = 0.; h = .05; nj = 0; wo = v; so = 0.; first = true; w = v
    while s<1
        nj>maxj && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; f(u) = Fv(u,(1-s2)*de,EX)
        for it in 1:5; r = f(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(f,x)); d = S.V[:,1:RK48]*((S.U[:,1:RK48]'*r)./S.S[1:RK48]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); L = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in ARGS[5:end] if isfile(f)])); K = hc([h[16:20]/(sum(abs,h[16:20])/5) for h in L]); t0 = time(); io = open(ARGS[3],"a"); pl = perms([1,2,3,4,5]); n = ns = 0; ss = Float64[]; tl = time(); println("zeros ",length(Z)," left ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)); flush(stdout); end
        z = copy(rand(rng,Z)); EX = Int(z[35]); q = z[1:34]
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); k = q[p]/(sum(abs,q[1:5])/5); d = vec(sum(abs2,K.-k;dims=1)); for j in partialsortperm(d,1:min(4,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,8*rand(rng)^2))]; q[1:5] = q[pl[a]]; h = L[j]; f = sum(abs,q[1:5])/sum(abs,h[16:20]); de = h[16:20]*f-q[1:5]; v = [q;scaleh(h,f)]; n += 1
        n==1 && println("start residual ",norm(Fv(v,de,EX))," sv ",round.(svdvals(ForwardDiff.jacobian(u->Fv(u,de,EX),v))[36:40],sigdigits=2)); r = n==1 ? path(v,de,EX) : trycatch(()->path(v,de,EX)); r===nothing && continue; v,s = r; push!(ss,s); s==1 || continue; ns += 1; zz = zofv(v); println(io,join([zz;EX]," ")); flush(io);
        @printf("ALL %d d %.2f res %.0e sv %s\n  x %s\n",ns,d,norm(F48(zz;exl=EX)),string(round.(svdvals(ForwardDiff.jacobian(z->F48(z;exl=EX),zz))[37:39],sigdigits=2)),string(round.(v[1:5],digits=3))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
