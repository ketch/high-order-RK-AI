# j44.jl SEED SECONDS OUT ZEROS,.. (l44.jl: q (33)) LEFT.. (b3.jl, bw.jl) : joins zeros of the middle block (44 stages) and left ends by continuation in the difference of x; output z (48) | exl
include("../joint44.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
# variables v (49) = x (4) | w (16) | levels (13) | left end without x and k15 (13) | k3', k4' | (1 number not used)
hofv(v, de) = [v[34:43];v[1:4]+de;zero(v[1]);v[44:46]]
Fv(v, de, EX) = [G44(v[1:33],5);(EX>0 ? [diagk(G44(v[1:33],5;full=true),EX)] : zeros(eltype(v),0));resV(hofv(v,de))]
zofv(v) = [v[34:43];v[1:4];v[44:46];v[5:33];.1;.15]
scaleq(h, f) = [h[1:10].*f;h[16:18].*f]
nodj(v) = (N = nodesV(hofv(v,zeros(4))); (N[1],N[2]))
okn(v) = (N = nodj(v); q = v[1:33]; N[1]>0 && sep([N[2][[1;5:18]];q[22];q[24];q[27];q[30];q[33];(1 .-q[[16,17,18,20,21,23,25,28,31]])])>1e-5 && maximum(abs,v)<30)
function path(v, de, EX; maxj=200)
    s = 0.; h = .05; nj = 0; wo = v; so = 0.; first = true; w = v
    while s<1
        nj>maxj && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; f(u) = Fv(u,(1-s2)*de,EX)
        for it in 1:5; r = f(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(f,x)); d = S.V[:,1:RK44]*((S.U[:,1:RK44]'*r)./S.S[1:RK44]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); L = unique(h->round.(h,digits=6),reduce(vcat,[rd(f) for f in ARGS[5:end] if isfile(f)])); K = hc([h[11:14]/(sum(abs,h[11:14])/4) for h in L]); t0 = time(); io = open(ARGS[3],"a"); pl = perms([1,2,3,4]); n = ns = 0; ss = Float64[]; tl = time(); println("zeros ",length(Z)," left ",length(L)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,6)],digits=2)); flush(stdout); end
        z = copy(rand(rng,Z)); EX = length(z)>33 ? Int(z[34]) : 0; q = z[1:33]
        cd = Tuple{Float64,Int,Int}[]; for (a,p) in enumerate(pl); k = q[p]/(sum(abs,q[1:4])/4); d = vec(sum(abs2,K.-k;dims=1)); for j in partialsortperm(d,1:min(4,length(d))); push!(cd,(sqrt(d[j]),a,j)); end; end; sort!(cd); (d,a,j) = cd[min(end,1+floor(Int,8*rand(rng)^2))]; q[1:4] = q[pl[a]]; h = L[j]; f = sum(abs,q[1:4])/sum(abs,h[11:14]); de = h[11:14]*f-q[1:4]; v = [q;scaleq(h,f);.1;.15;0.]; n += 1
        n==1 && println("start residual ",norm(Fv(v,de,EX))," sv ",round.(svdvals(ForwardDiff.jacobian(u->Fv(u,de,EX),v))[31:35],sigdigits=2)); r = n==1 ? path(v,de,EX) : trycatch(()->path(v,de,EX)); r===nothing && continue; v,s = r; push!(ss,s); s==1 || continue; ns += 1; zz = zofv(v); println(io,join([zz;EX]," ")); flush(io); Q = live44(zz); b = [Q.b1;Q.eta]
        @printf("ALL %d d %.2f res %.0e moments %.0e |b| %.0e..%.0e negative %d sv %s\n",ns,d,norm(F44(zz;exl=EX)),maximum(abs,consist21(Q)),minimum(abs,b),maximum(abs,b),sum(b.<0),string(round.(svdvals(ForwardDiff.jacobian(z->F44(z;exl=EX),zz))[32:34],sigdigits=2))); flush(stdout)
    end
    println("end: paths ",n," arrived ",ns)
end
main()
