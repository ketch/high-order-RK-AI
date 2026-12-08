# j7s.jl (j7.jl with the pairs in random order) SEED SECONDS OUT ZEROS(z),.. POOL(y1) : joins zeros of the linear live system (tree equations not imposed) and left ends of leftT.jl by continuation in the difference of (x,q); all other equations hold along the path (32 unknowns: z, g, k11, k13, k14; rank 27); output z (23), y (9); output z (23), p (16)
include("../newtS.jl"); include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
perms(a) = length(a)==1 ? [a] : [[x;p] for (i,x) in enumerate(a) for p in perms(deleteat!(copy(a),i))]
const RT = 27; ins(y) = [gp(y[1:6]);y[7];zero(y[1]);y[8:9]]; scaley(q,f) = [q[23:28].*f;q[19]*f;q[21]*f;q[22]*f]; key(v) = (l = sum(abs,v[1:4])/4; [v[1:4]/l;v[5]/l;v[6]/l^2]); scalep(p,f) = [p[1]*f;p[2];p[3:16].*f]
fj(w,P,de) = (z = w[1:23]; p = ins(w[24:32]); [fl(z);zres(p,zdata(z[1:6]+de))])
okn(w) = (Q = live(w[1:23]); sep(allnodes(Q))>2e-5 && maximum(abs,w)<15)
function path(w, de; maxj=160)
    s = 0.; h = .05; nj = 0; wo = w; so = 0.; first = true; P = precond(live(w[1:23]))
    while s<1
        nj>maxj && return w,s; s2 = min(1.,s+h); x = first ? w : w+(w-wo)*(s2-s)/(s-so); ok = false; f(u) = fj(u,P,(1-s2)*de)
        for it in 1:5; r = f(x); n = norm(r); if n<1e-9; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; S = svd(ForwardDiff.jacobian(f,x)); d = S.V[:,1:RT]*((S.U[:,1:RT]'*r)./S.S[1:RT]); (norm(d)>.25 || !all(isfinite,d)) && break; x -= d; end
        if ok && okn(x); wo = w; so = s; w = x; s = s2; h = min(1.7h,.3); first = false; P = precond(live(w[1:23])); else h /= 3; h<2e-5 && return w,s; end
    end
    w,1.
end
function main()
    Z = reduce(vcat,rd.(split(ARGS[4],","))); length(Z)>400 && (Z = Z[round.(Int,range(1,length(Z),length=400))]); L = reduce(vcat,rd.(ARGS[5:end])); K = hc([key(q[1:6]) for q in L]); t0 = time(); io = open(ARGS[3],"a"); pl = perms([1,2,3,4]); sc = [.3,.3,.3,.3,1.,1.]; n = 0; ns = 0; ss = Float64[]; tl = time()
    cand = Tuple{Float64,Int,Int,Int}[]; for (i,z) in enumerate(Z), (a,pm) in enumerate(pl); k = key([z[pm];z[5:6]]); d = vec(sum(abs2,(K.-k)./sc;dims=1)); for j in partialsortperm(d,1:min(6,length(d))); push!(cand,(sqrt(d[j]),i,a,j)); end; end; sort!(cand); cand = shuffle(rng,cand[1:min(end,6000)]); seen = Dict{Tuple{Int,Int},Int}(); println("solutions ",length(Z)," left ",length(L)," distances ",[round(cand[min(end,k)][1],sigdigits=2) for k in (1,10,100,1000)]); flush(stdout)
    for (d,i,a,j) in cand
        time()-t0>tmax && break; get(seen,(a,j),0)>=1 && continue; seen[(a,j)] = get(seen,(a,j),0)+1; z = copy(Z[i]); z[1:4] = z[pl[a]]; q = L[j]; f = sum(abs,z[1:4])/sum(abs,q[1:4]); v0 = [q[1:4].*f;q[5]*f;q[6]*f^2]; w = [z;scaley(q,f)]; n += 1; r = trycatch(()->path(w,v0-z[1:6])); r===nothing && continue; w,s = r; push!(ss,s)
        if s==1; ns += 1; P = precond(live(w[1:23])); Q = live(w[1:23]); nL = lefthalf(ins(w[24:32]),w[1:6]).x; b = [Q.b1;Q.eta]; sv = svdvals(ForwardDiff.jacobian(u->fj(u,P,zeros(6)),w)); println(io,join(w," ")); flush(io); ns<=8 && @printf("ALL %d d %.2f res %.0e sep %.0e |b| %.0e..%.0e sv %s\n  nodes %s\n",ns,d,norm(fj(w,P,zeros(6))),sep([nL;Q.y]),minimum(abs,b),maximum(abs,b),string(round.(sv[[1,26,27,28]],sigdigits=2)),string(round.([nL;reverse(Q.y)],digits=3))); flush(stdout); end
        if time()-tl>15; tl = time(); println("t ",round(time()-t0)," paths ",n," arrived ",ns," best s ",round.(sort(ss,rev=true)[1:min(end,5)],digits=2)," d ",round(d,digits=2)); flush(stdout); end
    end
    println("end: paths ",n," arrived ",ns)
end
main()
