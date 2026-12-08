# hn.jl SEED SECONDS OUT WALK POOL,POOL,.. : node zeros and real right ends 1'..15' with v in V(8) (continuation from near pairs), then 16', 17', y2 by LM; output z (27)
include("../match20.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
function cand(S, P, T)
    C = Tuple{Float64,Vector{Float64}}[]; t1 = time(); n = 0
    while time()-t1<T; w = trycatch(()->start(P,rng)); w===nothing && continue; r = trycatch(()->V815(w[1:14])); (r===nothing || !all(isfinite,r[2])) && continue; n += 1; a = vec(sum(abs2,r[2]'*S;dims=1)); i = argmax(a); push!(C,(sqrt(max(0,1-a[i])),[w[1:14];i])); end
    sort!(C;by=first); n, C
end
okr(u, nd, d) = d>0 && sep([0;u;nd])>3e-5 && maximum(abs.(nd.-.5))<3
function main()
    Z = rd(ARGS[4]); P = reduce(vcat,rd.(split(ARGS[5],","))); io = open(ARGS[3],"a"); S = hc([unit(sg(8).*z[8:15]) for z in Z]); t0 = time(); n = n1 = n2 = nl = nz = ng = c = 0; fin = Float64[]; res = Float64[]
    while time()-t0<tmax
        nb,C = cand(S,P,4.); c += nb; D0 = Tuple{Float64,Vector{Float64}}[]; t1 = time()
        for (d,x) in C; time()-t1>4 && break; q = [Z[Int(x[15])][1:7];x[1:14]]; r = G15(q); J = ForwardDiff.jacobian(G15,q); all(isfinite,J) || continue; F = svd(J); push!(D0,(norm((F.U[:,1:14]'*r)./F.S[1:14]),q)); end; sort!(D0;by=first); t1 = time()
        for (d,q) in D0
            (time()-t1>25 || time()-t0>tmax) && break; n += 1; r = trycatch(()->cont15(q;maxj=200,hmin=1e-5)); r===nothing && continue; push!(fin,1-r[2]); r[2]==1 || continue; q = r[1]; n1 += 1; u = q[1:7]; w = q[8:21]; R = right17([w;zeros(5)];up=15); d0,nd = rnodes(R,[w;zeros(5)]); okr(u,nd[[1;5:15]],d0) || continue; n2 += 1; D = dath(u)
            n2<=4 && (println("v in V(8), step ",round(d,sigdigits=2)," sv ",round.(svdvals(ForwardDiff.jacobian(G15,q))[12:15],sigdigits=1),"\n  u ",round.(u,digits=3)," right ",round.(nd[1:15],digits=3)); flush(stdout))
            for _ in 1:40
                nl += 1; a() = -.2+1.4rand(rng); b = [a();.3randn(rng);a();.3randn(rng);a();pi*rand(rng)]; r = trycatch(()->lm(x->B2(x,D,u,w),b;maxit=40,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(res,r[2]); r[2]<1e-9 || continue; b = r[1]; nz += 1; z = [u;b[1];w;b[2:6]]; L = lin20(z); d0,nd = rnodes(L.R,z[9:end]); al = [0;u;z[8];L.X.y1;nd[[1;5:17]]]; sp = sep(al); sv = svdvals(ForwardDiff.jacobian(f20,z)); good = sp>3e-5 && sv[18]>1e-9 && maximum(abs.(al.-.5))<3; good && (ng += 1; println(io,join(z," ")); flush(io))
                (good ? ng<=12 : nz<=6) && (@printf("%s res %.0e sep %.0e sv %s W-rank %s\n  u %s y2 %.3f y1 %.3f a11 %.3f a22 %.3f right %s k %s\n",good ? "GOOD" : "zero",norm(f20(z)),sp,string(round.(sv[16:19],sigdigits=1)),string(round.(svdvals(L.X.A),sigdigits=1)),string(round.(z[1:7],digits=3)),z[8],L.X.y1,L.X.a11,L.X.a22,string(round.(nd,digits=3)),string(round.([z[19];z[23];z[25]],digits=3))); flush(stdout))
            end
        end
        isempty(fin) || println("t ",round(time()-t0)," ends ",c," cand ",length(D0)," shortest ",round.(first.(D0[1:min(end,3)]),sigdigits=2)," paths ",n," arrived ",n1," separated ",n2," LM ",nl," zeros ",nz," good ",ng," 1-s ",round.(sort(fin)[unique(clamp.([1,2,3,length(fin)÷4,length(fin)÷2],1,length(fin)))],sigdigits=2)," res ",round.(first(sort(res),3),sigdigits=2)); flush(stdout)
    end
end
main()
