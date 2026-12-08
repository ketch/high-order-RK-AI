# hb.jl SEED SECONDS OUT NODEZEROS POOL.. : for zeros u of fh, right ends with V(8) = <v> and the two equations for p_1, by continuation from real ends of the pool; output z (27)
include("../full20.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
"Newton homotopy: E (first ne numbers) kept, the others go to zero linearly"
function cont(F, q, ne, rk; maxj=250, big=20.)
    r0 = F(q); t = [zeros(ne);r0[ne+1:end]]; s = 0.; h = .05; nj = 0; qo = q; so = 0.; first = true
    while s<1
        nj>maxj && return q,s,nj; s2 = min(1.,s+h); x = first ? q : q+(q-qo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = F(x)-(1-s2)*t; n = norm(r); if n<1e-10; ok = true; break; end; (isfinite(n) && n<10) || break; nj += 1; J = ForwardDiff.jacobian(F,x); all(isfinite,J) || break; S = svd(J); d = S.V[:,1:rk]*((S.U[:,1:rk]'*r)./S.S[1:rk]); norm(d)>.3 && break; x -= d; end
        if ok && maximum(abs,x)<big; qo = q; so = s; q = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-5 && return q,s,nj; end
    end
    q,1.,nj
end
function start(P)
    p = rand(rng,P); a() = -.1+1.2rand(rng); kk() = .3randn(rng); b = p[1:10]
    for _ in 1:10; w = [b;kk();a();a();a();kk();a();kk();a();pi*rand(rng)]; f(q) = right17([b;q;w[13:19]];up=13).E[4:4]; r = trycatch(()->lm(f,w[11:12];maxit=30)); (r!==nothing && r[2]<1e-10) && (w[11:12] = r[1]; return w); end
    nothing
end
function main()
    U = unique(u->round.(sort(u),digits=5),rd(ARGS[4])); P = reduce(vcat,rd.(ARGS[5:end])); io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; ss = Float64[]; tl = time(); js = 0; println("node zeros ",length(U)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," paths ",n," steps ",js," arrived ",nz," good ",ng," s ",round.(sort(ss,rev=true)[1:min(end,8)],digits=2)," median ",isempty(ss) ? 0 : round(sort(ss)[end÷2+1],digits=3)); flush(stdout); end
        u = rand(rng,U); D = dath(u); w = start(P); w===nothing && continue; X = n==0 ? join20(D,u,.3,right17(w)) : trycatch(()->join20(D,u,.3,right17(w))); X===nothing && continue; n==0 && join20(D,u,.3,right17(w)); y2 = X.disc>0 ? X.g[2]/2+rand(rng,(-1,1))*sqrt(X.disc)/2 : X.g[2]/2; abs(y2)<3 || (y2 = rand(rng))
        F(q) = (R = right17(q[2:end]); [R.E;join20(D,u,q[1],R).res]); q = [y2;w]; n += 1; n==1 && println("sv ",round.(svdvals(ForwardDiff.jacobian(F,q)),sigdigits=2)); r = trycatch(()->cont(F,q,4,13)); r===nothing && continue; q,s,nj = r; js += nj; push!(ss,s); s==1 || continue; nz += 1
        z = [u;q]; L = lin20(z); d,nd = rnodes(L.R,z[9:end]); al = [0;u;z[8];L.X.y1;nd[[1;5:17]]]; sp = sep(al); sv = svdvals(ForwardDiff.jacobian(f20,z)); good = d>0 && sp>1e-5 && sv[18]>1e-9; good && (ng += 1; println(io,join(z," ")); flush(io))
        (good ? ng<=12 : nz<=8) && (@printf("%s res %.0e disc %.0e sep %.0e sv %s W-rank %s\n  u %s y2 %.3f y1 %.3f a11 %.3f a22 %.3f right %s k %s\n",good ? "GOOD" : "zero",norm(f20(z)),d,sp,string(round.(sv[16:18],sigdigits=1)),string(round.(svdvals(L.X.A),sigdigits=1)),string(round.(u,digits=3)),z[8],L.X.y1,L.X.a11,L.X.a22,string(round.(nd,digits=3)),string(round.([z[19];z[23];z[25]],digits=3))); flush(stdout))
    end
    println("end paths ",n," arrived ",nz," good ",ng," s ",round.(sort(ss,rev=true)[1:min(end,20)],digits=2))
end
main()
