# w3.jl SEED SECONDS OUT CAND(v1 output) POOL.. : walks in the 2-parameter family of visible joint zeros (pattern X and left end of leftT.jl) towards pool entries of real right ends, then continuation of the end in (g',nu') and Gauss-Newton for fl; output z (23), y (9)
include("../fullS.jl"); include("../ends.jl"); include("../leftT.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; BLAS.set_num_threads(1)
ins(y) = [gp(y[1:6]);y[7];zero(y[1]);y[8:9]]; G(u) = [resX(u[1:11]);zres(ins(u[12:20]),zdata(u[1:6]))]
const SC = [.004,.06,.3,.6,.6,.3]
"plane with (k,y) near the given values: data or nothing"
function track(v, ky, n0)
    D = datX(v); R5 = svd(hcat(D.M7,normcols(D.J7),normcols(D.T7))).U[:,1:5]; m = R5'*D.M7; j = R5'*D.J7; t = R5'*D.T7; f(u) = (n = u[1:5]; [m'*n*u[6]-j'*n; m'*n*u[7]-t'*n; sum(abs2,n)-1])
    n = n0===nothing ? svd([j'-ky[1]*m';t'-ky[2]*m']).V[:,5] : R5'*n0; u = [unit(n);ky]
    for it in 1:8; r = f(u); norm(r)<1e-12 && break; d = ForwardDiff.jacobian(f,u)\r; norm(d)>.5 && return nothing; u -= d; end
    norm(f(u))<1e-10 || return nothing; P = D.M*compl(reshape(m'*u[1:5],3,1)); (ky=u[6:7], n=R5*u[1:5], P=P, g=gnu(V6ofP(P)), D=D)
end
"continuation of a real end e (10) from (g',nu') = g0 to g1; equations E6, E9, E10 and U(6), rank 9"
function cont(e, g0, g1)
    f(e,g) = (r = genE3(e); U = ker(r[2][7:10],6); [r[1];vec(compl(U6of(gg(g[1:5]),g[6]))'*U)]); s = 0.; h = .25; nj = 0; eo = e; so = 0.; first = true
    while s<1
        nj>150 && return nothing; s2 = min(1.,s+h); g = g0+s2*(g1-g0); x = first ? e : e+(e-eo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = f(x,g); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(x->f(x,g),x)); d = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; eo = e; so = s; e = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing; end
    end
    e
end
function gn(z)
    r = fl(z); n = norm(r)
    for it in 1:30
        n<1e-11 && return z,n; S = svd(ForwardDiff.jacobian(fl,z)); d = -S.V[:,1:RK]*((S.U[:,1:RK]'*r)./S.S[1:RK]); nd = norm(d); nd>.2 && (d *= .2/nd); ok = false
        for h in 0:7; z2 = z+d/2^h; r2 = fl(z2); n2 = norm(r2); if isfinite(n2) && n2<n*(1-.1/2^h); z = z2; r = r2; n = n2; ok = true; break; end; end
        ok || break
    end
    n<1e-9 && return z,n; z,res,_ = lm(fl,z;maxit=60,stepmax=.2); z,res
end
function main()
    C = reduce(vcat,[rd(f) for f in split(ARGS[4],",")]); P = reduce(vcat,rd.(ARGS[5:end])); PG = hc([p[11:16] for p in P])./SC; t0 = time(); io = open(ARGS[3],"a"); n = 0; nr = 0; tr = 0; ds = Float64[]; rs = Float64[]; nst = 0; nc = 0
    near(g) = (d = vec(sum(abs2,PG.-g./SC;dims=1)); i = argmin(d); (sqrt(d[i]),i)); println("cand ",length(C)," pool ",length(P)); flush(stdout)
    while time()-t0<tmax
        c = rand(rng,C); uu = [c[1:11];c[22:30]]; v = uu[1:11]; T = trycatch(()->track(v,c[12:13],nothing)); T===nothing && continue; d,i = near(T.g); st = .1; n += 1
        for k in 1:120
            nst += 1; a = trycatch(()->(N = tang(G,uu,18); e = N*randn(rng,2); proj(G,uu+e*st*rand(rng)/norm(e),18))); if a===nothing || !a[2]; st *= .8; continue; end
            T2 = trycatch(()->track(a[1][1:11],T.ky,T.n)); T2===nothing && (st *= .8; continue); d2,i2 = near(T2.g); nd = [0;1;a[1][1:4];a[1][10:11];T2.D.X.y2]
            if isfinite(d2) && d2<d && sep(nd)>3e-3 && maximum(abs.(nd.-.5))<2; uu = a[1]; v = uu[1:11]; T = T2; d = d2; i = i2; st *= 1.5; else st *= .85; end; st<1e-4 && break
        end
        push!(ds,d); n<=5 && (println("walk ",n," d ",d," t ",time()-t0); flush(stdout)); d<12 || continue
        dd = vec(sum(abs2,PG.-T.g./SC;dims=1)); for i in partialsortperm(dd,1:4)
        p = P[i]; tr += 1; e = trycatch(()->cont(p[1:10],p[11:16],T.g)); e===nothing && continue; nc += 1; z = [v;e[1:2];.1;.15;e[3:10]]; res = norm(fl(z)); push!(rs,res); (res<1e-7 && maximum(abs,z)<15) || continue; sv = svdvals(ForwardDiff.jacobian(fl,z)); sv[16]>1e-9 || continue
        Q = trycatch(()->live(z)); Q===nothing && continue; nr += 1; s = sep(allnodes(Q)); m,bt = consist(Q)
        nr<=15 && @printf("LIN %d try %d d %.1e res %.0e sep %.0e mom %.0e bt %.0e err %.0e T %s\n   |b| %.0e..%.0e nodes %s sv %s\n",nr,tr,d,res,s,maximum(abs,m),maximum(abs,bt)/maximum(abs,Q.tr),Q.err,string(round.(precond(Q)*raw4(z;Q=Q),digits=3)),minimum(abs,[Q.b1;Q.eta]),maximum(abs,[Q.b1;Q.eta]),string(round.(allnodes(Q),digits=3)),string(round.(sv[15:18],sigdigits=2)))
        s>1e-5 && println(io,join([z;uu[12:20]]," ")); flush(io); flush(stdout); end
    end
    println("continued ",nc," walks ",n," steps ",nst," d quantiles ",round.(sort(ds)[max.(1,round.(Int,length(ds)*[.01,.1,.5]))],sigdigits=2)," tries ",tr," zeros ",nr," best nonzero ",round.(first(sort(filter(>(1e-9),rs)),5),sigdigits=2))
end
main()
