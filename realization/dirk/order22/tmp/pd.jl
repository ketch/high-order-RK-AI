# pd.jl SEED SECONDS OUT JOINTVIS,.. (pc.jl, v (31)) POOL.. : real stages 1'..10' for joint visible zeros: walk in their 7-parameter family towards the pools of real ends in g = (g',nu'), then continuation of the ten stages; no projection in double precision at the end.  Output w (53) for build47.jl
include("../full47.jl"); include("../down22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const SC = [.004,.06,.3,.6,.6,.3]
"continuation of the ten stages e from g0 to g1 (../order21/tmp/zq.jl)"
function conte(e, g0, g1)
    f(e,g) = (r = genE3(e); U = ker(r[2][7:10],6); [r[1];vec(compl(U6of(gg(g[1:5]),g[6]))'*U)]); s = 0.; h = .25; nj = 0; eo = e; so = 0.; first = true
    while s<1
        nj>150 && return nothing; s2 = min(1.,s+h); g = g0+s2*(g1-g0); x = first ? e : e+(e-eo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = f(x,g); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(x->f(x,g),x)); d = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; eo = e; so = s; e = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing; end
    end
    e
end
okv(v) = okn(v) && maximum(abs,v)<60 && discL(v)>0
V38of(v) = Fp(v[1:21];full=true).P.V38
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); P = reduce(vcat,rd.(ARGS[5:end])); PG = hc([p[11:16] for p in P])./SC; near(g) = sqrt(minimum(sum(abs2,PG.-g./SC;dims=1))); t0 = tl = time(); io = open(ARGS[3],"a"); nx = 0; c = zeros(Int,6); ds = Float64[]; println("joint visible zeros ",length(Z))
    for v in Z[1:min(end,5)]; setref!(v); V = V38of(v); N = n1415(Fp(v[1:21];full=true).P); println("  14'15' disc ",round(N.disc,sigdigits=2)," 13': ",[(round(o.k,digits=3),round(o.x,digits=3),"disc",round(o.disc,sigdigits=2),"d",round(near(o.g),sigdigits=3),"res",round(o.res,sigdigits=1)) for o in ends13(V)]); end; flush(stdout)
    function pen(v, o); m = critV(V38of(v)).m; n = vcat(nodp(v),1 .- eig2m(m),1-o.x,1 .- o.x11); near(o.g)+3*max(0,-o.disc)+3*max(0,-disc2(m))+.03*log(1+(.004/sep(n))^2)+.1*sum(max.(0,abs.(n.-.5).-1))+.02*sum(max.(0,abs.(v[22:31]).-1.5)); end
    function walk1()
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," walks, steps, accepted, conts, ends, written ",c," d ",round.(first(sort(ds),5),sigdigits=3)," exceptions ",nx); flush(stdout); end
        v = rand(rng,Z); trycatch(()->setref!(v)); st = .05; G = trycatch(()->projP(Fv,v,RVL)); G===nothing && return 0; v = G.q; N = G.N; step(v,N,d) = (a = trycatch(()->projP(Fv,v+N*d,RVL)); a!==nothing && trycatch(()->okv(a.q))===true ? a : nothing)
        for _ in 1:rand(rng,0:20); a = step(v,N,st*randn(rng,7)); if a===nothing; st = max(.6st,1e-4); else; v = a.q; N = a.N; st = min(1.4st,.4); setref!(v); end; end
        O = trycatch(()->ends13(V38of(v))); (O===nothing || isempty(O)) && return 0; o = O[argmin([near(q.g)*(.5+rand(rng)) for q in O])]; d = pen(v,o); c[1] += 1; st = .03; dir = randn(rng,7); bad = 0
        for _ in 1:rand(rng,[60,150,300])
            c[2] += 1; x = st*(rand(rng)<.6 && bad==0 ? dir : randn(rng,7)); a = step(v,N,x); if a===nothing; st *= .6; bad += 1; st<1e-6 && break; continue; end; o2 = trycatch(()->next13(V38of(a.q),o)); o2===nothing && (st *= .6; bad += 1; continue); d2 = pen(a.q,o2)
            if isfinite(d2) && (d2<d || rand(rng)<exp(-(d2-d)/(.01+.01d))); d2<d ? (dir = a.N'*(a.q-v)/st; bad = 0) : (bad = 1); v = a.q; N = a.N; o = o2; d = d2; c[3] += 1; st = min(1.5st,.4); setref!(v); else; st *= .8; bad += 1; end; st<1e-6 && break; d<.02 && break
        end
        push!(ds,d); m = critV(V38of(v)).m; (o.disc>0 && disc2(m)>0) || return 0; dd = vec(sum(abs2,PG.-o.g./SC;dims=1)); d<3 || return 0
        for i in partialsortperm(dd,1:15)
            c[4] += 1; e = trycatch(()->conte(P[i][1:10],P[i][11:16],o.g)); e===nothing && continue; c[5] += 1; x1 = eig2m(m); w = [v[1:13];e;o.k;o.x;x1;v[20];v[21];v[18];v[19];v[16];v[17];v[14];v[15];.1;.15]; R = right20(w[14:35]); hh = trycatch(()->hofL(v[22:31],dof(v[1:13]))); hh===nothing && continue; w = [w;lofh43(hh,1)]; r = norm(FJ47(w)); Q = trycatch(()->live47(w[1:37])); Q===nothing && continue; mo,bt = consist47(Q); nd = [leftn47(w)[2];Q.y]
            println("joint residual ",r," (E ",norm(R.E)," e ",norm(R.e),") moments ",maximum(abs,mo)," with t ",maximum(abs,bt)," sep ",sep(nd)," |b| ",extrema(abs.([Q.b1;Q.eta]))," tree sums ",round.(precond5(Q)*raw5(Q),sigdigits=2)); flush(stdout); (r<1e-3 && sep(nd)>1e-7) || continue; c[6] += 1; println(io,join(w," ")); flush(io); c[6]<=3 && println("JOINT sv ",round.(svdvals(ForwardDiff.jacobian(FJ47,w))[41:45],sigdigits=2)," nodes ",round.(nd,digits=3)); break
        end
        1
    end
    while time()-t0<tmax; trycatch(walk1)===nothing && (nx += 1); end          # nx: walks that ended with an exception (singular matrix, NaN)
    println("end ",c," exceptions ",nx)
end
main()
