# w19.jl SEED SECONDS OUT ZEROS,.. POOL.. : real right ends for zeros of g19 (pattern 1,3): walk in the 2-parameter family towards pool entries, continuation of the end in (g',nu'); output z (21)
include("../full19.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const SC = [.004,.06,.3,.6,.6,.3]; gv(u) = g19(u;EX=[3])
dat(u) = (M = orth(N3of(u[1:4],u[5:9]).M); (M=M, M7=M[1:7,:], J7=Jmat(Float64)[1:7,1:8]*M, T7=Tmat(Float64)[1:7,1:8]*M))
function planes(u); D = dat(u); [(k=o.k,y=o.y,P=o.P,disc=o.disc,n11=o.n11,g=gnu(V6ofP(o.P))) for o in planesP(D,rng;tries=12) if o.sv>1e-9]; end
function cont(e, g0, g1)
    f(e,g) = (r = genE3(e); U = ker(r[2][7:10],6); [r[1];vec(compl(U6of(gg(g[1:5]),g[6]))'*U)]); s = 0.; h = .25; nj = 0; eo = e; so = 0.; first = true
    while s<1
        nj>150 && return nothing; s2 = min(1.,s+h); g = g0+s2*(g1-g0); x = first ? e : e+(e-eo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = f(x,g); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(x->f(x,g),x)); d = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; eo = e; so = s; e = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing; end
    end
    e
end
function main()
    Z = [v[1:9] for v in reduce(vcat,rd.(split(ARGS[4],","))) if v[end]==3]; P = reduce(vcat,rd.(ARGS[5:end])); PG = hc([p[11:16] for p in P])./SC; t0 = time(); io = open(ARGS[3],"a"); near(g) = (d = vec(sum(abs2,PG.-g./SC;dims=1)); i = argmin(d); (sqrt(d[i]),i)); c = zeros(Int,7); tl = time(); ds = Float64[]
    Z = filter(u->(s = svdvals(ForwardDiff.jacobian(gv,u)); s[7]>1e-6 && s[8]<1e-7*s[1]), Z); println("regular zeros ",length(Z)); for u in Z[1:min(end,12)]; println(round.(u,digits=3)," planes ",[(round(o.k,digits=3),round(o.y,digits=3),round(o.disc,sigdigits=2),round(near(o.g)[1],sigdigits=2)) for o in planes(u)]); end; flush(stdout); isempty(Z) && return
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," walks, steps, conts, arrived, zeros, written ",c," d ",round.(first(sort(ds),4),sigdigits=2)); flush(stdout); end
        u = rand(rng,Z); O = trycatch(()->planes(u)); (O===nothing || isempty(O)) && continue; o = rand(rng,O); o.disc>0 || rand(rng)<.3 || continue; d,i = near(o.g); st = .05; c[1] += 1
        for _ in 1:60
            c[2] += 1; a = trycatch(()->(N2 = tang(gv,u,7); proj(gv,u+N2*(st*randn(rng,2)),7))); if a===nothing || !a[2]; st *= .7; continue; end; O2 = trycatch(()->planes(a[1])); (O2===nothing || isempty(O2)) && (st *= .7; continue); j = argmin([abs(q.k-o.k)+abs(q.y-o.y) for q in O2]); o2 = O2[j]; d2,i2 = near(o2.g)
            if isfinite(d2) && d2<d && sep([0;1;a[1]])>2e-3 && maximum(abs.(a[1].-.5))<2; u = a[1]; o = o2; d = d2; st *= 1.4; else st *= .8; end; st<1e-5 && break
        end
        push!(ds,d); o.disc>0 || continue; dd = vec(sum(abs2,PG.-o.g./SC;dims=1))
        for i in partialsortperm(dd,1:6)
            c[3] += 1; e = trycatch(()->cont(P[i][1:10],P[i][11:16],o.g)); e===nothing && continue; c[4] += 1; z = [u;e[1:2];.1;.15;e[3:10]]; c[4]<=6 && (q = f19(z); println("parts e ",round(q[1],sigdigits=2)," tri ",round(norm(q[2:11]),sigdigits=2)," k3 ",round(q[12],sigdigits=2)," E ",round(norm(q[13:15]),sigdigits=2)," P ",round(norm(q[16:end]),sigdigits=2)," of ",length(q)); flush(stdout)); r = trycatch(()->proj(f19,z,RK19;smax=.5)); (r===nothing || !r[2]) && continue; z = r[1]; c[5] += 1; sv = svdvals(ForwardDiff.jacobian(f19,z)); R = trycatch(()->right19(z)); R===nothing && continue; nd = [0;z[1:4];(1 .- R.x[[1;5:18]])]; c[6] += 1
            c[6]<=12 && (@printf("ZERO res %.0e sep %.0e sv %s d %.1e\n  nodes x %s right %s k %s\n",norm(f19(z)),sep(nd),string(round.(sv[15:18],sigdigits=2)),d,string(round.(z[1:4],digits=3)),string(round.(1 .-R.x,digits=3)),string(round.(R.k,digits=3))); flush(stdout)); sep(nd)>1e-5 && (println(io,join(z," ")); flush(io))
        end
    end
    println("end ",c)
end
main()
