# zq.jl SEED SECONDS OUT JOINTVIS,.. (zm.jl) POOL.. : real right ends for joint visible zeros y (19) | L (10): as zr.jl, walk in their 4-parameter family; output w (45)
include("../left43r.jl")
Fvl(v) = [vis43(v[1:19]);resL(v[20:29],dof(v[1:19]))]
okL(v) = (Z = zero43([v[20:29];zeros(16)];up=15); M = Z.R.M2; t = (M[1,1]+M[2,2])/2; t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1])>0 && sep([0;v[1:5]])>1e-4); @isdefined(planesP) || include("../ends.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const SC = [.004,.06,.3,.6,.6,.3]; const RV = 25
"stages 13' and the plane <11',12'> from V3: N3 = annihilator of U2+V3"
function planes(y); Y = vis43(y[1:19];full=true); M = sg(8).*compl(hcat([Y.K.U;zeros(1,2)],Y.V)); D = (M=M, M7=M[1:7,:], J7=Jmat(Float64)[1:7,1:8]*M, T7=Tmat(Float64)[1:7,1:8]*M); [(k=o.k,y=o.y,P=o.P,disc=o.disc,g=gnu(V6ofP(o.P))) for o in planesP(D,rng;tries=12) if o.sv>1e-9]; end
"the same plane after a small change of y: Newton from the previous functional n7 (seven coordinates), k, node"
function plane1(y, n7, k, x)
    Y = vis43(y[1:19];full=true); M = sg(8).*compl(hcat([Y.K.U;zeros(1,2)],Y.V)); M7 = M[1:7,:]; J7 = Jmat(Float64)[1:7,1:8]*M; T7 = Tmat(Float64)[1:7,1:8]*M; R5 = svd(hcat(M7,normcols(J7),normcols(T7))).U[:,1:5]; m = M7'*R5; j = J7'*R5; t = T7'*R5; u = [unit(R5'*n7);k;x]
    for it in 1:12; n = u[1:5]; r = [u[6]*(m*n)-j*n;u[7]*(m*n)-t*n;sum(abs2,n)-1]; norm(r)<1e-11 && (c = m*n; P = M*compl(reshape(c,3,1)); B = hcat(P[1:7,:],Jmat(Float64)[1:7,1:8]*P); co = B\(Tmat(Float64)[1:7,1:8]*P); d = (co[1,1]-co[2,2])^2/4+co[1,2]*co[2,1]; return (k=u[6],y=u[7],n7=R5*n,disc=d,g=gnu(V6ofP(P)))); J = [u[6]*m-j m*n zeros(3); u[7]*m-t zeros(3) m*n; 2n' 0 0]; d = J\r; norm(d)>.5 && return nothing; u -= d; end
    nothing
end
"n7 for a plane found by planesP"
function n7of(y, o); Y = vis43(y[1:19];full=true); M = sg(8).*compl(hcat([Y.K.U;zeros(1,2)],Y.V)); M7 = M[1:7,:]; J7 = Jmat(Float64)[1:7,1:8]*M; T7 = Tmat(Float64)[1:7,1:8]*M; R5 = svd(hcat(M7,normcols(J7),normcols(T7))).U[:,1:5]; R5*svd([o.k*M7'-J7';o.y*M7'-T7']*R5).V[:,5]; end
function conte(e, g0, g1)
    f(e,g) = (r = genE3(e); U = ker(r[2][7:10],6); [r[1];vec(compl(U6of(gg(g[1:5]),g[6]))'*U)]); s = 0.; h = .25; nj = 0; eo = e; so = 0.; first = true
    while s<1
        nj>150 && return nothing; s2 = min(1.,s+h); g = g0+s2*(g1-g0); x = first ? e : e+(e-eo)*(s2-s)/(s-so); ok = false
        for it in 1:6; r = f(x,g); n = norm(r); if n<1e-10; ok = true; break; end; isfinite(n) || break; nj += 1; S = svd(ForwardDiff.jacobian(x->f(x,g),x)); d = S.V[:,1:9]*((S.U[:,1:9]'*r)./S.S[1:9]); (norm(d)>.2 || !all(isfinite,d)) && break; x -= d; end
        if ok && maximum(abs,x)<20; eo = e; so = s; e = x; s = s2; h *= 1.7; first = false; else h /= 3; h<1e-4 && return nothing; end
    end
    e
end
okv(y) = (Y = vis43(y[1:19];full=true); (ab,x16,k16,e) = nodV(Y); a = [nodesZ(y[1:13]);ab;x16]; !any(isnan,ab) && sep(a)>1e-3 && maximum(abs.(a.-.5))<4 && e<1e-6)
function main()
    Z = reduce(vcat,[rd(f) for f in split(ARGS[4],",") if isfile(f)]); Z = filter(y->(s = svdvals(ForwardDiff.jacobian(Fvl,y)); s[25]>1e-7 && s[26]<1e-2*s[25]),Z); P = reduce(vcat,rd.(ARGS[5:end])); PG = hc([p[11:16] for p in P])./SC; near(g) = (d = vec(sum(abs2,PG.-g./SC;dims=1)); i = argmin(d); (sqrt(d[i]),i)); t0 = time(); io = open(ARGS[3],"a"); c = zeros(Int,6); ds = Float64[]; tl = time(); er = Float64[]
    println("regular zeros ",length(Z)); for y in Z[1:min(end,4)]; println("  planes ",[(round(o.k,digits=3),round(o.y,digits=3),round(o.disc,sigdigits=2),round(near(o.g)[1],sigdigits=2)) for o in planes(y)]); end; flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," walks, steps, conts, ends, zeros, written ",c," d ",round.(first(sort(ds),4),sigdigits=2)," start residuals ",round.(first(sort(er),3),sigdigits=2)); flush(stdout); end
        y = rand(rng,Z); O = trycatch(()->planes(y)); (O===nothing || isempty(O)) && continue; o = rand(rng,O); o = trycatch(()->plane1(y,n7of(y,o),o.k,o.y)); o===nothing && continue; d,_ = near(o.g); st = .03; c[1] += 1
        for _ in 1:rand(rng,[40,100,200])
            c[2] += 1; a = trycatch(()->proj(Fvl,y+tang(Fvl,y,RV)*(st*randn(rng,4)),RV)); if a===nothing || !a[2] || trycatch(()->okv(a[1]) && okL(a[1]))!==true; st *= .7; st<1e-5 && break; continue; end; o2 = trycatch(()->plane1(a[1],o.n7,o.k,o.y)); o2===nothing && (st *= .7; continue); d2,_ = near(o2.g)
            if isfinite(d2) && d2<d; y = a[1]; o = o2; d = d2; st *= 1.4; else st *= .8; end; st<1e-5 && break
        end
        push!(ds,d); o.disc>0 || continue; dd = vec(sum(abs2,PG.-o.g./SC;dims=1)); ab = nodV(vis43(y[1:19];full=true))[1]
        for i in partialsortperm(dd,1:15)
            c[3] += 1; e = trycatch(()->conte(P[i][1:10],P[i][11:16],o.g)); e===nothing && continue; c[4] += 1; q = [y[1:13];e;o.k;1-o.y;1-ab[1];1-ab[2];.1;.15]; push!(er,norm(f43(q))); r = trycatch(()->proj(x->f43([x;.1;.15]),q[1:27],RK43;smax=.5,tol=1e-10)); (r===nothing || !r[2]) && continue; q = [r[1];.1;.15]; c[5] += 1; R = trycatch(()->right43(q)); R===nothing && continue; nd = [0;q[1:5];(1 .-R.x[[1;5:22]])]; sep(nd)>1e-5 || continue; u = [q[1:27];y[20:29]]; G(u) = Fr43(u,zeros(8)); r = trycatch(()->proj(G,u,RR43;tol=1e-10)); (r===nothing || !r[2]) && (println("  joint projection failed ",norm(G(u))); continue); u = r[1]; hh = trycatch(()->hofL(u[28:37],dof(u[1:27]))); hh===nothing && continue; w = [u[1:27];.1;.15;lofh43(hh,1)]; println("joint residual ",norm(FJ43(w))); a = trycatch(()->proj(FJ43,w,RJ43;tol=1e-10)); if a!==nothing && a[2]; w = a[1]; elseif norm(FJ43(w))<1e-6; println("  kept without projection"); else println("  projection failed"); continue; end; q = w[1:29]; c[6] += 1; println(io,join(w," ")); flush(io)
            c[6]<=4 && (sv = svdvals(ForwardDiff.jacobian(f43,q)); Q = live43(q); (mo,bt) = consist43(Q); @printf("ZERO res %.0e sep %.0e sv %s d %.1e moments %.0e, with t %.0e, rows %.0e, |b| %.0e..%.0e tree %.1e\n  x %s right %s\n",norm(f43(q)),sep(nd),string(round.(sv[20:22],sigdigits=2)),d,maximum(abs,mo),maximum(abs,bt),Q.err,minimum(abs.([Q.b1;Q.eta])),maximum(abs.([Q.b1;Q.eta])),tree43(Q),string(round.(q[1:5],digits=3)),string(round.(1 .-R.x,digits=3))); flush(stdout))
        end
    end
    println("end ",c)
end
main()
