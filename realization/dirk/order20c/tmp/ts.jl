# ts.jl MODE SEED SECONDS OUT ZEROS.. : ten tree equations G = 0 of order 21; MODE 45 (l45.jl output) or 44 (j44.jl output).  First descent in double precision for S = L^-1 G L^-T, LL' = sum |b| x x' (eigenvalues of S in [-1,1]) inside the zero set of the linear part, then natnewt in double-double arithmetic.  Output as t45.jl, t44.jl
const MODE = parse(Int,ARGS[1]); include(MODE==45 ? "../joint45.jl" : "../joint44.jl"); include("../natN.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[2])); tmax = parse(Float64,ARGS[3]); BLAS.set_num_threads(1)
@static if MODE==45
    const RKT = RK45; rd1(v) = (a = from45(v); (a[1],(a[2],a[3]))); Fz(z, o) = F45(z,o[1],o[2]); lv(z, o) = live45(z,o[1]); ostr(o) = [string.(o[1]);string(o[2])]
else
    const RKT = RK44; rd1(v) = (v[1:48],Int(v[49])); Fz(z, o) = F44(z;exl=o); lv(z, o) = live44(z); ostr(o) = [string(o)]
end
Z = [rd1(parse.(Float64,split(l))) for f in ARGS[5:end] for l in eachline(f)]; const NP = length(Z[1][1])-RKT
function Sof(Q)
    b = [Q.b1;Q.eta]; T = eltype(b); X = vcat([i==a ? one(T) : zero(T) for i in 1:5, a in 2:5],-Q.rho[:,2:5]./Q.eta); M = X'*(abs.(b).*X); G = X'*(b.*X); d = [1/sqrt(M[i,i]) for i in 1:4]; M = d.*M.*d'; G = d.*G.*d'; L = zeros(T,4,4)
    for j in 1:4; L[j,j] = sqrt(M[j,j]-sum(abs2,L[j,1:j-1];init=zero(T))); for i in j+1:4; L[i,j] = (M[i,j]-dot(L[i,1:j-1],L[j,1:j-1]))/L[j,j]; end; end
    Y = LowerTriangular(L)\G; S = LowerTriangular(L)\Matrix(Y'); [S[a,c]*(a==c ? one(T) : T(sqrt(2.))) for a in 1:4 for c in a:4]
end
nodes(z, Q) = (N = nodesV(h18(f64(z[1:17]))); (N[1], [N[2];reverse(f64(Q.y))])); lsepn(n) = sep(n[[1;5:length(n)-4;length(n)]])
function okz(z, o; s0=1e-5, big=40.); maximum(abs,f64(z))<big || return false; Q = trycatch(()->lv(z,o)); Q===nothing && return false; N = trycatch(()->nodes(z,Q)); N!==nothing && N[1]>0 && sep(f64([Q.cl;Q.y]))>s0 && lsepn(N[2])>s0/10 && maximum(abs,f64([Q.b1;Q.eta]))<1e9; end
"barrier: close live nodes (distance below .006), large weights, nodes far away"
function pen(Q, ka); x = [Q.cl;Q.y]; n = length(x); p = sortperm(f64(vals(x))); T = eltype(x); d(i) = (e = x[p[i+1]]-x[p[i]]; e<.006 ? 1-e/.006 : zero(T)); b = sqrt(sum(abs2,[Q.b1;Q.eta])); T[[ka*d(i) for i in 1:n-1];b>100 ? ka*log(b/100)/5 : zero(T);[abs(y-.5)>1.2 ? ka*(abs(y-.5)-1.2) : zero(T) for y in x]]; end
function desc(F, g, z; maxit=150, good=z->true, tol=1e-7)          # Levenberg-Marquardt inside {F = 0}
    v = g(z); la = 1e-2; smax = .15
    for it in 1:maxit
        n = norm(v); n<tol && return z,n,it; S0 = svd(ForwardDiff.jacobian(F,z);full=true); N = S0.V[:,RKT+1:end]; D = ForwardDiff.jacobian(c->g(z+N*c),zeros(size(N,2))); all(isfinite,D) || return z,n,it; S = svd(D); st = false
        for _ in 1:12
            d = -N*(S.V*((S.S./(S.S.^2 .+(la*S.S[1])^2)).*(S.U'*v))); nd = norm(d); nd>smax && (d *= smax/nd); a = trycatch(()->proj(F,z+d,RKT;tol=1e-10)); if a!==nothing && a[2] && good(a[1]); v2 = trycatch(()->g(a[1])); if v2!==nothing && all(isfinite,v2) && norm(v2)<n*(1-2e-4); z = a[1]; v = v2; la = max(la/4,1e-10); st = true; break; end; end
            la *= 4; la>1e3 && break
        end
        st || return z,n,it
    end
    z,norm(v),maxit
end
"affine invariant Newton's method inside {F = 0} in double precision"
function natP(F, g, z; maxit=150, smax=.25, good=z->true)
    v = g(z); la = 1.; nc = Inf; best = (Inf,z)
    for it in 1:maxit
        S0 = svd(ForwardDiff.jacobian(F,z);full=true); N = S0.V[:,RKT+1:end]; D = ForwardDiff.jacobian(c->g(z+N*c),zeros(size(N,2))); all(isfinite,D) || return best...,it; sc = [1/norm(D[i,:]) for i in axes(D,1)]; S = svd(sc.*D); P(v) = -S.V*((S.U'*(sc.*v))./S.S); c = P(v); nc = norm(c); nc<best[1] && (best = (nc,z)); (nc<1e-7 || !isfinite(nc) || nc>1e4) && return best...,it; la = min(1.,2la,smax/nc); st = false
        while la>1e-4*min(1,smax/nc); a = trycatch(()->proj(F,z+N*(la*c),RKT;tol=1e-10)); if a!==nothing && a[2] && good(a[1]); v2 = trycatch(()->g(a[1])); if v2!==nothing && all(isfinite,v2) && norm(P(v2))<(1-la/4)*nc; d = norm(P(v2)+(la-1)*c); z = a[1]; v = v2; la = min(1.,la*clamp(nc*la/(2d+1e-300),.5,4.)); st = true; break; end; end; la /= 2.5; end
        st || return best...,it
    end
    best...,maxit
end
function main()
    io = open(ARGS[4],"a"); t0 = time(); n = ns = nd = 0; fin = Float64[]; nw = Float64[]; tl = time(); println("starts ",length(Z)," parameters ",NP); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," runs ",n," |S| ",round.(first(sort(fin),5),sigdigits=2)," median ",isempty(fin) ? 0 : round(sort(fin)[end÷2+1],sigdigits=2)," finished ",nd," |c| ",round.(first(sort(nw),3),sigdigits=2)," sol ",ns); flush(stdout); end
        z,o = rand(rng,Z); F(z) = Fz(z,o); g(z) = Sof(lv(z,o)); z = copy(z); z[end-1:end] = (.02 .+.5rand(rng,2)).*rand(rng,[-1,1],2); for _ in 1:rand(rng,0:8); a = trycatch(()->proj(F,z+tang(F,z,RKT)*(.05*randn(rng,NP)),RKT;tol=1e-10)); (a!==nothing && a[2] && okz(a[1],o)) && (z = a[1]); end
        okz(z,o) || continue; n += 1; s0 = min(1e-5,sep((Q = lv(z,o); [Q.cl;Q.y]))/10); good(z) = okz(z,o;s0=s0); function runs(z); it = 0; nS = norm(g(z)); for ka in (.15,.05,.015,.004,.001,0.); h(z) = (Q = lv(z,o); [Sof(Q);pen(Q,ka)]); a = desc(F,h,z;good=good,maxit=60,tol=ka==0 ? 1e-7 : .3ka); z = a[1]; it += a[3]; n2 = norm(g(z)); (ka<=.015 && n2>.1) && break; nS = n2; end; z,norm(g(z)),it; end; r = n==1 ? runs(z) : trycatch(()->runs(z)); r===nothing && continue; push!(fin,r[2]); n<=8 && (b = (Q = lv(r[1],o); [Q.b1;Q.eta]); @printf("run %d |S| %.2f -> %.1e it %d |b| %.0e..%.0e negative %d\n",n,norm(g(z)),r[2],r[3],minimum(abs,b),maximum(abs,b),sum(b.<0)); flush(stdout)); r[2]<.05 || continue
        G(z) = raw10(lv(z,o)); a = trycatch(()->natP(F,G,r[1];good=good)); a===nothing && continue; push!(nw,a[1]); length(nw)<=10 && (println("   Newton |S| ",r[2]," |c| ",a[1]," it ",a[3]); flush(stdout)); a[1]<1e-3 || continue; nd += 1; z = DD.(a[2]); r = nd==1 ? natnewt(F,G,z,RKT;good=good,tmax=90.,maxit=60) : trycatch(()->natnewt(F,G,z,RKT;good=good,tmax=90.,maxit=60)); r===nothing && continue; println("finish |c| ",r[2]); r[2]<1e-11 || continue; ns += 1; Q = lv(r[1],o); b = f64([Q.b1;Q.eta]); N = nodes(r[1],Q); println(io,join([string.(r[1]);ostr(o)]," ")); flush(io)
        @printf("SOL %d run %d it %d |c| %.0e sep %.0e |b| %.0e..%.0e mom %.0e sv %s\n  nodes %s\n",ns,n,r[3],r[2],sep(N[2]),minimum(abs,b),maximum(abs,b),maximum(abs,f64(consist21(Q))),string(round.(r[4][end-2:end],sigdigits=2)),string(round.(N[2],digits=3))); flush(stdout)
    end
    println("end runs ",n," sol ",ns)
end
main()
