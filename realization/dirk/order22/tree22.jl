# tree22.jl : tools for the five tree equations of order 22 with 47 stages: features and merit function of a joint zero z (45, fam22.jl), walks, and natwalk (NOTES.md, Section 5).  Needs the global random generator rng
@isdefined(Fz) || include("fam22.jl"); @isdefined(natmet) || include("natN22.jl"); using Random, Printf; const NP = 10
lv(w) = live47(qofz(w)); alln(Q) = f64([Q.cl;reverse(Q.y)]); ln(w) = leftz(f64(w)); lsep(w) = sep(ln(w)[2][[1;5:21]]); f6(Q) = (b1=f64(Q.b1),eta=f64(Q.eta),t=f64(Q.t),tr=f64(Q.tr),rho=f64(Q.rho))
function goodfrom(w0); s0 = min(1e-5,sep(alln(lv(w0)))/10); l0 = min(2e-6,lsep(w0)/10); w->(d = ln(w); d[1]>0 && lsep(w)>l0 && maximum(abs,f64(w))<60 && (q = trycatch(()->lv(w)); q!==nothing && sep(alln(q))>s0 && maximum(abs,f64([q.b1;q.eta]))<1e9)); end
wh(Q) = norm(precond5(f6(Q))*f64(raw5(Q)))
function rk34!(x); x[44:45] = DD.((.02 .+.6rand(rng,2)).*rand(rng,[-1,1],2)); x; end
"features for natmet: logarithms of the weights, of the distances of neighboring live nodes and of the left nodes"
function phi(w); Q = lv(w); x = [Q.cl;Q.y]; p = sortperm(vals64(x)); n = leftz(w)[2][[1;5:21]]; q = sortperm(vals64(n)); la(a) = log(abs(a)+1e-300); [.3*la.([Q.b1;Q.eta]);[.3*la(x[p[i+1]]-x[p[i]]) for i in 1:length(x)-1];[.3*la(n[q[i+1]]-n[q[i]]) for i in 1:length(n)-1]]; end
vals64(x) = map(a->Float64(ForwardDiff.value(a)),x)
"size of weights, closeness of nodes, size of t: small is good"
function merit(w); Q = lv(w); e = abs.(f64([Q.b1;Q.eta])); T = abs.(f64(Q.tr./Q.eta))/maximum(abs,f64(Q.t)); s = alln(Q); .1*sum(log(1+(1e-3/x)^2) for x in e)+.4*log(1+maximum(e))+.5*log(1+(.01/sep(s))^2)+.5*log(1+(.003/lsep(w))^2)+.2*log(1+maximum(T))+.2*sum(max(0,abs(y-.5)-.8)^2 for y in s)+.02*sum(max.(0,abs.(f64(w)).-2).^2); end
"walk that lowers the merit function"
function better(z, sec); t = time(); trycatch(()->setz!(z)); m = merit(z); m0 = m; st = .03; n = 0; k = 0; while time()-t<sec; n += 1; G = pinvF(Fz,f64(z),RZ); d = G.N*(st*randn(rng,NP)); ok = false; for e in (1,-1); a = trycatch(()->projD(Fz,z+DD.(e*d),RZ,G)); (a!==nothing && a[2] && ln(a[1])[1]>0) || continue; m2 = trycatch(()->merit(a[1])); (m2!==nothing && isfinite(m2) && m2<m+.02) || continue; z = a[1]; m = m2; ok = true; k += 1; k%5==0 && setz!(z); break; end; st = ok ? min(1.5st,.3) : max(.7st,1e-4); end; z,m0,m,n,k; end
"reads joint zeros, projects them in double-double arithmetic, lowers the merit function for sec seconds each, keeps the better ones"
function prepare(files, sec, tend); W = [zofw(rdd.(split(l))) for f in files if isfile(f) for l in eachline(f)]; Z = []; ME = Float64[]; for w in shuffle(rng,W); trycatch(()->setz!(w)); a = trycatch(()->projD(Fz,w,RZ,pinvF(Fz,f64(w),RZ))); (a!==nothing && a[2]) || continue; b = trycatch(()->better(a[1],sec)); b===nothing && continue; push!(Z,b[1]); push!(ME,b[3]); time()>tend && break; end; println("joint zeros ",length(W)," merit ",round.(ME,digits=1)); flush(stdout); Z[ME.<minimum(ME;init=1e9)+15]; end
"basis N of the tangent space of Fz = 0, orthonormal in the norm |c|^2+|d phi|^2"
function tangM(z); N,G = tangDD(Fz,z,RZ); Nf = f64(N); zf = f64(z); E = ForwardDiff.jacobian(c->phi(zf+Nf*c),zeros(NP)); all(isfinite,E) || return nothing; N*DD.(inv(cholesky(Symmetric(E'*E+I)).U)),G; end
"""four of the five equations are kept, the fifth is followed until it changes its sign.  C (5 x 5): combinations of the sums, fixed for the run (left singular vectors of the scaled derivative at the start: the last row has the smallest derivative).
First Newton's method for the first four; then steps of length st along the gradient of the fifth inside their zero set; after a change of sign Newton's method for all five"""
function natwalk(z, g; good=z->true, tmax=100., st=.2, maxs=300, pr=false)
    t0 = time(); setz!(z); T = tangM(z); T===nothing && return z,Inf,"start"; N,G = T; D = f64(ddir(g,z,N)); all(isfinite,D) || return z,Inf,"start"; sc = [1/norm(D[i,:]) for i in 1:5]; U = svd(sc.*D).U; C = DD.(U'*Diagonal(sc)); g4(w) = C[1:4,:]*g(w); r = natmet(Fz,g4,phi,z,RZ;hook=setz!,good=good,tmax=tmax/3,maxit=40,tol=1e-11); r[2]<1e-11 || return z,r[2],"four equations"
    z = r[1]; h(w) = Float64((C[5:5,:]*g(w))[1]); v = h(z); v0 = v; k = 0; pr && (println("   four equations solved, fifth ",v); flush(stdout)); sgn = -sign(v)
    for s in 1:maxs
        time()-t0<tmax || return z,abs(v/v0),"time, steps $k"; setz!(z); T = tangM(z); T===nothing && return z,Inf,"tangent"; N,G = T; D = C*ddir(g,z,N); D4 = f64(D[1:4,:]); S = svd(Diagonal([1/norm(D4[i,:]) for i in 1:4])*D4;full=true); K = S.V[:,5:NP]; e = K'*f64(D[5,:]); ne = norm(e); s4,P = pin(D[1:4,:],[1/norm(D4[i,:]) for i in 1:4]); done = false
        while st>2e-4
            x,ok,G2 = projD(Fz,z+N*DD.(K*(sgn*st/ne*e)),RZ,G); nc = Inf; ok2 = false; if ok; for it in 1:8; q = tryD(()->g4(x)); (q===nothing || !all(isfinite,f64(q))) && break; c = P(q); n = Float64(norm(c)); if n<1e-10; ok2 = true; break; end; (n<st/2 && n<.7nc) || break; nc = n; x,ok,G2 = projD(Fz,x+N*c,RZ,G); ok || break; end; end
            if ok2 && good(x); v2 = h(x); if isfinite(v2); done = true; if v2*v<0; pr && println("   change of sign after $k steps: ",v," ",v2," step ",st); y = abs(v2)<abs(v) ? x : z; r = natmet(Fz,g,phi,y,RZ;hook=setz!,good=good,tmax=60.,maxit=60); r[2]<1e-12 && return r[1],r[2],"sign, steps $k"; st<2e-3 && return z,abs(v/v0),"sign, no convergence"; st /= 4; break; end; abs(v2)<abs(v) || (st /= 3; done = false; st<2e-4 && break; continue); z = x; v = v2; G = G2; k += 1; st = min(1.4st,.6); break; end; end
            st /= 2.5
        end
        pr && s%10==0 && (@printf("   step %d fifth %.3e st %.1e |gradient| %.1e relative %.1e\n",s,v,st,ne,abs(v)/ne); flush(stdout)); done || return z,abs(v)/ne,"stopped, steps $k"
    end
    z,abs(v/v0),"steps $k"
end
