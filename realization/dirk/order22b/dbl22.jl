# dbl22.jl : the tree equations of order 22 with 47 stages in double precision (faster than tree22.jl): projection, tangent space with the metric of natN22.jl, Newton correction c, damped Newton's method with a record of the reason why steps are rejected.  Needs the global random generator rng
@isdefined(natwalk) || include("tree22.jl")
"projection onto Fz = 0 (double precision); steps must contract; returns nothing if it fails"
function pr64(z, G; tol=1e-10, smax=.4)
    no = Inf; for it in 1:12; r = Fz(z); all(isfinite,r) || return nothing; d = app(G,r); n = norm(d); (isfinite(n) && n<smax) || return nothing; if n>.3no; G = pinvF(Fz,z,RZ); d = app(G,r); n = norm(d); n<no || return (no<1e-7 ? z : nothing); end; z = z-d; n<tol && return z; no = n; end; nothing
end
pr64t(z, G; a...) = trycatch(()->pr64(z,G;a...))
"features: logarithms of weights, node distances (factor LPH)"
const LPH = Ref(.3)
"""second set of features (METRIC = 2, default): .3*log of the size of x_i at the 26 right stages (norm with the matrix K = sum |b| x x' at the point KR was set), and of the node distances.  A weight b_i may pass through 0 with x_i, t_i finite (a change of k3', k4' does this); the logarithms of the weights in phi forbid it without need.  Singular points are those with x_i infinite, and coinciding nodes"""
const KR = Ref(zeros(5,5)); const MET = Ref(parse(Int,get(ENV,"METRIC","2")))
xr(Q) = -(Q.rho[:,2:6]./Q.eta)'
function setK!(z); Q = lv(z); X = hcat(Matrix(1.0I,5,5),xr(Q)); b = abs.([Q.b1[2:6];Q.eta]); K = X*(b.*X'); d = 1 ./sqrt.([K[i,i] for i in 1:5]); F = eigen(Symmetric(d.*K.*d')); KR[] = Diagonal(1 ./sqrt.(max.(F.values,1e-14*F.values[5])))*F.vectors'*Diagonal(d); nothing; end
function phi2(w); Q = lv(w); x = [Q.cl;Q.y]; p = sortperm(vals64(x)); n = leftz(w)[2][[1;5:21]]; q = sortperm(vals64(n)); la(a) = log(abs(a)+1e-300); Y = KR[]*xr(Q); [[.15*log(sum(abs2,Y[:,i])) for i in 1:26];[.3*la(x[p[i+1]]-x[p[i]]) for i in 1:length(x)-1];[.3*la(n[q[i+1]]-n[q[i]]) for i in 1:length(n)-1]]; end
phm(w) = MET[]==2 ? phi2(w) : phi(w)
"N: basis of the tangent space, orthonormal in the metric; D: derivative of the sums; c: Newton correction; s: singular values of the scaled derivative"
function newt64(z, g=w->raw5(lv(w)))
    G = pinvF(Fz,z,RZ); MET[]==2 && setK!(z); E = ForwardDiff.jacobian(c->phm(z+G.N*c),zeros(NP)); all(isfinite,E) || return nothing; E *= LPH[]/.3; N = G.N/cholesky(Symmetric(E'*E+I)).U; D = ForwardDiff.jacobian(c->g(z+N*c),zeros(NP)); all(isfinite,D) || return nothing; sc = [1/norm(D[i,:]) for i in 1:5]; S = svd(sc.*D); P = v->-(S.V*((S.U'*(sc.*v))./S.S)); v = g(z); c = P(v); (G=G,N=N,D=D,c=c,n=norm(c),P=P,v=v,S=S,s=S.S)
end
"step d from z inside Fz = 0: directly, or (if the projection fails or moves the point by more than .25|d|) in several steps with renewed tangent spaces"
function mv64(z, d, G; hmin=.02)
    try1(z,e,G) = (a = pr64t(z+e,G;smax=.5*norm(e)+1e-12); a!==nothing && norm(a-z-e)<.25norm(e) ? a : nothing); a = try1(z,d,G); a===nothing || return a; t = 0.; h = .3; n = 0
    while t<1; n += 1; n>60 && return nothing; h = min(h,1-t); e = G.N*(G.N'*d); a = try1(z,h*e,G); if a===nothing; h /= 2.5; h<hmin && return nothing; continue; end; z = a; t += h; h *= 1.6; t<1-1e-12 && (G = pinvF(Fz,z,RZ)); end; z
end
mv64t(z, d, G) = trycatch(()->mv64(z,d,G))
"damped Newton's method; why: numbers of rejected steps (step inside Fz = 0, good, correction); stop(z,n): further reason to stop"
function nat64(z, g=w->raw5(lv(w)); good=w->true, maxit=80, smax=.7, tol=1e-7, pr=false, tmax=60., lmin=1e-3, nmax=40.)
    t0 = time(); la = 1.; why = [0,0,0]; h = Float64[]; T = nothing
    for it in 1:maxit
        setz!(z); T = newt64(z,g); T===nothing && return z,Inf,it,why; nc = T.n; push!(h,nc); pr && (@printf("  it %d |c| %.3e la %.1e sv %s why %s\n",it,nc,la,string(round.(T.s,sigdigits=2)),string(why)); flush(stdout)); (nc<tol || !isfinite(nc) || time()-t0>tmax || nc>nmax) && return z,nc,it,why; length(h)>25 && nc>.9h[end-25] && return z,nc,it,why; la = min(1.,2la,smax/nc); st = false
        while la>lmin*min(1,smax/nc); a = mv64t(z,T.N*(la*T.c),T.G); if a===nothing; why[1] += 1; elseif trycatch(()->good(a))!==true; why[2] += 1; else; v2 = trycatch(()->g(a)); if v2!==nothing && all(isfinite,v2); c2 = T.P(v2); n2 = norm(c2); if n2<(1-la/4)*nc; d = norm(c2+(la-1)*T.c); z = a; st = true; la = min(1.,la*clamp(nc*la/(2d+1e-300),.5,4.)); break; end; end; why[3] += 1; end; la /= 2.5; end
        st || return z,nc,it,why
    end
    z,T.n,maxit,why
end
"joint zeros from files, projected in double-double arithmetic, as double precision numbers"
function load64(files); Z = Vector{Float64}[]; for f in files, l in eachline(f); w = zofw(rdd.(split(l))); trycatch(()->setz!(w)); a = trycatch(()->projD(Fz,w,RZ,pinvF(Fz,f64(w),RZ))); (a!==nothing && a[2]) && push!(Z,f64(a[1])); end; Z; end
"vectors v_i = b_i t_i x_i (5 x 32) at the live stages; (T): their sum is 0"
vecs(Q) = hcat(Matrix(Diagonal(Q.b1[2:6].*Q.t[2:6])),(-Q.rho[:,2:6].*(Q.tr./Q.eta))')
"smallest |de| with sum exp(de_i) v_i = 0: how much the weights would have to change (logarithms) if every weight were free.  Invariant under linear combinations of the five equations.  Returns |w de|, w de, de; Inf if no positive combination of the v_i is found.  Weights w_i >= 1 (wts): a change of a large weight b_i by a given factor counts more; otherwise D is small at all points with large weights of opposite signs"
function dlog(V, w=ones(size(V,2)); it=60, lim=30.)
    n = size(V,2); de = zeros(n); for k in 1:it; A = V.*(exp.(de)./w)'; sc = [1/(norm(A[i,:])+1e-300) for i in 1:5]; A = sc.*A; F = qr(A'); r = A*(w.*de)-sc.*sum(V.*exp.(de'),dims=2)[:]; R = F.R; any(i->abs(R[i,i])<1e-13,1:5) && return Inf,de,de; d2 = (Matrix(F.Q)[:,1:5]*(R'\r))./w; s = d2-de; m = maximum(abs,s); de += min(1.,1.5/m)*s; maximum(abs,de)<lim || return Inf,de,de; m<1e-9 && return norm(w.*de),w.*de,de; end; Inf,de,de
end
const B1 = Ref(20.); wts(Q) = max.(1.,abs.([Q.b1[2:6];Q.eta])/B1[])
"random k3', k4', wide distribution"
rkw!(z) = (z[44:45] = [.25*tan(1.5*(2rand(rng)-1)) for _ in 1:2]; z)
"""penalty as a vector, from the features phi: weights above B0, distances of live nodes below S0, of left nodes below S1 (logarithms, factor WP); positions of active entries"""
const B0 = Ref(50.); const S0 = Ref(.004); const S1 = Ref(.002); const WP = Ref(1.); const WD = Ref(1.)          # WD = 0: only the penalty
function penv(f); n = length(f); m = NPH; f = [WP[]/.3*f[1:m];f[m+1:end]]; lb = WP[]*log(B0[]); l0 = WP[]*log(S0[]); l1 = WP[]*log(S1[]); p = zeros(n); s = zeros(n); for i in eachindex(f); if i>m; e = abs(f[i]-.5)-1; e>0 && (p[i] = 3e; s[i] = 3sign(f[i]-.5)); continue; end; e = i<=32 ? f[i]-lb : (i<=63 ? l0-f[i] : l1-f[i]); if e>0; p[i] = e; s[i] = (i<=32 ? 1. : -1.)*WP[]/.3; end; end; p,s; end
const NPH = 32+31+17          # number of features in phi; phx: also the nodes (penalty outside [-.5,1.5])
function phx(w); Q = lv(w); n = leftz(w)[2][[1;5:21]]; [phi(w);Q.y;n]; end
"""descent for D = dlog (least squares in de, Levenberg-Marquardt): the equations sum exp(de_i) v_i(z) = 0 always hold, and |de|^2+|p|^2 is made small (p: penalty penv; without it D tends to 0 at points with large weights of opposite signs, which are not near solutions).  Step: smallest |de'|^2+|p+Pc|^2+mu|c|^2 with A de'+B c = A de, A = v_i exp(de_i), B = derivative of the sum.  Returns z, D, |p|, iterations, reasons for rejected steps"""
function desD(z; good=w->true, maxit=80, smax=.7, tol=.02, tmax=20., pr=false)
    t0 = time(); mu = .01; h = Float64[]; Q = lv(z); V = vecs(Q); ww = wts(Q); D,de,dl = dlog(V,ww); why = [0,0,0]; (WD[]==0 || isfinite(D)) || return z,D,Inf,0,why; en(D,p) = sqrt((WD[]==0 ? 0. : WD[]*D)^2+sum(abs2,p)); p,sp = penv(phx(z)); E = en(D,p)
    for it in 1:maxit
        push!(h,E); ((WD[]>0 && D<tol) || E<1e-3 || time()-t0>tmax || (it>8 && E>.99h[end-8])) && return z,D,norm(p),it,why; setz!(z); G = pinvF(Fz,z,RZ); F = ForwardDiff.jacobian(c->phx(z+G.N*c),zeros(NP)); all(isfinite,F) || return z,D,norm(p),it,why; U = cholesky(Symmetric(F[1:NPH,:]'*F[1:NPH,:]+I)).U; N = G.N/U; P = (sp.*F)/U; if WD[]==0; B = zeros(1,NP); r = zeros(1); A = B; else; ed = exp.(dl); J = ForwardDiff.jacobian(c->vec(vecs(lv(z+N*c))),zeros(NP)); all(isfinite,J) || return z,D,norm(p),it,why; A = V.*(ed./ww)'; B = reduce(hcat,[reshape(J[:,k],5,:)*ed for k in 1:NP]); sc = [1/norm(A[i,:]) for i in 1:5]; A = sc.*A; B = sc.*B; R = qr(A').R; B = WD[]*(R'\B); r = WD[]*(R'\(A*de)); end; st = false
        pr && (@printf("  it %d D %.4f |p| %.2f mu %.1e why %s\n",it,D,norm(p),mu,string(why)); flush(stdout))
        for _ in 1:10
            c = vcat(B,P,sqrt(mu)*I(NP))\vcat(r,-p,zeros(NP)); nc = norm(c); nc>smax && (c *= smax/nc); a = mv64t(z,N*c,G)
            if a===nothing; why[1] += 1; elseif trycatch(()->good(a))!==true; why[2] += 1; else; Q = lv(a); V2 = vecs(Q); if all(isfinite,V2); w2 = wts(Q); D2,de2,dl2 = dlog(V2,w2); p2,sp2 = penv(phx(a)); E2 = en(D2,p2); if E2<E*(1-1e-4); z = a; V = V2; D = D2; de = de2; dl = dl2; ww = w2; p = p2; sp = sp2; E = E2; st = true; mu = max(mu/4,1e-9); break; end; end; why[3] += 1; end
            mu *= 6; nc>smax && (smax = max(smax/1.7,.02))
        end
        st || return z,D,norm(p),it,why; smax = min(smax*1.3,1.)
    end
    z,D,norm(p),maxit,why
end
metN(z, G) = (E = ForwardDiff.jacobian(c->phi(z+G.N*c),zeros(NP)); all(isfinite,E) ? G.N/cholesky(Symmetric(E'*E+I)).U : nothing)
dis(z) = (Q = lv(z); V = vecs(Q); all(isfinite,V) ? dlog(V,wts(Q))[1] : Inf)
"step inside Fz = 0 in double-double arithmetic: path in double precision (mv64), then the projection projD"
function mvD(z, d, G); r = trycatch(()->projD(Fz,z+d,RZ,G;smax=.25*norm(f64(d))+1e-20)); r!==nothing && r[2] && norm(f64(r[1]-z-d))<.25*norm(f64(d)) && return r[1]; WHY[1] += 1; a = mv64t(f64(z),f64(d),G); a===nothing && (WHY[2] += 1; return nothing); G2 = trycatch(()->pinvF(Fz,a,RZ)); G2===nothing && return nothing; r = trycatch(()->projD(Fz,DD.(a),RZ,G2)); (r!==nothing && r[2] && norm(f64(r[1])-a)<.2*norm(f64(d))+1e-5) ? r[1] : (WHY[3] += 1; nothing); end
const WHY = [0,0,0,0,0]          # rejected steps in natDD: direct projection, path in double precision, projection after the path, good, correction
"nat64 in double-double arithmetic (after natmet in natN22.jl, with the features phm and the steps mvD)"
function natDD(z, g=w->raw5(lv(w)); good=w->true, maxit=60, smax=.7, tol=1e-13, pr=false, tmax=60., lmin=1e-4, nmax=40.)
    t0 = time(); setz!(z); z,ok,G = projD(Fz,z,RZ,pinvF(Fz,f64(z),RZ)); ok || return z,Inf,0,Float64[]; v = g(z); la = 1.; ss = Float64[]; nc = Inf; h = Float64[]
    for it in 1:maxit
        setz!(z); N,G = tangDD(Fz,z,RZ); Nf = f64(N); zf = f64(z); MET[]==2 && setK!(zf); E = ForwardDiff.jacobian(c->phm(zf+Nf*c),zeros(NP)); all(isfinite,E) || return z,Inf,it,ss; N = N*DD.(inv(cholesky(Symmetric(E'*E+I)).U)); D = ddir(g,z,N); all(isfinite,f64(D)) || return z,Inf,it,ss
        sc = [1/sqrt(sum(abs2,D[i,:])) for i in axes(D,1)]; ss,P = pin(D,sc); c = P(v); nc = Float64(norm(c)); push!(h,nc); pr && (@printf("    dd it %d |c| %.2e la %.1e sv %s\n",it,nc,la,string(round.(ss,sigdigits=2))); flush(stdout)); (nc<tol || !isfinite(nc) || nc>nmax || time()-t0>tmax) && return z,nc,it,ss; length(h)>20 && nc>.9h[end-20] && return z,nc,it,ss; la = min(1.,2la,smax/nc); st = false
        while la*nc>1e-16 && la>lmin*min(1,smax/nc); z2 = mvD(z,N*(DD(la)*c),G); gz = z2!==nothing && trycatch(()->good(z2))===true; z2!==nothing && !gz && (WHY[4] += 1); if gz; v2 = tryD(()->g(z2)); if v2!==nothing && all(isfinite,f64(v2)); c2 = Float64(norm(P(v2)+DD(la-1)*c)); n2 = Float64(norm(P(v2))); if n2<(1-la/4)*nc; z = z2; v = v2; st = true; la = min(1.,la*clamp(nc*la/(2c2+1e-300),.5,4.)); break; end; end; WHY[5] += 1; end; la /= 2.5; end
        st || return z,nc,it,ss
    end
    z,nc,maxit,ss
end
