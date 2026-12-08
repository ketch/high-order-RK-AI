# Order 21 with 43 stages, type S'' (NOTES.md): node system (patY.jl with five nodes x_i), visible system (visY.jl), live system with a real right end (full39.jl).
# z (13) = x1..x5 | y4, y5, y6 | w1, w2, f, y1, y3.   p = t prod(t-x_i) (t-y4)(t-y5)(t-y6) (degree 9), F = Jp (degree 10), U(9) = <p>, L = U(10) = t prod(t-x_i) P_4 + <F>.
# The functionals of 14', 15', 16' are known on tP_8 only, so conditions "modulo M" are taken in nine coordinates; products are cut after the multiplication.
@isdefined(visY) || include("visY.jl"); @isdefined(f39) || include("full39.jl")
"words of p divided by |F|; pf, tpf, Ff: all coordinates"
function words43(u::AbstractVector{S}) where S
    g = polyN([u[1:5];u[8]]); p5 = tophi(g); g = mulp(g,[-u[7],one(S)]); p4 = tophi(g); g = mulp(g,[-u[6],one(S)]); p = tophi(g); F = Jv(p); n = sqrt(sum(abs2,F)); p = p/n; F = F/n; tp = Tv(p)
    (p=p[1:9], tp=tp[1:9], ttp=Tv(tp)[1:9], F=F[1:9], tF=Tv(F)[1:9], JF=Jv(F)[1:9], p4=p4/n, p5=p5/n, pf=p, tpf=tp, Ff=F)
end
function resZ(z::AbstractVector{S}; full=false) where S
    W = words43(z[1:8]); A = flagY(W); B = rankY(W,z[9:13]); r = S[A.res;B.res]; full ? (res=r, W=W, A=A, B=B, n=B.n, X=B.X) : r
end
nodesZ(z) = [0;1;z[1:8];z[12];z[13]+(1+z[11])*(z[9]+z[11]*z[10]);z[13]]
"a (9) = u (8) | y3: five equations (see rY5)"
function rZ5(a::AbstractVector{S}) where S
    W = words43(a[1:8]); p = W.pf; y = a[9]; v = W.tpf-y*[p;zero(S)]; tv = Tv(v); F = W.Ff; tF = Tv(F); JF = Jv(F); A = hc([unit(x[1:8]) for x in (F,tF,JF,v,tv,Tv(tF),Tv(JF),Tv(tv),Jv(JF))]); n = compl(A[:,1:7])[:,1]; S[flagY(W).res;dot(n,A[:,8]);dot(n,A[:,9])]
end
"y (19) = z (13) | c (6): V3 = V2 + <compl(V2) c>; rank 14, five parameters by count"
function vis43(y::AbstractVector{S}; full=false) where S
    D = resZ(y[1:13];full=true); N = sg(8).*D.n; c = y[14:19]; g = compl(N)*c; V = hcat(N,unit(g)); K = critV(V); r = S[D.res;K.res;sum(abs2,c)-1;e16(N,V)]; full ? (res=r, D=D, N=N, V=V, K=K) : r
end
"q (29) = z (13) | w (14: 1'..15') | k3', k4'; rank 21"
function f43(q); D = resZ(q[1:13];full=true); N = sg(8).*D.n; E,V = V815(q[14:27]); [D.res;E;vec(N-V*(V'*N))]; end
const RK43 = 21
"functionals, nodes (variable s), diagonal entries of 1'..16', l_1..l_6"
function right43(q::AbstractVector{S}) where S
    z = q[1:13]; w = q[14:27]; o = zero(S); D = resZ(z;full=true); W = D.W; X = D.X; V = V815(w)[2]; k16,x16,_,_ = stage16(sg(8).*D.n,V); R = right17([w;k16;x16;o;o;o];up=16,k3=q[28],k4=q[29]); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1)
    p6 = tophi(polyN(z[1:5])); Y = orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF,unit(cut(W.p4,9)),unit(cut(W.p5,9)))); c = compl(Y)[:,1]; k6 = dot(c,fit(Jv(p6),9))/dot(c,fit(p6,9)); u = W.tpf-z[13]*[W.pf;o]; l = [z[11]*W.Ff-u,W.Ff,W.pf,W.p4,W.p5,p6]
    (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;[sg(10).*fit(unit(f),10) for f in l]], x=S[R.x;e1;e2;w[12];w[13];w[14];x16;1-z[12];1-X.y2;1-z[13];1-z[6];1-z[7];1-z[8]], k=S[R.k;o;o;w[11];o;o;k16;o;X.k2;o;D.A.k4;D.A.k5;k6], ord=ORDR39, D=D)
end
"b, eta, rho, t on the live stages; left live nodes 0, x1..x5"
function live43(q::AbstractVector{S}) where S
    Z = right43(q); T,Jm,I0,I1,_ = tab(basetype(S)); m = 5; cl = [zero(S);q[1:5]]; n = 22; F = Z.D.W.Ff; t = [dot(evp(x,10),F) for x in cl]; t /= sqrt(sum(abs2,t)); o = zero(S)
    R,A2,er2 = tableauR(Z.nu,ORDR39,Z.x,Z.k,n); tp = 14:22; Nm = Matrix(hc([Z.nu[s][1:9] for s in tp])'); f = lsq(Nm,R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(9).*fi; W = T[1:10,1:9]'*[G;o]-y[i]*G+f1[i]*(T[1:10,1:9]'*I0[1:10]-y[i]*I0[1:9]); m0 = dot(fi,I0[1:9])+f1[i]; m1 = dot(fi,I1[1:9])+f1[i]/2; tot = o
        for a in 1:m; g = dot(W[1:m],Lg[a]); tot += g; rho[i,a+1] = g/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = o; for a in 1:m; g = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += g; b1[a+1] += g; end; b1[1] += dot(u0,I0[1:9])+c0-tot
    (Z=Z, t=t, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), y=y, err=er2)
end
"consistency: sum b c^j = 1/(j+1), j <= 20; sum b c^j t = 0, j <= 10"
consist43(Q) = ([sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:20], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:10])
"the tree equation: sum b t^2 divided by sum |b| t^2"
tree43(Q) = (a = [Q.b1.*Q.t.^2;Q.tr.^2 ./Q.eta]; sum(a)/sum(abs,a))
