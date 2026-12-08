# Live system for (18,32), type S, pattern X (NOTES.md, Sections 3 to 5).
# z (23): v (11, see patX.jl) | xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10 (ten stages of the right end, variable s = 1-t)
@isdefined(datX) || include("patX.jl"); @isdefined(tableau) || include("lrec.jl")
const NZ = 23; const RK = 16; const ORDR = [99,2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9,9]
"stages 11', 12' from U(6) of the ten stages (copy of right12U in ../order17/fullE.jl)"
function right12U(U6::AbstractMatrix{S}) where S
    U7 = span5(U6); K3 = compl(normcols(JJ(U7))); a = TT(U7)'*K3; b = [U7;zeros(S,1,5)]'*K3; M = lsq(b,a); Mo = tab(basetype(S))[5]; d = unit(K3'*Mo[1,1:8])
    D = compl(reshape(d,3,1)); Q = orth(M*D); P = K3*Q; M2 = Q'*M*Q; (P=P, M2=M2)
end
function linS(z::AbstractVector{S}) where S
    v = z[1:11]; D = datX(v); nu,x,k,E = first8(z[12:20]); gen910!(nu,x,k,E,z[21],z[22],z[23]); R = right12U(ker(nu[7:10],6)); H = compl(D.M); P = sg(8).*R.P
    (res=[resX(v);E;vec(H'*P)], D=D, nu=nu, x=x, k=k, R=R, P=P)
end
fl(z) = linS(z).res
"rows r_s and A from functionals nu, orders ord, nodes x, diagonal k"
function tableauR(nu, ord, x::Vector{S}, k, n) where S
    T, Jm = tab(basetype(S))[1:2]; r = zeros(S,n,n); A = zeros(S,n,n); r[1,1] = 1; t1 = evp(one(S),1)[1]; err = 0.
    for s in 2:n
        j = ord[s]; av = [i for i in 2:s-1 if ord[i] >= j-1]; v = nu[s]
        comb(c1, rhs) = (w = zeros(S,n); w[1] = c1; if !isempty(av); M = hc([nu[i][1:j-1] for i in av]); c = lsqv(M, rhs); err = max(err, Float64(ForwardDiff.value(norm(M*c-rhs)/norm(v)))); for (a,i) in enumerate(av); w += c[a]*r[i,:]; end; end; w)
        mp = comb(-v[1]/t1, -(T[1:j,1:j-1]'*v[1:j]-x[s]*v[1:j-1])); g = comb(v[1]/t1, Jm[1:j,1:j-1]'*v[1:j]-k[s]*v[1:j-1])
        m = zeros(S,n); for l in 1:s-1; m[l] = mp[l]/(x[l]-x[s]); end
        z = sum(m); A[s,:] = (g+A'*m-k[s]*m)/z; A[s,s] = k[s]; r[s,:] = -m; r[s,s] = z
    end
    r, A, err
end
"Lagrange polynomial for node j (zero at the others and at 0), coordinates in tP"
function lagr(c::Vector{S}, j) where S; g = S[1]; for i in 2:length(c); i==j && continue; g = mulp(g,[-c[i],one(S)])/(c[j]-c[i]); end; tophi(g/c[j]); end
function eig2(M, sgn)
    t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); d>0 || throw(DomainError(0,"complex nodes")); l = t+sgn*sqrt(d); a = [M[1,2],l-M[1,1]]; b = [l-M[2,2],M[2,1]]; l, unit(sum(abs2,a)>sum(abs2,b) ? a : b)
end
"functionals, nodes (variable s), diagonal entries of the 18 right stages 1'..18'"
function rightstages(z::AbstractVector{S}) where S
    X = linS(z); D = X.D; o = zero(S); e1,q1 = eig2(X.R.M2,1); e2,q2 = eig2(X.R.M2,-1); n11 = X.R.P*q1; n12 = X.R.P*q2                       # M2 acts on functionals: nu(s v)
    P = X.P; g = unit(D.M*compl(D.M'*P)[:,1]); P7 = P[1:7,:]; R4 = orth([P7 Jmat(S)[1:7,1:8]*P]); g7 = g[1:7]-R4*(R4'*g[1:7]); kg = dot(g7,Jmat(S)[1:7,1:8]*g)/dot(g7,g7); yg = dot(g7,Tmat(S)[1:7,1:8]*g)/dot(g7,g7)
    f = z[9]; W = D.W; l1 = unit(f*W.F-D.X.u); l2 = unit(W.F); l3 = unit(W.p); rs(sn) = begin; a = eig2(D.j,sn); w = a[2]; y = dot(w,D.m*w); (sum(abs2,D.m*w-y*w),a[1],w,y); end; c = rs(1); d = rs(-1); B4 = c[1]<d[1] ? c : d; k4 = B4[2]; y4 = B4[4]; w = B4[3]
    ib = inv2(D.b); l4 = unit(D.R*(ib*w)); l5 = unit(D.R*(ib*[-w[2],w[1]])); k5 = D.j[1,1]+D.j[2,2]-k4; y5 = D.m[1,1]+D.m[2,2]-y4; F9(l) = [sg(8).*l;o]
    (nu=[X.nu; [n11]; [n12]; [sg(8).*g]; [F9(l1)]; [F9(l2)]; [F9(l3)]; [F9(l4)]; [F9(l5)]], x=[X.x;e1;e2;1-yg;1-z[10];1-D.X.y2;1-z[11];1-y4;1-y5], k=[X.k;o;o;kg;o;D.X.k2;o;k4;k5], X=X)
end
"b, eta, rho, t on the live stages (b = 1 on the right half before scaling); left live nodes 0, x1..x4"
function live(z::AbstractVector{S}) where S
    Z = rightstages(z); T, Jm, I0, I1, _ = tab(basetype(S)); m = 4; cl = [zero(S);z[1:4]]; n = 18; F = Z.X.D.W.F; t = [dot(evp(x,8),F) for x in cl]; t /= sqrt(sum(abs2,t))
    R, A2, er2 = tableauR(Z.nu, ORDR, Z.x, Z.k, n); tp = 11:18; Nm = Matrix(hc([Z.nu[s][1:8] for s in tp])'); f = lsq(Nm, R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(8).*fi; W = T[1:9,1:8]'*[G; zero(S)]-y[i]*G; f1[i] != 0 && (W += f1[i]*(T[1:9,1:8]'*I0[1:9]-y[i]*I0[1:8]))
        m0 = dot(fi,I0[1:8])+f1[i]; m1 = dot(fi,I1[1:8])+f1[i]/2; tot = zero(S)
        for a in 1:m; q = dot(W[1:m],Lg[a]); tot += q; rho[i,a+1] = q/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = zero(S); for a in 1:m; q = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += q; b1[a+1] += q; end; b1[1] += dot(u0,I0[1:8])+c0-tot
    (Z=Z, t=t, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), y=y, R=R, A2=A2, f=f, f1=f1, err=er2, nu=Z.nu, xR=Z.x, kR=Z.k)
end
"four tree sums: sum b t x, x = continuation of the unit vector at live stage a"
raw4(z; Q=live(z)) = [Q.b1[a]*Q.t[a]-sum(Q.rho[:,a].*Q.tr./Q.eta) for a in 2:5]
"matrix that makes the sums orthonormal with weight |b t|"
function precond(Q)
    b = [Q.b1;Q.eta]; t = [Q.t;Q.tr./Q.eta]; X = hcat([[[i==a ? 1. : 0. for i in 1:5];-Q.rho[:,a]./Q.eta] for a in 2:5]...); s = sqrt.(abs.(b.*t)); Y = s.*X; nr = [norm(Y[:,k]) for k in 1:4]; F = svd(Y./nr'); (F.Vt./F.S)./nr'/norm(s)
end
"consistency: sum b c^j = 1/(j+1), j <= 17; sum b c^j t = 0, j <= 9"
consist(Q) = ([sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:17], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:9])
allnodes(Q) = [Q.cl; reverse(Q.y)]
