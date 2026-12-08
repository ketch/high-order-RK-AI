# full47.jl : live system of order 22 with 47 stages (after ../order20/full39.jl, one coordinate and one node x more) and the joint system with the left end S'' (left43.jl).
# q (37) = u (13, nod22.jl) | v (22, right22.jl) | k3', k4' (they enter only the five tree equations)
@isdefined(FJ43) || include("joint43.jl"); @isdefined(right20) || include("right22.jl"); @isdefined(resL) || include("left43r.jl")
const ORDR47 = [99;2;3;4;5;5;6;6;7;7;8;8;8;9;9;9;fill(10,4);fill(11,6)]; const R22 = 26
"functionals, nodes (variable s), diagonal entries of 1'..20', l_1..l_6"
function right47(q::AbstractVector{S}) where S
    u = q[1:13]; v = q[14:35]; o = zero(S); W = words22(u[1:8]); X = M3of(W,u[9:13]...); Z = right20(v;k3=q[36],k4=q[37]); R = Z.R; M4 = orth(hc([sg(10).*n for n in Z.N10])); g = M4*compl(M4'*orth(X.M))[:,1]; A = flag22(W,g); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1)
    p6 = tophi(polyN(u[1:5])); Y = orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF,g,unit(cut(W.p4,10)),unit(cut(W.p5,10)))); c = compl(Y)[:,1]; k6 = dot(c,fit(Jv(p6),10))/dot(c,fit(p6,10)); l = [u[11]*W.F-X.u,W.F,W.p,W.p4,W.p5,p6]
    (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;Z.N10;[sg(11).*fit(unit(f),11) for f in l]], x=S[R.x;e1;e2;v[12];v[13];v[14];v[16];v[17];v[18];v[20];v[22];1-u[12];1-X.y2;1-u[13];1-u[6];1-u[7];1-u[8]], k=S[R.k;o;o;v[11];o;o;v[15];o;o;v[19];v[21];o;X.k2;o;A.k4;A.k5;k6], ord=ORDR47, F=W.F)
end
"b, eta, rho, t on the live stages; left live nodes 0, x1..x5"
function live47(q::AbstractVector{S}) where S
    Z = right47(q); T,Jm,I0,I1,_ = tab(basetype(S)); m = 5; D = 10; cl = [zero(S);q[1:5]]; n = 26; t = [dot(evp(x,D),Z.F) for x in cl]; t /= sqrt(sum(abs2,t)); o = zero(S)
    R,A2,er2 = tableauR(Z.nu,ORDR47,Z.x,Z.k,n); tp = 17:26; Nm = Matrix(hc([Z.nu[s][1:D] for s in tp])'); f = lsq(Nm,R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(D).*fi; W = T[1:D+1,1:D]'*[G;o]-y[i]*G+f1[i]*(T[1:D+1,1:D]'*I0[1:D+1]-y[i]*I0[1:D]); m0 = dot(fi,I0[1:D])+f1[i]; m1 = dot(fi,I1[1:D])+f1[i]/2; tot = o
        for a in 1:m; g = dot(W[1:m],Lg[a]); tot += g; rho[i,a+1] = g/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = o; for a in 1:m; g = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += g; b1[a+1] += g; end; b1[1] += dot(u0,I0[1:D])+c0-tot
    (Z=Z, t=t, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), y=y, err=er2)
end
"consistency: sum b c^j = 1/(j+1), j <= 21; sum b c^j t = 0, j <= 11"
consist47(Q) = ([sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-one(Q.eta[1])/(j+1) for j in 0:21], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:11])
"the five tree equations sum b t x = 0, x in F_11"
raw5(Q) = [Q.b1[a]*Q.t[a]-sum(Q.rho[:,a].*Q.tr./Q.eta) for a in 2:6]
"joint system: w (53) = q (37) | l (16, joint43.jl); rank 26+17 = 43, 10 parameters by count"
FJ47(w) = [F22(w[1:35]);res43(hof43(dof(w[1:13]),w[38:53]))]
const RJ47 = 43
leftn47(w) = nodes43(hof43(dof(w[1:13]),w[38:53]))
"matrix that makes the five sums orthonormal with weight |b t| (precond of fullS.jl for five live stages)"
function precond5(Q)
    b = [Q.b1;Q.eta]; t = [Q.t;Q.tr./Q.eta]; X = hcat([[[i==a ? 1. : 0. for i in 1:6];-Q.rho[:,a]./Q.eta] for a in 2:6]...); s = sqrt.(abs.(b.*t)); Y = s.*X; nr = [norm(Y[:,k]) for k in 1:5]; F = svd(Y./nr'); (F.Vt./F.S)./nr'/norm(s)
end
