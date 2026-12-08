# Live system (20,39): q (28) = z (12, patY.jl) | w (14, stages 1'..15') | k3', k4' (they enter only the tree equations).  Rank 21, so 7 parameters by count.  Tree equations as in fullS.jl (order 18), one coordinate more.
@isdefined(H39) || include("match39.jl")
const ORDR39 = [99;2;3;4;5;5;6;6;7;7;8;8;8;9;9;9;fill(10,6)]; const RK39 = 21
function f39(q); D = resY(q[1:12];full=true); N = sg(8).*D.n; E,V = V815(q[13:26]); [D.res;E;vec(N-V*(V'*N))]; end
"functionals, nodes (variable s), diagonal entries of 1'..16', l_1..l_6"
function right39(q::AbstractVector{S}) where S
    z = q[1:12]; w = q[13:26]; o = zero(S); D = resY(z;full=true); W = D.W; X = D.X; V = V815(w)[2]; k16,x16,_,_ = stage16(sg(8).*D.n,V); R = right17([w;k16;x16;o;o;o];up=16,k3=q[27],k4=q[28]); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1)
    p6 = tophi(polyN(z[1:4])); Y = orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF,unit(cut(W.p4,9)),unit(cut(W.p5,9)))); c = compl(Y)[:,1]; k6 = dot(c,fit(Jv(p6),9))/dot(c,fit(p6,9)); l = [z[10]*W.F-X.u,W.F,W.p,W.p4,W.p5,p6]
    (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;[sg(10).*fit(unit(f),10) for f in l]], x=S[R.x;e1;e2;w[12];w[13];w[14];x16;1-z[11];1-X.y2;1-z[12];1-z[5];1-z[6];1-z[7]], k=S[R.k;o;o;w[11];o;o;k16;o;X.k2;o;D.A.k4;D.A.k5;k6], ord=ORDR39, D=D)
end
"as live in fullS.jl: b, eta, rho, t on the live stages; left live nodes 0, x1..x4"
function live39(q::AbstractVector{S}) where S
    Z = right39(q); T,Jm,I0,I1,_ = tab(basetype(S)); m = 4; cl = [zero(S);q[1:4]]; n = 22; F = Z.D.W.F; t = [dot(evp(x,9),F) for x in cl]; t /= sqrt(sum(abs2,t)); o = zero(S)
    R,A2,er2 = tableauR(Z.nu,ORDR39,Z.x,Z.k,n); tp = 14:22; Nm = Matrix(hc([Z.nu[s][1:9] for s in tp])'); f = lsq(Nm,R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(9).*fi; W = T[1:10,1:9]'*[G;o]-y[i]*G+f1[i]*(T[1:10,1:9]'*I0[1:10]-y[i]*I0[1:9]); m0 = dot(fi,I0[1:9])+f1[i]; m1 = dot(fi,I1[1:9])+f1[i]/2; tot = o
        for a in 1:m; g = dot(W[1:m],Lg[a]); tot += g; rho[i,a+1] = g/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = o; for a in 1:m; g = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += g; b1[a+1] += g; end; b1[1] += dot(u0,I0[1:9])+c0-tot
    (Z=Z, t=t, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), y=y, err=er2)
end
"consistency: sum b c^j = 1/(j+1), j <= 19; sum b c^j t = 0, j <= 10"
consist39(Q) = ([sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:19], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:10])
