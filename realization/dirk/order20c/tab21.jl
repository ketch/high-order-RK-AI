# tab21.jl : right part (1'..nr', l_1..l_5, left middle stages), weights and tree sums for order 21; nr = 16 (44 stages, live21.jl) or 17 (45 stages, mid45.jl)
@isdefined(left5) || include("live21.jl"); @isdefined(midr) || include("mid45.jl")
ordR(nr) = [99;2;3;4;5;5;6;6;7;7;8;8;8;fill(9,nr-13);fill(10,10)]
"R: right17 data (with k3', k4'), xs, ks: nodes (variable s) and diagonal entries of 13'..nr'; l: functionals of l_1..l_5 with nodes xl, entries kl; u: x_1..x_4, y_1..y_5 (variable t)"
function right21(R, xs, ks, l, xl, kl, u::AbstractVector{S}) where S
    o = zero(S); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1); p = flagL(u)[1:5]; G = hcat(W5of(l),hc(reverse(p))); Jp = lsq(G,hc([Jv(q[1:9])[1:10] for q in p])); Tp = lsq(G,hc([Tv(q[1:9])[1:10] for q in p]))          # columns: J p_k, t p_k (k = 0..4) in the basis l_1..l_5, p_4..p_0
    (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;l;[sg(10).*q for q in reverse(p)]], x=S[R.x;e1;e2;xs;xl;[1-u[10-i] for i in 1:5]], k=S[R.k;o;o;ks;kl;[Jp[10-k,k+1] for k in 4:-1:0]], Jp=Jp, Tp=Tp, l=l, p=p, u=u, ord=ordR(13+length(R.N9)), nr=13+length(R.N9))
end
right44(z::AbstractVector{S}; k34=(S(.1),S(.15))) where S = (w = z[1:16]; o = zero(S); a = z[17:25]; R = right17([w;o;o;o];up=16,k3=k34[1],k4=k34[2]); right21(R,w[[12,13,14,16]],S[w[11],o,o,w[15]],mid5(R,a)[1],a[[1,2,4,6,8]],S[o,o,a[3],a[5],a[7]],z[26:34]))
right45(z::AbstractVector{S}; k34=(S(.1),S(.15))) where S = (w = z[1:19]; o = zero(S); a = z[20:37]; R = right17(w;k3=k34[1],k4=k34[2]); right21(R,w[[12,13,14,16,18]],S[w[11],o,o,w[15],w[17]],midr(R,a),a[[1,3,5,9,14]],S[o;a[[2,4,8,13]]],z[38:46]))
"as tableauR (fullS.jl), but for the last five stages the combinations of the ten middle rows are given (Jp, Tp): they are exact because p_k lies in U(9)"
function tableauM(Z)
    S = eltype(Z.x); nu = Z.nu; x = Z.x; k = Z.k; ord = Z.ord; nr = Z.nr; n = nr+10; T,Jm = tab(basetype(S))[1:2]; r = zeros(S,n,n); A = zeros(S,n,n); r[1,1] = 1; t1 = evp(one(S),1)[1]; err = 0.
    for s in 2:n
        j = ord[s]; av = [i for i in 2:s-1 if ord[i]>=j-1]; v = nu[s]; q = s-nr-5; nm = s-nr-1
        function comb(c1,rhs,gv)
            w = zeros(S,n); w[1] = c1
            if gv!==nothing; e = rhs-sum(gv[a]*nu[nr+a][1:9] for a in 1:nm); for a in 1:nm; w += gv[a]*r[nr+a,:]; end
            elseif !isempty(av); M = hc([nu[i][1:j-1] for i in av]); c = lsqv(M,rhs); e = M*c-rhs; for (a,i) in enumerate(av); w += c[a]*r[i,:]; end
            else e = rhs; end
            err = max(err,Float64(ForwardDiff.value(norm(e)/norm(v)))); w
        end
        # functional of t p_k is -(s p_k)+p_k; J p_k is adjoint to J in s
        sJ(g) = q>0 ? g[1:nm] : nothing; gJ = q>0 ? Z.Jp[1:nm,6-q] : nothing; gT = q>0 ? Z.Tp[1:nm,6-q] : nothing
        mp = comb(-v[1]/t1,-(T[1:j,1:j-1]'*v[1:j]-x[s]*v[1:j-1]),gT); g = comb(v[1]/t1,Jm[1:j,1:j-1]'*v[1:j]-k[s]*v[1:j-1],gJ); m = zeros(S,n); for i in 1:s-1; m[i] = mp[i]/(x[i]-x[s]); end
        zz = sum(m); A[s,:] = (g+A'*m-k[s]*m)/zz; A[s,s] = k[s]; r[s,:] = -m; r[s,s] = zz
    end
    r, A, err
end
"b, eta, rho on the live stages; left live nodes 0, x_1..x_4.  Rows (rho_i, eta_i e_i) annihilate F_10"
function live21(Z)
    S = eltype(Z.x); T,Jm,I0,I1,_ = tab(basetype(S)); m = 4; cl = [zero(S);Z.u[1:4]]; n = Z.nr+10; o = zero(S); D = 10
    R,A2,er = tableauM(Z); tp = Z.nr+1:n; f = lsq(Matrix(hc([Z.nu[s] for s in tp])'),R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(D).*fi; W = T[1:D,1:D-1]'*G-y[i]*G[1:D-1]+f1[i]*(T[1:D,1:D-1]'*I0[1:D]-y[i]*I0[1:D-1]); m0 = dot(fi,I0[1:D])+f1[i]; m1 = dot(fi,I1[1:D])+f1[i]/2; tot = o
        for a in 1:m; g = dot(W[1:m],Lg[a]); tot += g; rho[i,a+1] = g/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = o; for a in 1:m; g = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += g; b1[a+1] += g; end; b1[1] += dot(u0,I0[1:D])+c0-tot
    (Z=Z, cl=cl, b1=b1, rho=rho, eta=eta, y=y, err=er, R=R, A2=A2, f=f, f1=f1)
end
consist21(Q) = [sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:20]
"ten tree sums: G_ab = sum b x_a x_b, x_a = continuation of the unit vector at the live stage a = 15..18"
raw10(Q) = [(a==b ? Q.b1[a] : zero(Q.b1[1]))+sum(Q.rho[:,a].*Q.rho[:,b]./Q.eta) for a in 2:5 for b in a:5]
