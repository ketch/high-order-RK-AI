# Live system, type E (NOTES.md, Section 2).
# z (22): c9..c13, al, c14,c15,c16 | xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10 (right end, variable s = 1-t) | mix (mixing of stages 17 and 18, both with node al)
@isdefined(leftF) || include("type3.jl"); @isdefined(tableau) || include("lrec.jl")
const ORD15 = [99,2,3,4,5,5,6,6,7,7,8,8,8,8,8]; const NZ = 22; const RK = 16
function right12U(U6::AbstractMatrix{S}) where S
    U7 = span5(U6); K3 = compl(normcols(JJ(U7))); a = TT(U7)'*K3; b = [U7;zeros(S,1,5)]'*K3; M = lsq(b,a); Mo = tab(basetype(S))[5]; d = unit(K3'*Mo[1,1:8])
    D = compl(reshape(d,3,1)); Q = orth(M*D); P = K3*Q; M2 = Q'*M*Q; V = U7*compl(normcols(U7'*P[1:7,:])); (P=P, V=V, M2=M2)
end
function linE(z::AbstractVector{S}) where S
    L = leftF(z[1:5]); F = L.F; al = z[6]; o = zero(S); G = unit(Tv(F)-al*[F;o]); JF = unit(Jv(F)); nu,x,k,E = first8(z[10:18]); gen910!(nu,x,k,E,z[19],z[20],z[21]); R = right12U(ker(nu[7:10],6))
    n11 = sg(8).*G; n12 = sg(8).*JF; H = compl([n11 n12]); ga = R.P'*n11; Mg = R.M2*ga; x11 = dot(ga,Mg)/dot(ga,ga); be = R.P'*n12; x12 = dot(be,R.M2*be)/dot(be,be)
    V2 = R.V*compl(reshape(R.V'*(sg(7).*F),3,1)); p8 = unit(pk([z[1:5];z[7:9]])); h = V2'*(sg(7).*p8[1:7])                                      # V(7) after 13'
    (res=[L.E;E;vec(H'*R.P);ga[1]*Mg[2]-ga[2]*Mg[1];x12-(1-al);h], F=F, nu=nu, x=x, k=k, n11=n11, n12=n12, x11=x11, V2=V2, R=R)
end
fl(z) = linE(z).res
"rows r_s and A from functionals nu, orders ord, nodes x, diagonal k; mix[(s,l)]: value of m_l for a stage s with x_s = x_l (then the numerator must vanish: returned in eq)"
function tableaum(nu, ord, x::Vector{S}, k, n, mix) where S
    T, Jm = tab(basetype(S))[1:2]; r = zeros(S,n,n); A = zeros(S,n,n); r[1,1] = 1; t1 = evp(one(S),1)[1]; err = zero(S); eq = zero(S)
    for s in 2:n
        j = ord[s]; av = [i for i in 2:s-1 if ord[i] >= j-1]; v = nu[s]
        comb(c1, rhs) = (w = zeros(S,n); w[1] = c1; if !isempty(av); M = hc([nu[i][1:j-1] for i in av]); c = lsqv(M, rhs); err = max(err, norm(M*c-rhs)/norm(v)); for (a,i) in enumerate(av); w += c[a]*r[i,:]; end; end; w)
        mp = comb(-v[1]/t1, -(T[1:j,1:j-1]'*v[1:j]-x[s]*v[1:j-1])); g = comb(v[1]/t1, Jm[1:j,1:j-1]'*v[1:j]-k[s]*v[1:j-1])
        m = zeros(S,n); for l in 1:s-1; if haskey(mix,(s,l)); m[l] = mix[(s,l)]; eq = max(eq,abs(mp[l])/norm(mp)); else m[l] = mp[l]/(x[l]-x[s]); end; end
        z = sum(m); A[s,:] = (g+A'*m-k[s]*m)/z; A[s,s] = k[s]; r[s,:] = -m; r[s,s] = z
    end
    r, A, err, eq
end
"Lagrange polynomial for node j (zero at the others and at 0), coordinates in tP"
function lagr(c::Vector{S}, j) where S; g = S[1]; for i in 2:length(c); i==j && continue; g = mulp(g,[-c[i],one(S)])/(c[j]-c[i]); end; tophi(g/c[j]); end
"functionals, nodes, diagonal entries of the 15 right stages: 11' = 19, 12' = 18, 13' = 17, 14' = 16, 15' = 15"
function rightstages(z::AbstractVector{S}) where S
    X = linE(z); o = zero(S); p7 = unit(pk(z[[1:5;7:8]])); p6 = [unit(pk(z[[1:5;7]]));o]
    (nu=[X.nu; [X.n11]; [X.n12]; [sg(8).*[X.F;o]]; [sg(8).*p7]; [sg(8).*p6]], x=[X.x;X.x11;1-z[6];1-z[6];1-z[9];1-z[8]], k=[X.k;o;o;o;o;o], X=X)
end
"t, y, b, eta on the live stages (b = 1 on the right half before scaling); left part: 14 stages, live nodes c9..c14"
function live(z::AbstractVector{S}) where S
    Z = rightstages(z); T, Jm, I0, I1, _ = tab(basetype(S)); m = 6; cl = [zero(S);z[1:5];z[7]]; F = Z.X.F; JF = Jv(F); n = 15
    t = [dot(evp(x,7),F) for x in cl]; yy = [dot(evp(x,8),JF) for x in cl]; s = sqrt(sum(abs2,t)); t /= s; yy /= s
    R, A2, er2, eq = tableaum(Z.nu, ORD15, Z.x, Z.k, n, Dict((13,12)=>z[22])); tp = 9:15; Nm = Matrix(hc([Z.nu[s][1:7] for s in tp])'); f = lsq(Nm, R[tp,:]); f1 = R[1,:]; y = 1 .- Z.x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,n,m+1); eta = zeros(S,n)
    for i in 1:n
        fi = f[:,i]; G = sg(7).*fi; W = T[1:8,1:7]'*[G; zero(S)]-y[i]*G; f1[i] != 0 && (W += f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7]))
        m0 = dot(fi,I0[1:7])+f1[i]; m1 = dot(fi,I1[1:7])+f1[i]/2; tot = zero(S)
        for a in 1:m; q = dot(W[1:m],Lg[a]); tot += q; rho[i,a+1] = q/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = zero(S); for a in 1:m; q = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += q; b1[a+1] += q; end; b1[1] += dot(u0,I0[1:7])+c0-tot
    (Z=Z, t=t, yy=yy, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), yr=-(rho*yy), y=y, R=R, A2=A2, f=f, f1=f1, err=er2, eq=eq, nu=Z.nu, xR=Z.x, kR=Z.k)
end
"tree equations, relative: sum b x t = 0 for x = t, ct, c^2t, y, cy; sum b y^2 = 0"
function GG(z; Q=live(z))
    b = [Q.b1;Q.eta]; c = [Q.cl;Q.y]; t = [Q.t;Q.tr./Q.eta]; y = [Q.yy;Q.yr./Q.eta]; rel(v) = sum(v)/sum(abs,v)
    [rel(b.*t.^2), rel(b.*c.*t.^2), rel(b.*c.^2 .*t.^2), rel(b.*t.*y), rel(b.*c.*t.*y), rel(b.*y.^2)]
end
"R_k T (8 numbers, relative): the row (b_i t_i) is in Fh_7"
EE(Q) = (T = Q.tr./Q.eta; [sum(Q.R[k,:].*T)/sum(abs,Q.R[k,:].*T) for k in [1;9:15]])
"consistency: sum b c^j = 1/(j+1) (j <= 16), sum b c^j t = 0 (j <= 9), sum b c^j y = 0 (j <= 8)"
function consist(Q); [sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:16], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:9], [sum(Q.b1.*Q.cl.^j.*Q.yy)+sum(Q.yr.*Q.y.^j) for j in 0:8]; end
allnodes(Q) = [Q.cl; reverse(Q.y)]
"smallest node distance, the equal pair (17,18) counted once"
sepE(Q) = sep([Q.cl; Q.y[[1:12;14:15]]])
"tree equations with the node s = c14 and y' = y - la t (zero at stage 14) in place of c, y: equivalent to GG = 0, better conditioned when t is large at stage 14"
function GG2(z; Q=live(z))
    b = [Q.b1;Q.eta]; c = [Q.cl;Q.y].-Q.cl[7]; t = [Q.t;Q.tr./Q.eta]; y = [Q.yy;Q.yr./Q.eta]; y = y-(Q.yy[7]/Q.t[7])*t; rel(v) = sum(v)/sum(abs,v)
    [rel(b.*t.^2), rel(b.*c.*t.^2), rel(b.*c.^2 .*t.^2), rel(b.*t.*y), rel(b.*c.*t.*y), rel(b.*y.^2)]
end
"third family of live defects: w = (J^2F)(c_i) on the left part, continued by -rho w (in F_9)"
function wlive(Q); J2 = Jv(Jv(Q.Z.X.F)); w = [dot(evp(x,9),J2) for x in Q.cl]; w = w*(Q.t[7]/dot(evp(Q.cl[7],7),Q.Z.X.F)); w, -(Q.rho*w); end
"as GG2 with x = w' = w - (w/t)(14) t added (7 numbers, rank 6)"
function GG3(z; Q=live(z))
    b = [Q.b1;Q.eta]; c = [Q.cl;Q.y].-Q.cl[7]; t = [Q.t;Q.tr./Q.eta]; y = [Q.yy;Q.yr./Q.eta]; y = y-(Q.yy[7]/Q.t[7])*t; wl,wr = wlive(Q); w = [wl;wr./Q.eta]; w = w-(wl[7]/Q.t[7])*t; rel(v) = sum(v)/sum(abs,v)
    [rel(b.*t.^2), rel(b.*c.*t.^2), rel(b.*c.^2 .*t.^2), rel(b.*t.*y), rel(b.*c.*t.*y), rel(b.*t.*w), rel(b.*y.^2)]
end
"terms of the 7 sums of GG3 (absolute values) and the sums"
function sums7(z; Q=live(z))
    b = [Q.b1;Q.eta]; c = [Q.cl;Q.y].-Q.cl[7]; t = [Q.t;Q.tr./Q.eta]; y = [Q.yy;Q.yr./Q.eta]; y = y-(Q.yy[7]/Q.t[7])*t; wl,wr = wlive(Q); w = [wl;wr./Q.eta]; w = w-(wl[7]/Q.t[7])*t
    vs = (b.*t.^2, b.*c.*t.^2, b.*c.^2 .*t.^2, b.*t.*y, b.*c.*t.*y, b.*t.*w, b.*y.^2); [sum(v) for v in vs], [sum(abs,v) for v in vs]
end
