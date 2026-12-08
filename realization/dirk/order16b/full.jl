# All equations that involve the live stages.  Z (19): c9..c13 | xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10,x11',x12' (right end, variable 1-t)
include("lrec.jl"); include("left.jl"); @isdefined(U6of) || include("poly16.jl")
const ORD13 = [99,2,3,4,5,5,6,6,7,7,8,8,8]
function linpart(z::AbstractVector{S}) where S
    L = left5(z[1:5]); nu,x,k,E = first8(z[6:14]); gen910!(nu,x,k,E,z[15],z[16],z[17]); m11,m12,E2,V,_ = add1112(nu[7:10],z[18],z[19]); j = joinres(L.U,V)
    (res=[L.e;E;E2;j[1]], L=L, U=L.U, V=V, nu=[nu;[m11];[m12]], x=[x;z[18];z[19]], k=[k;zero(S);zero(S)], k13=j[2], x13=j[3])
end
fl(z) = linpart(z).res
"Lagrange polynomial for node j (zero at the others and at 0), coordinates in tP"
function lagr(c::Vector{S}, j) where S; g = S[1]; for i in 2:length(c); i==j && continue; g = mulp(g,[-c[i],one(S)])/(c[j]-c[i]); end; tophi(g/c[j]); end
"t, y, b, eta on the live stages (old coordinates: b = 1 on the right half)"
function live(z::AbstractVector{S}) where S
    L = linpart(z); T, Jm, I0, I1, _ = tab(basetype(S)); cl = [zero(S);z[1:5]]; t = [zero(S);L.L.t]; yy = [zero(S);L.L.y]; m = 5
    M = L.V'*(sg(7).*L.U); u = L.U*(M'*(M*ones(S,3))); n13 = unit([sg(7).*u; zero(S)]); nu = [L.nu; [n13]]; x = [L.x; 1-L.x13]; k = [L.k; L.k13]
    R, A2, er2 = tableau(nu, ORD13, x, k, 13)
    tp = 9:13; Nm = Matrix(hc([nu[s][1:7] for s in tp])'); f = Nm'*lsq(Nm*Nm', R[tp,:]); f1 = R[1,:]; y = 1 .- x; Lg = [lagr(cl,j) for j in 2:m+1]; rho = zeros(S,13,m+1); eta = zeros(S,13)
    for i in 1:13
        fi = f[:,i]; F = sg(7).*fi; W = T[1:8,1:7]'*[F; zero(S)]-y[i]*F; f1[i] != 0 && (W += f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7]))
        m0 = dot(fi,I0[1:7])+f1[i]; m1 = dot(fi,I1[1:7])+f1[i]/2; tot = zero(S)
        for a in 1:m; q = dot(W[1:m],Lg[a]); tot += q; rho[i,a+1] = q/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = zero(S); for a in 1:m; q = dot(sg(m).*u0[1:m]+c0*I0[1:m],Lg[a]); tot += q; b1[a+1] += q; end; b1[1] += dot(u0,I0[1:7])+c0-tot
    (L=L, t=t, yy=yy, cl=cl, b1=b1, rho=rho, eta=eta, tr=-(rho*t), yr=-(rho*yy), y=y, R=R, A2=A2, f=f, f1=f1, err=er2, nu=nu, xR=x, kR=k)
end
"tree equations sum b t^2, sum b c t^2, sum b t y (relative)"
function GG(z; Q=live(z)); w = Q.tr.^2 ./Q.eta; a = Q.b1.*Q.t.^2; v = Q.tr.*Q.yr./Q.eta; d = Q.b1.*Q.t.*Q.yy; s = sum(abs,w)+sum(abs,a); s2 = sum(abs,v)+sum(abs,d); [(sum(w)+sum(a))/s, (dot(w,Q.y)+dot(a,Q.cl))/s, (sum(v)+sum(d))/s2]; end
"consistency: sum b c^j = 1/(j+1) (j <= 15), sum b c^j t = 0 (j <= 8), sum b c^j y = 0 (j <= 7)"
function consist(z); Q = live(z); [sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:15], [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:8], [sum(Q.b1.*Q.cl.^j.*Q.yy)+sum(Q.yr.*Q.y.^j) for j in 0:7], Q; end
tofull(z) = [z[1:7];.1;.15;z[8:17]]
allnodes(Q) = [Q.cl; Q.y[13:-1:1]]
