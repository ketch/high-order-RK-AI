# All equations that involve the live stages.  Unknowns z (20): x,y,e,nu,x11,x12 | xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10,x11',x12' (right end, variable 1-t).
include("lrec.jl"); include("poly16.jl")
const ORD13 = [99,2,3,4,5,5,6,6,7,7,8,8,8]
function linpart(z::AbstractVector{S}) where S
    e1,U,n11,n12 = mid2(U6of(tg(z[1],z[2],z[3]),z[4]),z[5],z[6])
    nu,x,k,E = first8(z[7:15]); gen910!(nu,x,k,E,z[16],z[17],z[18]); m11,m12,E2,V,_ = add1112(nu[7:10],z[19],z[20]); j = joinres(U,V)
    (res=[e1;E;E2;j[1]], U=U, V=V, n11=n11, n12=n12, nu=[nu;[m11];[m12]], x=[x;z[19];z[20]], k=[k;zero(S);zero(S)], k13=j[2], x13=j[3], g=j[4])
end
fl(z) = linpart(z).res
"t, b, eta on the live stages"
function live(z::AbstractVector{S}) where S
    L = linpart(z); T, Jm, I0, I1, _ = tab(basetype(S)); cl = [zero(S),z[1],z[2],z[5],z[6]]
    # t at the left: t9 : t10 = (Jr)(x) : (Jr)(y); t11, t12 from nu11, nu12 as combinations of evaluations
    r = U6of(tg(z[1],z[2],z[3]),z[4])[:,2]; Jr = Jv(r); ev(c,n) = evp(c,n); t = [zero(S), dot(ev(z[1],7),Jr), dot(ev(z[2],7),Jr)]; t = t/sqrt(sum(abs2,t)); err = zero(S)
    tt = S[]; for (n,c) in ((L.n11,z[5]),(L.n12,z[6])); M = hc([ev(z[1],8),ev(z[2],8),ev(c,8)]); a = lsqv(M,n); err = max(err,norm(M*a-n)); push!(tt, -(a[1]*t[2]+a[2]*t[3])/a[3]); end
    t = [t; tt]
    # right end with the middle stage: functional on tP_7 in the variable 1-t: f -> B(f,u) for the u in U(7) with M = v u'
    M = L.V'*(sg(7).*L.U); u = L.U*(M'*(M*ones(S,3))); n13 = unit([sg(7).*u; zero(S)]); nu = [L.nu; [n13]]; x = [L.x; 1-L.x13]; k = [L.k; L.k13]
    R, A2, er2 = tableau(nu, ORD13, x, k, 13)
    tp = 9:13; Nm = Matrix(hc([nu[s][1:7] for s in tp])'); f = Nm'*lsq(Nm*Nm', R[tp,:])                       # f_i in tP_6 with nu_s(f_i) = (r_s)_i; constant part only for i = 1
    f1 = R[1,:]; y = 1 .- x; Lg = [lagr(cl,j) for j in 2:5]; rho = zeros(S,13,5); eta = zeros(S,13)
    for i in 1:13
        fi = f[:,i]; F = sg(7).*fi; W = T[1:8,1:7]'*[F; zero(S)]-y[i]*F; f1[i] != 0 && (W += f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7])) # <f_i(1-t)(t-y_i) phi_k>
        m0 = dot(fi,I0[1:7])+f1[i]; m1 = dot(fi,I1[1:7])+f1[i]/2; tot = zero(S)
        for a in 1:4; q = dot(W[1:4],Lg[a]); tot += q; rho[i,a+1] = q/(cl[a+1]-y[i]); end
        rho[i,1] = (m1-y[i]*m0-tot)/(-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1)); tot = zero(S); for a in 1:4; q = dot(sg(4).*u0[1:4]+c0*I0[1:4],Lg[a]); tot += q; b1[a+1] += q; end; b1[1] += dot(u0,I0[1:7])+c0-tot
    tr = -(rho*t); (L=L, t=t, cl=cl, b1=b1, rho=rho, eta=eta, tr=tr, y=y, R=R, A2=A2, f=f, f1=f1, err=max(err,er2), nu=nu, xR=x, kR=k, n13=n13)
end
"Lagrange polynomial of degree 4 (zero at 0), in tP_3 coordinates"
function lagr(c::Vector{S}, j) where S; g = S[1]; for i in 2:5; i==j && continue; g = mulp(g,[-c[i],one(S)])/(c[j]-c[i]); end; tophi(g/c[j]); end
function GG(z); Q = live(z); w = Q.tr.^2 ./Q.eta; a = Q.b1.*Q.t.^2; s = sum(abs,w)+sum(abs,a); s2 = s; [(sum(w)+sum(a))/s, (dot(w,Q.y)+dot(a,Q.cl))/s2]; end
"consistency: sum b c^j = 1/(j+1), sum b c^j t = 0 (j <= 8)"
function consist(z); Q = live(z); m = [sum(Q.b1.*Q.cl.^j)+sum(Q.eta.*Q.y.^j)-1/(j+1) for j in 0:15]; s = [sum(Q.b1.*Q.cl.^j.*Q.t)+sum(Q.tr.*Q.y.^j) for j in 0:8]; m, s, Q; end
