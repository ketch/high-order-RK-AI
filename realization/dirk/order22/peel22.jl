# peel22.jl : right end 1'..20' of order 22 with 47 stages computed backwards from V_2 = V(9) after 20' (NOTES.md, Section 2).
# Variable s = 1-t, coordinates of base.jl.  Every step: V (polynomials) -> V+<f> with (J-k)f, (s-x)f in X = V+JV+sV (and <f> for the next X).
@isdefined(res22) || include("nod22.jl"); @isdefined(V815) || include("match20.jl")
up1(V::AbstractMatrix{S}) where S = [V;zeros(S,1,size(V,2))]
up1(f::AbstractVector{S}) where S = [f;zero(S)]
"X = V+JV+sV, orthonormal"
XV3(V) = orth(hcat(up1(V),JJ(V),TT(V)))
"d/ds at s = 0"
d0(f::AbstractVector{S}) where S = dot(tab(basetype(S))[5][1,1:length(f)],f)
# --- algebra in double precision: all solutions (k,x,f) -------------------------------------------------
"f outside V (orthogonal to V) with (J-k)f = (s-x)f = 0 modulo X: reduced pencil (M0-k R1-x R2)a = 0, a = class of f modulo X"
function pencil2(V, X)
    n = size(V,1); K = compl(V); C = compl(X); E = C'*up1(K); P = svd(E;full=true); r = size(E,1); Ei = P.V[:,1:r]*Diagonal(1 ./P.S)*P.U'; Z = P.V[:,r+1:end]; GJ = C'*JJ(K); GS = C'*TT(K)
    A = [GJ*Ei;GS*Ei]; Q = [GJ;GS]*Z; R = svd(Q;full=true).U[:,size(Q,2)+1:end]'; L(a,k,x) = (c = -Q\([GJ*Ei*a-k*a;GS*Ei*a-x*a]); K*(Ei*a+Z*c)); (M0=R*A, R1=R[:,1:r], R2=R[:,r+1:2r], lift=L)
end
"all (k,x,a) of a (r+1) x r linear two-parameter pencil (Macaulay null space, shift by k, then Newton)"
function solve2(M0, R1, R2)
    m,r = size(M0); dg = r; mon = [(i,d-i) for d in 0:dg for i in d:-1:0]; ix = Dict(q=>j for (j,q) in enumerate(mon)); nm = length(mon); lo = [q for q in mon if sum(q)<dg]; A = zeros(m*length(lo),r*nm)
    for (l,(i,j)) in enumerate(lo); rr = (l-1)*m+1:l*m; c(q) = (ix[q]-1)*r+1:ix[q]*r; A[rr,c((i,j))] = M0; A[rr,c((i+1,j))] = -R1; A[rr,c((i,j+1))] = -R2; end
    nz = m*(m-1)÷2; F = svd(A;full=true); Z = F.V[:,end-nz+1:end]; b = [(ix[q]-1)*r+e for q in lo for e in 1:r]; bk = [(ix[(q[1]+1,q[2])]-1)*r+e for q in lo for e in 1:r]; th = .7; bx = [(ix[(q[1],q[2]+1)]-1)*r+e for q in lo for e in 1:r]
    e = eigen(Z[b,:]\(Z[bk,:]+th*Z[bx,:])); out = []
    for i in 1:nz; w = Z*e.vectors[:,i]; a = w[1:r]; norm(a)<1e-9*norm(w) && continue; q = argmax(abs.(a)); k = w[r+q]/a[q]; x = w[2r+q]/a[q]; a = a/a[q]; c = conj.(a)/norm(a)^2; u = [a;k;x]; ok = false
        for _ in 1:15; a = u[1:r]; k = u[r+1]; x = u[r+2]; G = M0-k*R1-x*R2; res = [G*a;transpose(c)*a-1]; d = [G -R1*a -R2*a;transpose(c) 0 0]\res; u -= d; norm(d)<1e-12*(1+norm(u)) && (ok = true; break); end
        ok || continue; any(abs(u[r+1]-o[1])+abs(u[r+2]-o[2])<1e-7 for o in out) || push!(out,(u[r+1],u[r+2],u[1:r])); end
    out
end
isr(z) = abs(imag(z))<1e-9*(1+abs(z))
"real solutions (k,x,f), f orthogonal to V, |f| = 1"
function reals2(V); p = pencil2(V,XV3(V)); s = solve2(p.M0,p.R1,p.R2); ([(real(k),real(x),unit(p.lift(real(a/a[argmax(abs.(a))]),real(k),real(x)))) for (k,x,a) in s if isr(k) && isr(x)], length(s)); end
"square pencil (dimension of V+JV+sV one less than generic): real (k,f) for given x"
function curvek(V, X, x); p = pencil2(V,X); e = try; eigen(p.M0-x*p.R2,p.R1); catch; return []; end; [(real(e.values[i]),unit(p.lift(real(e.vectors[:,i]/e.vectors[argmax(abs.(e.vectors[:,i])),i]),real(e.values[i]),x))) for i in eachindex(e.values) if isfinite(e.values[i]) && isr(e.values[i])]; end
"al (4 x 4): s V4 = V4 al + J V4 be; residual"
function alpha(V4); c = lsq(hcat(up1(V4),JJ(V4)),TT(V4)); (c[1:4,:], c[5:8,:], TT(V4)-hcat(up1(V4),JJ(V4))*c); end
deriv(f::AbstractVector{S}) where S = (n = length(f); lsqv(S.(Jmat(S)[1:n,1:n-1]),f))
"U_2 = derivatives of two eigenvectors of al"
U2of(V4, w1, w2) = hcat(unit(deriv(V4*w1)),unit(deriv(V4*w2)))
"two conditions for U_2 and h (stage 16'): the relations (J-k)h = U a1+JU a2+sU a3, (s-x)h = U b1+JU b2+sU b3 have d0(U a3) = 0, d0(h) = d0(U b3)"
function crit16(U, h, k, x); A = hcat(up1(U),JJ(U),TT(U)); c = lsq(A,hcat(Jv(h)-k*up1(h),Tv(h)-x*up1(h))); S = eltype(c); S[d0(U*c[5:6,1]),d0(h)-d0(U*c[5:6,2])]; end
# --- smooth system ---------------------------------------------------------------------------------------
# y (21) = u (13) | k20,x20 | k19,x19 | x17 | x18 | k16,x16.  Rank 5+2+1+1+1+1+2 = 13, 8 parameters.
"f with f orthogonal to V, c.f = 1, (J-k)f and (s-x)f smallest modulo X (least squares); f and the residual"
function stepf(V::AbstractMatrix{S}, X, k, x, c) where S
    n = size(V,1); Jm = S.(Jmat(S)[1:n+1,1:n]); Tm = S.(Tmat(S)[1:n+1,1:n]); Id = Matrix{S}(I,n+1,n); G = vcat(Jm-k*Id,Tm-x*Id); G = vcat(G[1:n+1,:]-X*(X'*G[1:n+1,:]),G[n+2:end,:]-X*(X'*G[n+2:end,:])); A = vcat(V',reshape(S.(c),1,n),G); b = zeros(S,size(A,1)); b[size(V,2)+1] = one(S); f = lsqv(A,b); f, G*f
end
const CR = (Ref(zeros(9)),Ref(zeros(9)),Ref(zeros(9)),Ref(zeros(9)),Ref(zeros(8)))        # fixed vectors for the normalization: 20', 19', eigenvectors (as polynomials), 16'
function eigw(V4, al::AbstractMatrix{S}, a, c) where S; G = al-a*Matrix{S}(I,4,4); w = lsqv(vcat(G,reshape(V4'*S.(c),1,4)),S[0,0,0,0,1]); w, V4*(G*w); end
function peel(V2::AbstractMatrix{S}, a) where S
    X6 = XV3(V2); f,r20 = stepf(V2,X6,a[1],a[2],CR[1][]); V3 = hcat(V2,unit(f-V2*(V2'*f))); X7 = orth(hcat(X6,up1(f))); g,r19 = stepf(V3,X7,a[3],a[4],CR[2][]); V4 = hcat(V3,unit(g-V3*(V3'*g))); al,be,_ = alpha(V4)
    w1,r1 = eigw(V4,al,a[5],CR[3][]); w2,r2 = eigw(V4,al,a[6],CR[4][]); U = U2of(V4,w1,w2); Uo = orth(U); V6 = XV3(Uo); h,r16 = stepf(Uo,V6,a[7],a[8],CR[5][]); (r=[r20;r19;r1;r2;r16], c=crit16(Uo,h,a[7],a[8]), V2=V2, V3=V3, V4=V4, U=Uo, h=h, V38=hcat(Uo,unit(h-Uo*(Uo'*h))))
end
V2s(D) = sg(9).*D.n
function Fp(y::AbstractVector{S}; full=false) where S; D = res22(y[1:13];full=true); P = peel(V2s(D),y[14:21]); r = S[D.res;P.r;P.c]; full ? (res=r, D=D, P=P) : r; end
const RP = 13
"sets the normalization vectors at y"
function setref!(y); for i in 1:5; CR[i][] = unit(sin.((1:length(CR[i][])).*(1.3i) .+.4i)); end; for _ in 1:2; P = peel(V2s(res22(y[1:13];full=true)),y[14:21]); al,_ = alpha(P.V4); CR[1][] = unit(P.V3[:,3]); CR[2][] = unit(P.V4[:,4]); CR[3][] = unit(P.V4*svd(al-y[18]*I).V[:,4]); CR[4][] = unit(P.V4*svd(al-y[19]*I).V[:,4]); CR[5][] = unit(P.V38[:,3]); end; end
