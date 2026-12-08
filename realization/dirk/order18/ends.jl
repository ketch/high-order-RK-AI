# From a zero v of resX: planes P (stages 11', 12') in M_3, stage 13', nodes; (g',nu') of the ten right stages.
@isdefined(datX) || include("patX.jl")
function gnu(U::AbstractMatrix{S}) where S
    Mo = tab(basetype(S))[5]; A = [JJ(U) TT(U) [U; zeros(S,1,2)]]; F0 = svd(normcols(A)); n = [norm(A[:,i]) for i in 1:6]; w = F0.V[:,6]./n; pp = U*w[1:2]; r = U*w[3:4]; s = -U*w[5:6]; c = lsqv([pp r], s); F = Mo[1:7,1:7]*Jv(pp); [F[2:6]/F[7]; c[2]]
end
"all (kg, yg, P): n in (R^5)* with n J = kg n, n t = yg n on M_3"
function planesP(D, rng; tries=30)
    R5 = svd(hcat(D.M7,normcols(D.J7),normcols(D.T7))).U[:,1:5]; m = R5'*D.M7; j = R5'*D.J7; t = R5'*D.T7; out = []
    f(u) = (n = u[1:5]; [m'*n*u[6]-j'*n; m'*n*u[7]-t'*n; sum(abs2,n)-1])
    for _ in 1:tries
        u = [unit(randn(rng,5)); .3randn(rng); rand(rng)]; a = trycatch(()->lm(f,u;maxit=60)); a===nothing && continue; u,r,_ = a; (r<1e-10 && maximum(abs,u)<50) || continue; c = m'*u[1:5]; norm(c)<1e-7 && continue
        any(abs(o.k-u[6])+abs(o.y-u[7])<1e-5 for o in out) && continue
        P = D.M*compl(reshape(c,3,1)); B = hcat(P[1:7,:],Jmat(Float64)[1:7,1:8]*P); co = B\(Tmat(Float64)[1:7,1:8]*P); tr = co[1,1]+co[2,2]; dt = co[1,1]*co[2,2]-co[1,2]*co[2,1]; di = tr^2/4-dt
        push!(out,(k=u[6],y=u[7],P=P,er=norm(B*co-Tmat(Float64)[1:7,1:8]*P),disc=di,n11=di>0 ? [tr/2+sqrt(di),tr/2-sqrt(di)] : Float64[],sv=svdvals(normcols(B))[end]))
    end
    out
end
"nodes and diagonal entries of m1, m2 (= stages 15, 16): common flag of the 2 x 2 matrices"
function m12(D)
    e = eigen(D.j); v = [(norm(D.m*e.vectors[:,i]-dot(e.vectors[:,i],D.m*e.vectors[:,i])*e.vectors[:,i]),i) for i in 1:2]; i = sort(v)[1][2]; w = e.vectors[:,i]; maximum(abs,imag(w))>1e-9 && return nothing; w = real(w); k4 = dot(w,D.j*w); y4 = dot(w,D.m*w); (k=[D.j[1,1]+D.j[2,2]-k4,k4], y=[D.m[1,1]+D.m[2,2]-y4,y4], w=w)
end
"V(6) of the ten right stages from P (polynomials in s)"
V6ofP(P) = (Jm = Jmat(Float64); JP = Jm[1:7,1:8]*P; compl(normcols(hcat(sg(6).*JP[1:6,:],sg(6).*(Jm[1:6,1:7]*JP)))))
