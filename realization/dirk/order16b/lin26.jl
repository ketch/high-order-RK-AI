# Explicit solution of the linear problem at (16,26), type Q (NOTES.md, Section 3).
@isdefined(left5) || include("left.jl")
"K = tL', L' = derivative of the shifted Legendre polynomial of degree 8, in tP_7 coordinates: B(v,K) = 0 for v in tP_6, so K = phi_8 up to a factor"
Kval(c) = [evp(x,8)[8] for x in c]
"three equations for c9..c13 (the second equation e of left5 depends on the first one: tested numerically)"
function leq(c); L = left5(c); k = unit(Kval(c)); [L.e[1]; dot(L.R[:,1],k); dot(L.R[:,2],k)]; end
"middle stage: all (x14,k14,nu) with nu o (J-k) = 0 = nu o (t-x) on U7', nu(K) = 0, nu in U8'*; scan in x"
function mids(c; gr=range(-.45,1.45,length=600))
    L = left5(c); U = L.U; E8 = hc([evp(x,8) for x in c]); Q = compl([normcols(E8*L.R) [zeros(7);1.]]); io = Q'*[U;zeros(1,3)]; Jm = Q'*JJ(U); Tm = Q'*TT(U)          # 5 x 3
    qd(M,I,a,b) = [M[1,a]*M[2,b]-M[1,b]*M[2,a], -(M[1,a]*I[2,b]+I[1,a]*M[2,b]-M[1,b]*I[2,a]-I[1,b]*M[2,a]), I[1,a]*I[2,b]-I[1,b]*I[2,a]]
    function red(x); N = compl(Tm-x*io); M = N'*Jm; I2 = N'*io; N,M,I2; end
    res(p,q) = (p[3]*q[1]-p[1]*q[3])^2-(p[3]*q[2]-p[2]*q[3])*(p[2]*q[1]-p[1]*q[2])
    function g(x); N,M,I2 = red(x); res(qd(M,I2,1,2),qd(M,I2,1,3)); end
    # common root k minimizes the third minor
    function best(x); N,M,I2 = red(x); p = qd(M,I2,1,2); q = qd(M,I2,1,3); k = -(p[3]*q[1]-p[1]*q[3])/(p[3]*q[2]-p[2]*q[3]); w = M-k*I2; F = svd(w'); F.S[2]/F.S[1], k, N*F.Vt[2,:]; end
    v = g.(gr); out = []
    cand = Float64[]; for i in 1:length(gr)-1; v[i]*v[i+1]<0 || continue; a,b,fa = gr[i],gr[i+1],v[i]; for _ in 1:60; m = (a+b)/2; fm = g(m); fm*fa>0 ? (a = m; fa = fm) : (b = m); end; push!(cand,(a+b)/2); end
    for x in cand; r,k,n = best(x); r<1e-6 && push!(out,(x=x,k=k,nu=Q*n,r=r)); end
    out, (L=L,Q=Q)
end
"stages 15, 16: nodes; right end V6 (coordinates in tP_5, variable 1-t)"
function rightof(U::AbstractMatrix{S}, nu) where S
    a = compl(reshape(U'*nu[1:7],3,1)); u = U*a; o = zeros(S,1,2); B = [[u;o] JJ(u) [zeros(S,7);one(S)]]; w = lsq(B,TT(u)); er = norm(B*w-TT(u)); A2 = w[1:2,1:2]; tr = A2[1,1]+A2[2,2]; d = A2[1,1]*A2[2,2]-A2[1,2]*A2[2,1]; D = tr^2/4-d
    Ju = JJ(u)[1:7,:]; n9 = sg(7).*Ju; JJu = JJ(JJ(u)[:,:])[1:6,:]; N = normcols([n9[1:6,:] sg(6).*JJu]); (er=er, D=D, tr=tr, u=u, n9=normcols(n9), V6=compl(N), sv=N)
end
