# join43.jl : joinparts (join.jl) for right functionals on tP_(D-1) (rows of order >= D, D in number) and left rows of order >= E on tP_(E-1); order 21 with 43 stages: D = 9, E = 10.
# A right polynomial has D coordinates and pairs to zero with phi_k, k > D, so its functional is extended by zeros.
@isdefined(joinparts) || include("join.jl")
function join43(L, R, zero_weights; D=9, E=10)
    S = eltype(L.x); T,Jm,I0,I1,_ = tab(S); nL = length(L.x); nR = length(R.x); r1,A1,e1 = tableauR(L.nu,L.ord,L.x,L.k,nL); r2,A2,e2 = tableauR(R.nu,R.ord,R.x,R.k,nR); o = zero(S); c = L.x; y = 1 .- R.x; px(v,n) = [v;zeros(S,n-length(v))]
    tp = [s for s in 2:nR if R.ord[s]>=D]; length(tp)==D || error("number of right rows"); f = lsq(Matrix(hc([R.nu[s][1:D] for s in tp])'),r2[tp,:]); f1 = r2[1,:]; tl = [s for s in 2:nL if L.ord[s]>=E]; Lm = hc([L.nu[s][1:E] for s in tl]); er = o
    left(v,v1) = (a = lsqv(Lm,v); er = max(er,norm(Lm*a-v)/(norm(v)+1e-40)); sum(a[i]*r1[s,:] for (i,s) in enumerate(tl))+v1*r1[1,:])
    rho = zeros(S,nR,nL); eta = zeros(S,nR); A21 = zeros(S,nR,nL)
    for i in 1:nR
        F = px(sg(D).*f[:,i],E); W = T[1:E+1,1:E]'*[F;o]-y[i]*F+f1[i]*(T[1:E+1,1:E]'*I0[1:E+1]-y[i]*I0[1:E]); m0 = dot(f[:,i],I0[1:D])+f1[i]; m1 = dot(f[:,i],I1[1:D])+f1[i]/2
        rho[i,:] = left(W,m1-y[i]*m0)./(c.-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    t1 = tophi(S[1])[1]
    for i in 1:nR
        W = Jm[1:D+1,1:D]*f[:,i]; W[1] += f1[i]*t1; c0 = o; for k in 1:nR; W[1:D] -= A2[k,i]*f[:,k]; c0 -= A2[k,i]*f1[k]; end
        A21[i,:] = left(sg(E).*W[1:E]+c0*I0[1:E],dot(W,I0[1:D+1])+c0)+sum(A2[k,i]*rho[k,:] for k in 1:nR)-A1'*rho[i,:]
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1))+left(px(sg(D).*u0,E)+c0*I0[1:E],dot(u0,I0[1:D])+c0)
    n = nL+nR; A = zeros(S,n,n); b = zeros(S,n); A[1:nL,1:nL] = A1; b[1:nL] = b1; pos(i) = n+1-i
    for i in 1:nR; b[pos(i)] = eta[i]; A[pos(i),1:nL] = A21[i,:]/eta[i]; for k in 1:nR; A[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    cc = [c;reverse(y)]; lv = [i for i in 1:n if !(i in zero_weights)]; nz = collect(zero_weights)
    info = @sprintf("rows %.0e %.0e %.0e; row sums %.1e above diagonal %.1e b on Z %.1e max|a| %.3g max|b| %.3g min|b| %.1e",e1,e2,er,maximum(abs.(sum(A,dims=2)-cc)),maximum(abs(A[i,j]) for i in 1:n for j in i+1:n),isempty(nz) ? 0 : maximum(abs,b[nz]),maximum(abs,A),maximum(abs,b),minimum(abs,b[lv]))
    A, b, cc, info
end
