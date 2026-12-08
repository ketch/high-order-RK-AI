# Join of the two halves (14 + 18 stages), type S (adapted from ../order17/assembleE.jl)
@isdefined(lefthalf) || include("zrecS.jl")
using Printf
const B = BigFloat
"complete tableau from z (23) and p (16)"
function assemble(z::AbstractVector{S}, p) where S
    T,Jm,I0,I1,_ = tab(S); nL = 14; nR = 18; H = lefthalf(p,z[1:6]); r1,A1,e1 = tableauR(H.nu,ORDL,H.x,H.k,nL); Q = live(z); A2 = Q.A2; y = 1 .- Q.xR; c = H.x; f = Q.f; f1 = Q.f1; o = zero(S)
    Lm = hc([H.nu[s][1:8] for s in 12:nL]); er = o
    left(v,v1) = (a = lsqv(Lm,v); er = max(er,norm(Lm*a-v)/(norm(v)+1e-40)); sum(a[s]*r1[11+s,:] for s in 1:nL-11)+v1*r1[1,:])        # row of order 8 on the left half with functional v on tP_7 and value v1 at 1
    rho = zeros(S,nR,nL); eta = zeros(S,nR); A21 = zeros(S,nR,nL)
    for i in 1:nR
        F = sg(8).*f[:,i]; W = T[1:9,1:8]'*[F;o]-y[i]*F+f1[i]*(T[1:9,1:8]'*I0[1:9]-y[i]*I0[1:8]); m0 = dot(f[:,i],I0[1:8])+f1[i]; m1 = dot(f[:,i],I1[1:8])+f1[i]/2
        rho[i,:] = left(W,m1-y[i]*m0)./(c.-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    t1 = tophi(S[1])[1]
    for i in 1:nR
        W = Jm[1:9,1:8]*f[:,i]; W[1] += f1[i]*t1; c0 = o; for k in 1:nR; W[1:8] -= A2[k,i]*f[:,k]; c0 -= A2[k,i]*f1[k]; end
        A21[i,:] = left(sg(8).*W[1:8]+c0*I0[1:8],dot(W,I0[1:9])+c0)+sum(A2[k,i]*rho[k,:] for k in 1:nR)-A1'*rho[i,:]
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1))+left(sg(8).*u0+c0*I0[1:8],dot(u0,I0[1:8])+c0)
    n = nL+nR; A = zeros(S,n,n); b = zeros(S,n); A[1:nL,1:nL] = A1; b[1:nL] = b1; pos(i) = n+1-i
    for i in 1:nR; b[pos(i)] = eta[i]; A[pos(i),1:nL] = A21[i,:]/eta[i]; for k in 1:nR; A[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    cc = [c;reverse(y)]; info = @sprintf("rows %.0e %.0e %.0e; row sums %.1e above diagonal %.1e b on Z %.1e max|a| %.3g max|b| %.3g min|b| %.1e",e1,Q.err,er,maximum(abs.(sum(A,dims=2)-cc)),maximum(abs(A[i,j]) for i in 1:n for j in i+1:n),maximum(abs,b[2:10]),maximum(abs,A),maximum(abs,b),minimum(abs,b[[1;11:n]]))
    A, b, cc, info
end
