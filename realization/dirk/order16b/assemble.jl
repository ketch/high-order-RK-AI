# Join of the two halves (used by build26.jl and sizes.jl)
@isdefined(lefthalf) || include("zrec.jl")
using Printf
const B = BigFloat
"Newton's method with steps in the span of the first r right singular vectors (computed in double precision at the start)"
function newton(f, z, r, name)
    tol = B(2)^(-precision(B)*0.8)
    for it in 1:60
        v = f(z); n = norm(v); @printf("%s %d %.2e\n",name,it,Float64(n)); n<tol && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(f,z); F = svd(Float64.(J)); it==1 && println("   singular values ",round.(F.S,sigdigits=3)); U = B.(F.U[:,1:r]); V = B.(F.V[:,1:r]); z -= V*lsqv(U'*J*V,U'*v)
    end
end
"complete tableau from refined data; z (19), q = p (9), k3, k4"
function assemble(z, q)
    T,Jm,I0,I1,_ = tab(B); c5 = z[1:5]
    H = lefthalf(q[1:9],q[10:11],c5); nL = 13; r1,A1,e1 = tableau(H.nu,ORDL,H.x,H.k,nL); Q = live(z); r2 = Q.R; A2 = Q.A2; xR = Q.xR; y = 1 .- xR; c = H.x; f = Q.f; f1 = Q.f1; 
    Lm = hc([H.nu[s][1:7] for s in 10:13]); er = B(0)
    left(v,v1) = (a = lsqv(Lm,v); er = max(er,norm(Lm*a-v)/(norm(v)+B(10)^(-40))); sum(a[s]*r1[9+s,:] for s in 1:4)+v1*r1[1,:])        # row of order 7 on the left half with functional v on tP_6 and value v1 at 1
    rho = zeros(B,13,nL); eta = zeros(B,13); A21 = zeros(B,13,nL)
    for i in 1:13
        F = sg(7).*f[:,i]; W = T[1:8,1:7]'*[F;B(0)]-y[i]*F+f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7]); m0 = dot(f[:,i],I0[1:7])+f1[i]; m1 = dot(f[:,i],I1[1:7])+f1[i]/2
        rho[i,:] = left(W,m1-y[i]*m0)./(c.-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    t1 = tophi(B[1])[1]
    for i in 1:13
        W = Jm[1:8,1:7]*f[:,i]; W[1] += f1[i]*t1; c0 = B(0); for k in 1:13; W[1:7] -= A2[k,i]*f[:,k]; c0 -= A2[k,i]*f1[k]; end
        A21[i,:] = left(sg(7).*W[1:7]+c0*I0[1:7],dot(W,I0[1:8])+c0)+sum(A2[k,i]*rho[k,:] for k in 1:13)-A1'*rho[i,:]
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1))+left(sg(7).*u0+c0*I0[1:7],dot(u0,I0[1:7])+c0)
    n = 26; A = zeros(B,n,n); b = zeros(B,n); A[1:nL,1:nL] = A1; b[1:nL] = b1; pos(i) = n+1-i
    for i in 1:13; b[pos(i)] = eta[i]; A[pos(i),1:nL] = A21[i,:]/eta[i]; for k in 1:13; A[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    cc = [c;reverse(y)]; info = @sprintf("rows %.0e %.0e %.0e; row sums %.1e above diagonal %.1e b on Z %.1e max|a| %.3g max|b| %.3g min|b| %.1e sep %.1e",e1,Q.err,er,maximum(abs.(sum(A,dims=2)-cc)),maximum(abs(A[i,j]) for i in 1:n for j in i+1:n),maximum(abs,b[2:8]),maximum(abs,A),maximum(abs,b),minimum(abs,b[[1;9:26]]),sep(cc))
    A, b, cc, info
end
