# Tableau with 14+14 stages from a zero of the full linear system.  build28.jl ZEROFILE LINE OUT BITS
# z (32): for each end  xi,th,k6,x6,x7,k8,x8,x9,k10,x10,x11,x12,k13,x13,k14,x14  (right end in the variable s = 1-t; k3 = .1, k4 = .15).  Adapted from ../order16/build_lin.jl.
include("full28.jl"); using Printf
const B = BigFloat; const O14 = [99,2,3,4,5,5,6,6,7,7,8,8,8,8]
function main()
    setprecision(B, parse(Int,ARGS[4])); z = parse.(B, split(readlines(ARGS[1])[parse(Int,ARGS[2])])); tol = B(2)^(-precision(B)*0.8); rk = RKF
    for it in 1:40
        r = full28(z); n = norm(r); @printf("newton %d %.2e\n", it, Float64(n)); n<tol && break; it==40 && error("no convergence")
        J = ForwardDiff.jacobian(full28,z); F = svd(Float64.(J)); it==1 && println("singular values ", round.(F.S[rk-3:min(end,rk+3)],sigdigits=3)); U = B.(F.U[:,1:rk]); V = B.(F.V[:,1:rk]); z -= V*lsqv(U'*J*V, U'*r)
    end
    L = fhalf(z[1:16]); R = fhalf(z[17:32]); T, Jm, I0, I1, _ = tab(B); n = 14
    r1, A1, e1 = tableau(L.nu, O14, L.x, L.k, n); r2, A2, e2 = tableau(R.nu, O14, R.x, R.k, n); xR = R.x
    @printf("consistency of the rows %.1e %.1e\n", e1, e2)
    tp = 9:n; Nm = Matrix(hc([R.nu[s][1:7] for s in tp])'); f = Nm'*lsq(Nm*Nm', r2[tp,:]); f1 = r2[1,:]; y = 1 .- xR; c = L.x; Lm = hc([L.nu[s][1:7] for s in tp]); er = B(0)
    left(w, v1) = (a = lsqv(Lm, w); er = max(er, norm(Lm*a-w)/(norm(w)+tol)); sum(a[s]*r1[8+s,:] for s in 1:6)+v1*r1[1,:])     # row of order 7 on the left half with functional w on tP_6 and value v1 at 1
    rho = zeros(B,n,n); eta = zeros(B,n); A21 = zeros(B,n,n)
    for i in 1:n
        F = sg(7).*f[:,i]; W = T[1:8,1:7]'*[F;B(0)]-y[i]*F+f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7]); m0 = dot(f[:,i],I0[1:7])+f1[i]; m1 = dot(f[:,i],I1[1:7])+f1[i]/2
        rho[i,:] = left(W, m1-y[i]*m0)./(c.-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    t1 = tophi(B[1])[1]
    for i in 1:n
        W = Jm[1:8,1:7]*f[:,i]; W[1] += f1[i]*t1; c0 = B(0); for k in 1:n; W[1:7] -= A2[k,i]*f[:,k]; c0 -= A2[k,i]*f1[k]; end
        A21[i,:] = left(sg(7).*W[1:7]+c0*I0[1:7], dot(W,I0[1:8])+c0)+sum(A2[k,i]*rho[k,:] for k in 1:n)-A1'*rho[i,:]
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1))+left(sg(7).*u0+c0*I0[1:7], dot(u0,I0[1:7])+c0)
    @printf("largest relative residual of the left rows %.1e\n", er); N2 = 2n
    A = zeros(B,N2,N2); b = zeros(B,N2); A[1:n,1:n] = A1; b[1:n] = b1; pos(i) = N2+1-i
    for i in 1:n; b[pos(i)] = eta[i]; A[pos(i),1:n] = A21[i,:]/eta[i]; for k in 1:n; A[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    cc = [c; reverse(y)]; @printf("row sums %.1e above diagonal %.1e max|a| %.3g max|b| %.3g min|b| %.1e sep %.1e\n", maximum(abs.(sum(A,dims=2)-cc)), maximum(abs(A[i,j]) for i in 1:N2 for j in i+1:N2), maximum(abs,A), maximum(abs,b), minimum(abs,b), sep(cc))
    println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("moments sum b c^j - 1/(j+1), j <= 17: ",[@sprintf("%.0e",Float64(abs(sum(b.*cc.^j)-B(1)/(j+1)))) for j in 0:17])
    isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 28 stages, order 17 for linear problems only; lines: a i j value, b i value; c = A1"); for i in 1:N2, j in 1:i; println(io,"a $i $j ",fs(A[i,j])); end; for i in 1:N2; println(io,"b $i ",fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in z]," ")); end
end
main()
