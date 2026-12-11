# Tableau of a general linear zero with two real ends.  build_lin.jl ZEROFILE LINE OUT BITS
include("lrec.jl"); include("poly16.jl"); using Printf
const B = BigFloat; const O13 = [99,2,3,4,5,5,6,6,7,7,8,8,8]
ft(q) = (L = genhalf(q[1:12]); R = genhalf(q[13:24]); [L.E; R.E; joinres(L.U,R.U)[1]])
function main()
    setprecision(B, parse(Int,ARGS[4])); z = parse.(B, split(readlines(ARGS[1])[parse(Int,ARGS[2])])); tol = B(2)^(-precision(B)*0.8)
    for it in 1:40
        r = ft(z); n = norm(r); @printf("newton %d %.2e\n", it, Float64(n)); n<tol && break; it==40 && error("no convergence")
        J = ForwardDiff.jacobian(ft,z); F = svd(Float64.(J)); it==1 && println("singular values ", round.(F.S[15:21],sigdigits=3)); U = B.(F.U[:,1:18]); V = B.(F.V[:,1:18]); z -= V*lsqv(U'*J*V, U'*r)
    end
    L = genhalf(z[1:12]); R = genhalf(z[13:24]); j, k13, x13, g = joinres(L.U,R.U); T, Jm, I0, I1, _ = tab(B)
    M = R.U'*(sg(7).*L.U); n13 = unit([sg(7).*(L.U*(M'*(M*ones(B,3)))); B(0)])
    r1, A1, e1 = tableau(L.nu, O13, L.x, L.k, 12); xR = [R.x; 1-x13]; r2, A2, e2 = tableau([R.nu;[n13]], O13, xR, [R.k;k13], 13); nuR = [R.nu;[n13]]
    @printf("middle stage: k %.5f node %.5f; consistency of the rows %.1e %.1e\n", k13, x13, e1, e2)
    tp = 9:13; Nm = Matrix(hc([nuR[s][1:7] for s in tp])'); f = Nm'*lsq(Nm*Nm', r2[tp,:]); f1 = r2[1,:]; y = 1 .- xR; c = L.x; Lm = hc([L.nu[s][1:7] for s in 9:12]); er = B(0)
    left(w, v1) = (a = lsqv(Lm, w); er = max(er, norm(Lm*a-w)/(norm(w)+tol)); sum(a[s]*r1[8+s,:] for s in 1:4)+v1*r1[1,:])     # row on the left half with functional w on tP_6 and value v1 at 1
    rho = zeros(B,13,12); eta = zeros(B,13); A21 = zeros(B,13,12)
    for i in 1:13
        F = sg(7).*f[:,i]; W = T[1:8,1:7]'*[F;B(0)]-y[i]*F+f1[i]*(T[1:8,1:7]'*I0[1:8]-y[i]*I0[1:7]); m0 = dot(f[:,i],I0[1:7])+f1[i]; m1 = dot(f[:,i],I1[1:7])+f1[i]/2
        rho[i,:] = left(W, m1-y[i]*m0)./(c.-y[i]); eta[i] = m0-sum(rho[i,:])
    end
    t1 = tophi(B[1])[1]
    for i in 1:13
        W = Jm[1:8,1:7]*f[:,i]; W[1] += f1[i]*t1; c0 = B(0); for k in 1:13; W[1:7] -= A2[k,i]*f[:,k]; c0 -= A2[k,i]*f1[k]; end
        A21[i,:] = left(sg(7).*W[1:7]+c0*I0[1:7], dot(W,I0[1:8])+c0)+sum(A2[k,i]*rho[k,:] for k in 1:13)-A1'*rho[i,:]
    end
    u0 = -vec(sum(f,dims=2)); c0 = 1-sum(f1); b1 = vec(sum(rho,dims=1))+left(sg(7).*u0+c0*I0[1:7], dot(u0,I0[1:7])+c0)
    @printf("largest relative residual of the 27 left rows %.1e\n", er)
    A = zeros(B,25,25); b = zeros(B,25); A[1:12,1:12] = A1; b[1:12] = b1; pos(i) = 26-i
    for i in 1:13; b[pos(i)] = eta[i]; A[pos(i),1:12] = A21[i,:]/eta[i]; for k in 1:13; A[pos(i),pos(k)] = A2[k,i]*eta[k]/eta[i]; end; end
    cc = [c; reverse(y)]; @printf("row sums %.1e above diagonal %.1e max|a| %.3g max|b| %.3g min|b| %.1e sep %.1e\n", maximum(abs.(sum(A,dims=2)-cc)), maximum(abs(A[i,j]) for i in 1:25 for j in i+1:25), maximum(abs,A), maximum(abs,b), minimum(abs,b), sep(cc))
    println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 25 stages, order 16 for linear problems; lines: a i j value, b i value; c = A1"); for i in 1:25, j in 1:i; println(io,"a $i $j ",fs(A[i,j])); end; for i in 1:25; println(io,"b $i ",fs(b[i])); end; end
end
main()
