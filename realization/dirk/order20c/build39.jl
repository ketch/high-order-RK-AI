# build39.jl FILE LINE OUT BITS [lin] [k3 k4] : tableau with 39 stages from w (39) (output of tmp/yt.jl); with "lin": from a joint zero (tmp/yj.jl) without the tree equations, order 20 for linear problems only
include("joint39.jl"); include("join.jl")
const ORDLW = [99,2,3,4,5,5,6,6,7,7,8,8,8,8,9,9,9]
function leftpart39(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    Z = zeroW(h;k3=k3,k4=k4); o = zero(S); e1,q1 = eig2(Z.R.M2,1); e2,q2 = eig2(Z.R.M2,-1); e(j) = unit(evp(h[3j+5],9)-h[3j+6]*evp(h[9],9))
    (nu=[Z.nu;[Z.R.P*q1];[Z.R.P*q2];[Z.n13];[unit(evp(h[9],8))];[e(j) for j in 2:4]], x=S[Z.x;e1;e2;h[8];h[[9,11,14,17]]], k=S[Z.k;o;o;h[7];h[[10,13,16,19]]], ord=ORDLW)
end
function newton(f, z, r, name)
    tol = B(2)^(-precision(B)*0.8)
    for it in 1:60
        v = f(z); n = norm(v); @printf("%s %d %.2e\n",name,it,Float64(n)); n<tol && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(f,z); F = svd(Float64.(J)); it==1 && println("   singular values ",round.(F.S[max(1,r-2):r+1],sigdigits=3)); U = B.(F.U[:,1:r]); V = B.(F.V[:,1:r]); z -= V*lsqv(U'*J*V,U'*v)
    end
end
"linear part and tree equations: normal step, then tangential step (the combined matrix is badly scaled)"
function newton2(w)
    tol = B(2)^(-precision(B)*0.75)
    for it in 1:60
        r1 = FJ39(w); Q = live39(w[1:28]); q(x) = Float64.(x); P = B.(precond((b1=q(Q.b1),eta=q(Q.eta),t=q(Q.t),tr=q(Q.tr),rho=q(Q.rho)))); r2 = P*raw4(w[1:28];Q=Q); @printf("all %d %.2e %.2e\n",it,Float64(norm(r1)),Float64(norm(r2))); flush(stdout); (norm(r1)<tol && norm(r2)<tol) && return w; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(FJ39,w); F = svd(Float64.(J);full=true); U = B.(F.U[:,1:RJ39]); V = B.(F.V[:,1:RJ39]); N = B.(F.V[:,RJ39+1:end]); K = U'*J*V; N -= V*lsq(K,U'*J*N); a = -V*lsqv(K,U'*r1); J2 = P*ForwardDiff.jacobian(raw39,w); D = J2*N; S = svd(Float64.(D)); it==1 && println("   singular values ",S.S); V4 = B.(S.V); w += a-N*(V4*lsqv(D*V4,r2+J2*a))
    end
end
function main()
    lin = "lin" in ARGS; A0 = filter(!=("lin"),ARGS); setprecision(B,parse(Int,A0[4])); w = parse.(B,split(readlines(A0[1])[parse(Int,A0[2])]))[1:39]; k3,k4 = length(A0)>5 ? parse.(B,A0[5:6]) : (B(1)/10,B(3)/20); n = 39; w = newton(FJ39,w,RJ39,"linear")
    lin || (w = newton2(w))
    L = leftpart39(hof39(xs(w[1:28]),w[29:39]);k3=k3,k4=k4); R = right39(w[1:28]); A,b,cc,info = joinparts(L,R,9,2:13); println(info); println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=3))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(A0[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(A0[3],"w") do io; println(io,"# DIRK, 39 stages, order 20",lin ? " for linear problems only" : "","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=13 ? "0" : fs(b[i])); end; end
    open(A0[3]*".par","w") do io; println(io,join([fs(x) for x in [w;k3;k4]]," ")); end
end
main()
