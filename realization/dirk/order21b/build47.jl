# build47.jl IN LINE OUT BITS [lin] : tableau with 47 stages from w (53, full47.jl).  lin: without the tree equations, order 22 for linear problems only; otherwise the five tree equations are solved as well (normal step, then tangential step, as in ../order20c/build39.jl)
include("full47.jl"); include("join43.jl"); using Printf
f6(x) = Float64.(x); pre(Q) = B.(precond5((b1=f6(Q.b1),eta=f6(Q.eta),t=f6(Q.t),tr=f6(Q.tr),rho=f6(Q.rho))))
function newton(w, lin)
    tol = B(2)^(-precision(B)*(lin ? .8 : .75)); no = Inf
    for it in 1:60
        r1 = FJ47(w); n = Float64(norm(r1)); r2 = B[0]; if !lin; Q = live47(w[1:37]); P = pre(Q); r2 = P*raw5(Q); end; @printf("newton %d %.2e %.2e\n",it,n,Float64(norm(r2))); flush(stdout); (n<tol && norm(r2)<tol) && return w; (it>10 && lin && n>.5no) && error("no convergence"); no = n
        J = ForwardDiff.jacobian(FJ47,w); F = svd(f6(J);full=true); it==1 && println("   singular values ",round.(F.S[RJ47-2:RJ47+1],sigdigits=3)); U = B.(F.U[:,1:RJ47]); V = B.(F.V[:,1:RJ47]); K = U'*J*V; a = -V*lsqv(K,U'*r1); if lin; w += a; continue; end
        N = B.(F.V[:,RJ47+1:end]); N -= V*lsq(K,U'*J*N); J2 = P*ForwardDiff.jacobian(w->raw5(live47(w[1:37])),w); D = J2*N; S = svd(f6(D)); it==1 && println("   tree equations: singular values ",S.S); V5 = B.(S.V); w += a-N*(V5*lsqv(D*V5,r2+J2*a))
    end
    error("no convergence")
end
function main()
    lin = "lin" in ARGS; setprecision(B,parse(Int,ARGS[4])); w = newton(parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])]))[1:53],true); lin || (w = newton(w,false)); n = 47
    Q = live47(w[1:37]); mo,bt = consist47(Q); println("moments ",Float64(maximum(abs,mo))," with t ",Float64(maximum(abs,bt))," tree sums ",f6(pre(Q)*raw5(Q))); L = leftpart43(hof43(dof(w[1:13]),w[38:53]);k3=B(1)/10,k4=B(3)/20); R = right47(w[1:37]); A,b,cc,info = join43(L,R,2:16;D=10,E=10); println(info); println("nodes ",round.(f6(cc),digits=4)); println("b ",round.(f6(b),sigdigits=3))
    (maximum(abs,A)<1e40 && maximum(abs,sum(A,dims=2)-cc)<B(2)^(-precision(B)/2)) || error("degenerate point or wrong tableau, not stored"); d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 47 stages, order 22",lin ? " for linear problems only" : "","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=16 ? "0" : fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in w]," ")); end
end
main()
