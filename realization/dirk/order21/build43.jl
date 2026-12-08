# build43.jl FILE LINE OUT BITS [lin] [k3 k4] : tableau with 43 stages from w (45) (output of tmp/zt.jl); with "lin": from a joint zero (tmp/zj.jl) without the tree equation, order 21 for linear problems only
include("joint43.jl"); include("join43.jl")
f6(x) = Float64.(x)
function newton(w, lin)
    tol = B(2)^(-precision(B)*0.75); g(w) = [tree43(live43(w[1:29]))]
    for it in 1:60
        r1 = FJ43(w); r2 = lin ? B[0] : g(w); @printf("newton %d %.2e %.2e\n",it,Float64(norm(r1)),Float64(r2[1])); flush(stdout); (norm(r1)<tol && abs(r2[1])<tol) && return w; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(FJ43,w); F = svd(f6(J);full=true); it==1 && println("   singular values ",round.(F.S[RJ43-2:RJ43+1],sigdigits=3)); U = B.(F.U[:,1:RJ43]); V = B.(F.V[:,1:RJ43]); K = U'*J*V; a = -V*lsqv(K,U'*r1); if lin; w += a; continue; end
        N = B.(F.V[:,RJ43+1:end]); N -= V*lsq(K,U'*J*N); J2 = ForwardDiff.jacobian(g,w); D = vec(J2*N); it==1 && println("   gradient of the tree equation ",Float64(norm(D))); w += a-N*(D*((r2+J2*a)[1]/sum(abs2,D)))
    end
end
function main()
    lin = "lin" in ARGS; A0 = filter(!=("lin"),ARGS); setprecision(B,parse(Int,A0[4])); w = parse.(B,split(readlines(A0[1])[parse(Int,A0[2])]))[1:45]; k3,k4 = length(A0)>5 ? parse.(B,A0[5:6]) : (B(1)/10,B(3)/20); n = 43; w = newton(w,true); lin || (w = newton(w,false))
    Q = live43(w[1:29]); mo,bt = consist43(Q); println("moments ",Float64(maximum(abs,mo))," with t ",Float64(maximum(abs,bt))," tree ",Float64(tree43(Q)))
    L = leftpart43(hof43(dof(w[1:29]),w[30:45]);k3=k3,k4=k4); R = right43(w[1:29]); A,b,cc,info = join43(L,R,2:16); println(info); println("nodes ",round.(f6(cc),digits=4)); println("diagonal ",round.(f6(diag(A)),digits=4)); println("b ",round.(f6(b),sigdigits=3))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(A0[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(A0[3],"w") do io; println(io,"# DIRK, 43 stages, order 21",lin ? " for linear problems only" : "","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=16 ? "0" : fs(b[i])); end; end
    open(A0[3]*".par","w") do io; println(io,join([fs(x) for x in [w;k3;k4]]," ")); end
end
main()
