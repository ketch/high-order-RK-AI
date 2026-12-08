# build40.jl FILE LINE OUT BITS [k3 k4] : tableau of order 20 with 40 stages from a joint zero w (40) (output of tmp/j20.jl); k3, k4: free diagonal entries of stages 3, 4
include("joint20.jl"); include("join.jl"); include("lefttab.jl")
function newton(f, z, r, name)
    tol = B(2)^(-precision(B)*0.8)
    for it in 1:60
        v = f(z); n = norm(v); @printf("%s %d %.2e\n",name,it,Float64(n)); n<tol && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(f,z); F = svd(Float64.(J)); it==1 && println("   singular values ",round.(F.S,sigdigits=3)); U = B.(F.U[:,1:r]); V = B.(F.V[:,1:r]); z -= V*lsqv(U'*J*V,U'*v)
    end
end
function main()
    setprecision(B,parse(Int,ARGS[4])); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])]))[1:40]; k3,k4 = length(ARGS)>5 ? parse.(B,ARGS[5:6]) : (B(1)/10,B(3)/20); n = 40; o4 = zeros(B,4); w = newton(u->fj20(u,o4),w,RJ20,"joint")
    L = leftpart(hof(w[1:4],w[28:40]);k3=k3,k4=k4); R = right20(w[1:27]); A,b,cc,info = joinparts(L,R,9,2:14); println(info); println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=3))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 40 stages, order 20; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=14 ? "0" : fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in [w;k3;k4]]," ")); end
end
main()
