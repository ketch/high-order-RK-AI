# Tableau of a solution.  build32.jl FILE LINE OUT BITS : line = z (23), p (16)
include("newtS.jl"); include("assembleS.jl")
"Newton's method with steps in the span of the first r right singular vectors (computed in double precision)"
function newton(f, z, r, name)
    tol = B(2)^(-precision(B)*0.8)
    for it in 1:60
        v = f(z); n = norm(v); @printf("%s %d %.2e\n",name,it,Float64(n)); n<tol && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(f,z); F = svd(Float64.(J)); it==1 && println("   singular values ",round.(F.S,sigdigits=3)); U = B.(F.U[:,1:r]); V = B.(F.V[:,1:r]); z -= V*lsqv(U'*J*V,U'*v)
    end
end
function main()
    setprecision(B,parse(Int,ARGS[4])); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])])); P = B.(precond(live(Float64.(w[1:23])))); n = 32
    ins(y) = [y[1:13];zero(y[1]);y[14:15]]; w = w[[1:36;38:39]]          # k12 = 0 is fixed (explicit stage 12)
    f(u) = (z = u[1:23]; p = ins(u[24:38]); [fl(z);P*raw4(z);zres(p,zdata(z[1:6]));msq(p)]); u = newton(f,w,36,"all"); z = u[1:23]; p = ins(u[24:38])
    A,b,cc,info = assemble(z,p); println(info); println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=4))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 32 stages, order 18; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=10 ? "0" : fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in [z;p]]," ")); end
end
main()
