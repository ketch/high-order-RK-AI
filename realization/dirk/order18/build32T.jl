# Tableau of a solution with a left end of leftT.jl.  build32T.jl FILE LINE OUT BITS [k3 k4] [lin] : lin = tree equations not imposed (order 18 for linear problems only); line = z (23), p (16) (output of tmp/j5.jl), or z (23), y (9) = a, c7, c8, c9, k10, c10, k11, k13, k14
include("newtS.jl"); include("assembleS.jl"); include("leftT.jl")
"Newton's method with steps in the span of the first r right singular vectors (computed in double precision)"
function newton(f, z, r, name)
    tol = B(2)^(-precision(B)*0.8)
    for it in 1:60
        v = f(z); n = norm(v); @printf("%s %d %.2e\n",name,it,Float64(n)); n<tol && return z; it==60 && error("no convergence")
        J = ForwardDiff.jacobian(f,z); F = svd(Float64.(J)); it==1 && println("   singular values ",round.(F.S,sigdigits=3)); U = B.(F.U[:,1:r]); V = B.(F.V[:,1:r]); z -= V*lsqv(U'*J*V,U'*v)
    end
end
function main()
    setprecision(B,parse(Int,ARGS[4])); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])])); length(w)==39 && (p0 = w[24:39]; w = [w[1:23];p0[[1,7,9,10,11,12,13,15,16]]]); P = B.(precond(live(Float64.(w[1:23])))); n = 32
    k3,k4 = length(ARGS)>5 && ARGS[5]!="lin" ? parse.(B,ARGS[5:6]) : (B(1)/10,B(3)/20); ins(y) = [gp(y[1:6];k3=zero(y[1])+k3,k4=zero(y[1])+k4);y[7];zero(y[1]);y[8:9]]
    lin = ARGS[end]=="lin"; f(u) = (z = u[1:23]; [fl(z);lin ? B[] : P*raw4(z);zres(ins(u[24:32]),zdata(z[1:6]))]); u = newton(f,w[1:32],lin ? 27 : 31,"all"); z = u[1:23]; p = ins(u[24:32]); Qq = live(z); println("tree sums ",Float64.(P*raw4(z;Q=Qq)))
    A,b,cc,info = assemble(z,p); println(info); println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=4))
    d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 32 stages, order 18",lin ? " for linear problems only" : "","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=10 ? "0" : fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in [u;k3;k4]]," ")); end
end
main()
