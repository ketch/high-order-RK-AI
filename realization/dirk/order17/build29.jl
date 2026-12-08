# Tableau of a solution (z 22, p 9, k3, k4).  build29.jl FILE LINE OUT BITS [lin]     lin: linear problem only (tree equations not imposed)
include("newtE.jl"); include("assembleE.jl")
function main()
    setprecision(B,parse(Int,ARGS[4])); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])])); lin = length(ARGS)>4 && ARGS[5]=="lin"
    z = lin ? newton(fl,w[1:22],16,"live") : (P = B.(precond(live(Float64.(w[1:22])))); newton(x->[fl(x);P*raw7(x)],w[1:22],22,"live")); D = zdata(z[1:5]); q = newton(x->[zres(x[1:9],D);msq2(x[1:9],x[10:11])[1]],w[23:33],8,"left"); n = 29
    Q = live(z); println("tree equations ",Float64.(GG(z;Q=Q))); println("R_k T ",Float64.((Q.R*(Q.tr./Q.eta))[[1;9:15]])," numerator at the equal nodes ",Float64(Q.eq))
    A,b,cc,info = assemble(z,q); println(info)
    println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=4)); d = sort([(Float64(abs(cc[i]-cc[j])),i,j) for i in 1:n for j in i+1:n]); println("closest nodes ",d[1:4]); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 29 stages, ",lin ? "order 17 for linear problems only" : "order 17","; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=8 ? "0" : fs(b[i])); end; end
    open(ARGS[3]*".par","w") do io; println(io,join([fs(x) for x in [z;q]]," ")); end
end
main()
