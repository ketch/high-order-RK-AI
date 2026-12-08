# Tableau of a solution (z 19, p 9, k3, k4).  build26.jl FILE LINE OUT BITS
include("assemble.jl")
function main()
    setprecision(B,parse(Int,ARGS[4])); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])]))
    z = newton(x->[fl(x);GG(x)],w[1:19],17,"live"); D = zdata(z[1:5]); q = newton(x->[zres(x[1:9],D);msq2(x[1:9],x[10:11])[1]],w[20:30],8,"left"); n = 26
    A,b,cc,info = assemble(z,q); println(info)
    println("nodes ",round.(Float64.(cc),digits=4)); println("diagonal ",round.(Float64.(diag(A)),digits=4)); println("b ",round.(Float64.(b),sigdigits=4)); isfile(ARGS[3]) && error("output file exists"); dg = floor(Int,precision(B)*.30103*.7); fs(x) = string(round(x,sigdigits=dg))
    open(ARGS[3],"w") do io; println(io,"# DIRK, 26 stages, order 16; lines: a i j value, b i value; c = A1"); for i in 1:n, j in 1:i; println(io,"a $i $j ",(i<=1 || A[i,j]==0) ? "0" : fs(A[i,j])); end; for i in 1:n; println(io,"b $i ",2<=i<=8 ? "0" : fs(b[i])); end; end
end
main()
