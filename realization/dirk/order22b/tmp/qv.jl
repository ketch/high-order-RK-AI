# qv.jl IN LINES.. : natDD with printout from candidates (z (45) | number)
using Random, Printf; rng = MersenneTwister(1); include("../dbl22.jl"); BLAS.set_num_threads(1); L = readlines(ARGS[1])
for l in (length(ARGS)>1 ? parse.(Int,ARGS[2:end]) : eachindex(L)); z = parse.(Float64,split(L[l])[1:45]); WHY .= 0; println("== ",l); r = natDD(DD.(z);good=goodfrom(z),tmax=40.,pr=true); println("  |c| ",r[2]," it ",r[3]," rejected ",WHY); Q = lv(r[1]); e = f64([Q.b1;Q.eta]); println("  |b| ",extrema(abs.(e))," merit ",merit(r[1])," sep ",sep(alln(Q))," D ",dis(f64(r[1]))); flush(stdout); end
