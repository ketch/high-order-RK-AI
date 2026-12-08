# pool.jl SEED SECONDS OUT: real right ends p(10) with (g',nu')(6), x11', x12'
include("../sys13.jl"); using Random
rng = MersenneTwister(parse(Int,ARGS[1])); G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline("start14.txt")]]; t0 = time(); n = 0; io = open(ARGS[3],"a")
while time()-t0<parse(Float64,ARGS[2])
    for q in sample_gen(rng;G=G,ns=.6); maximum(abs,q)<6 || continue; R = genE3(q[1:10]); g = gnu(ker(R[2][7:10],6)); maximum(abs,g)<20 || continue; println(io,join([q[1:10];g;q[11:12]]," ")); global n += 1; end; flush(io)
end
println(n)
