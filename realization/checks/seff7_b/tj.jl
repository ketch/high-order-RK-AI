# Test of eobj.jl: residual at stored methods (z vectors from make_z.py). Usage: julia tj.jl tables.json z.txt
include(joinpath(@__DIR__, "eobj.jl"))
Tb = load(ARGS[1])
z = [parse(Float64, l) for l in readlines(ARGS[2]) if !isempty(strip(l))]
r = zeros(length(Tb.tm)); resid!(r, z, Tb, nothing)
println(ARGS[2], " max gamma*|residual| = ", maximum(abs, r))
zb = [parse(BigFloat, l) for l in readlines(ARGS[2]) if !isempty(strip(l))]
setprecision(BigFloat, 480)
zb = [parse(BigFloat, l) for l in readlines(ARGS[2]) if !isempty(strip(l))]
rb = zeros(BigFloat, length(Tb.tm)); resid!(rb, zb, Tb, nothing)
println(ARGS[2], " BigFloat max gamma*|residual| = ", Float64(maximum(abs, rb)))
