using Nemo
include(joinpath(@__DIR__, "defs.jl"))
include(joinpath(@__DIR__, "fibre.jl"))
p = 1000000007
Fp = Nemo.Native.GF(p)
y = [5, -2, 9, 4, -7]
for w in [2, 3, 17, 1234]
    t = @elapsed r = fibre(Fp, Fp(w), y)
    println("w=$w status=$(r.status) time=$(round(t,digits=3))")
end
t = @elapsed for w in 100:149; fibre(Fp, Fp(w), y); end
println("50 nodes: ", t)
