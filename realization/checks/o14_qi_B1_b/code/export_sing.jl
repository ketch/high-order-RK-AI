# Export the own opening moments and the coefficients of E (in D) to Singular syntax: work/defs.sing
include(joinpath(@__DIR__, "setup.jl"))
S = build_source()
sg(p) = replace(string(p), "//" => "/")
open("work/defs.sing", "w") do io
    for j in 1:6
        println(io, "poly n$j = ", sg(S.n[j]), ";")
    end
    for j in 1:5
        println(io, "poly F$j = ", sg(S.F[j]), ";")
    end
    println(io, "poly dl = ", sg(S.delta), ";")
    for i in 0:3
        println(io, "poly E$i = ", sg(coeff(S.E, [3], [i])), ";")
    end
end
println("ok")
