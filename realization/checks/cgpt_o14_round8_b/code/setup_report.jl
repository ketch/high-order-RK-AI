include(joinpath(@__DIR__, "setup.jl"))
S = build()
println("w0 = ", S.w0)
println("content of moments: ", S.gn)
println("n degrees (k,X): ", [degs(x)[1:2] for x in S.n])
println("cofactor content: ", factor(S.gc))
for (nm, p) in [("t", S.t), ("sg", S.sg), ("bb", S.bb), ("u", S.u)]
    println(nm, " degs (k,X,D,c) ", degs(p), " terms ", length(p))
end
for (nm, p, g) in [("E", S.E, S.gE), ("P", S.P, S.gP), ("Q", S.Q, S.gQ)]
    println(nm, " degs ", degs(p), " content ", factor(g))
    q = divexact(p, g)
    println("   primitive degs ", degs(q), " terms ", length(q))
end
