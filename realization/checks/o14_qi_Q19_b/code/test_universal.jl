include(joinpath(@__DIR__, "universal.jl"))
println("K checks: ", check_K())
m = cofactors()
println("cofactor term counts: ", [length(mi) for mi in m], " total degrees ", [total_degree(mi) for mi in m])
d6 = disc6()
println("disc6 terms ", length(d6), " degree ", total_degree(d6))
# D as polynomial in v (degree 60) -- only to test divisibility by v1^10 v5^5 at random lines
using Random
Random.seed!(1)
Rs, s = polynomial_ring(QQ, "s")
for I in [[1], [5], [1,2], [4,5], [1,2,3], [1,2,5], [1,4,5], [3,4,5], [1,2,3,4], [1,2,3,5], [1,2,4,5], [1,3,4,5], [2,3,4,5]]
    vals = [QQ(rand(-50:50)) + (i in I ? 0 : 0) for i in 1:5]
    vs = [ (i in I ? s : one(Rs)) * vals[i] for i in 1:5]
    ms = [evaluate(mi, vs) for mi in m]
    a = [Kend[i+1] * ms[i+1] for i in 0:6]
    D = evaluate(d6, a)
    o = 0; while coeff(D, o) == 0; o += 1; end
    ostar = o - 10 * (1 in I) - 5 * (5 in I)
    println("I = ", join(I), ": order of D = ", o, ", of D_* = ", ostar)
end
