using Nemo
F = GF(1009)
Fx, x = polynomial_ring(F, "x")
P = x^3 + x + 7
println(is_irreducible(P))
K, a = finite_field(P, "a")
println(K, " ", degree(K), " ", typeof(K))
Kx, y = polynomial_ring(K, "y")
Q = y^2 - a
println(factor(Q))
fl = factor(y^4 + a*y + 1)
for (g, e) in fl
    println(degree(g), " ", e)
    if degree(g) > 1
        L, b = finite_field(g, "b")
        println(L, " ", absolute_degree(L))
        M = matrix(L, [b 1; a b^2])
        println(rank(M))
        R, vars = polynomial_ring(L, ["c", "c0"])
        println((vars[1] + b)^2)
    end
end
println(roots(x^2 - 4))
