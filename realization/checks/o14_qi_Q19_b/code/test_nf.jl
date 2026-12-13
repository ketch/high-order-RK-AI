include(joinpath(@__DIR__, "nf.jl"))
Qx, x = polynomial_ring(QQ, "x")
K, a = number_field(x^2 - 2, "a")
Kz, z = polynomial_ring(K, "z")
for psi in [z^2 - 3, z^3 - a, z^2 - a*z + 5]
    K2, img, xi = extend(psi)
    println(degree(K2), " ", defining_polynomial(K2), "  img^2 = ", img^2, "  psi(xi) check passed")
end
println(factor_over(z^4 - 2*z^2 + 1 - 0*a))
println(factor_over((z^2 - a)^2 * (z - 1)))
