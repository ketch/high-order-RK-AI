# Check B, round 10: the identities modulo delta used for the "other pure" zeros (README step 5), with our own
# polynomials (setup10.jl): substitute k = K(X) = (4X^3 - 9X^2 + 5X)/(6X^2 - 15X + 10) (delta = 0) and check
#   n_j - X n_(j-1) = 0 (j = 2..6),  t(D) - X u(D) = 0,  sg(D) - 2 u(D) = 0 (identically in D),
#   u(X) = 0, du/dD(X) = 0, and record the beta numerator bb(D) at delta = 0.   [X]
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
B = build()
Qx, x = polynomial_ring(QQ, "x"); Fx = fraction_field(Qx); Fd, d = polynomial_ring(Fx, "d")
K = Fx(4x^3 - 9x^2 + 5x) // Fx(6x^2 - 15x + 10)
sub(p) = evaluate(p, [Fd(K), Fd(Fx(x)), d, zero(Fd)])
n = [sub(B.n[j]) for j in 1:6]
println("n_j - X n_(j-1) = 0 at delta = 0: ", [iszero(n[j] - Fd(Fx(x)) * n[j-1]) for j in 2:6])
t = sub(B.t); u = sub(B.u); sg = sub(B.sg); bb = sub(B.bb)
println("t - X u = 0: ", iszero(t - Fd(Fx(x)) * u), ";  sg - 2u = 0: ", iszero(sg - 2 * u))
println("u(D = X) = 0: ", iszero(evaluate(u, Fd(Fx(x)))), ";  u'(D = X) = 0: ", iszero(evaluate(derivative(u), Fd(Fx(x)))))
println("u at delta = 0 as a polynomial in D: ", u)
println("beta numerator bb at delta = 0 is zero: ", iszero(bb), " (README derives beta = 0 from a high row instead)")
println("n_1 at delta = 0: ", n[1])
