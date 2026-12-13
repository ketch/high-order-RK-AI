# Check A, task B1 (Q8): X = 7 is a simple root modulo 1009 of the degree-612 residual factor on k = 2X + 3
# (residual recomputed from the saved exact line norm H and the seven divisors with their orders).
using Nemo
Rl, X = polynomial_ring(QQ, "X")
H = Rl([QQ(parse(ZZRingElem, l)) for l in readlines(joinpath(@__DIR__, "..", "w", "H_line_k2X3.txt"))])
k = 2X + 3
delta = 6k*X^2 - 15k*X + 10k - 4X^3 + 9X^2 - 5X
# the other four divisors are recovered as the factors of H of the stated degrees
fl = factor(H)
println("factorization of H on the line (degree, multiplicity): ", sort([(degree(f), m) for (f, m) in fl]))
res = only([f for (f, m) in fl if degree(f) == 612])
F = GF(1009)
red(f) = sum(F(numerator(coeff(f, i)))*inv(F(denominator(coeff(f, i))))*gen(polynomial_ring(F, "X")[1])^i for i in 0:degree(f))
FX, Xf = polynomial_ring(F, "X")
rp = sum(F(numerator(coeff(res, i)))*inv(F(denominator(coeff(res, i))))*Xf^i for i in 0:degree(res))
println("degree mod p ", degree(rp), "; value at 7: ", evaluate(rp, F(7)), "; derivative at 7: ", evaluate(derivative(rp), F(7)))
