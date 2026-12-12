# print the roots in F_p of the eliminant (ascending integer coefficients)
using Nemo
p = parse(Int, ARGS[1]); F = GF(p); R, x = polynomial_ring(F, "D")
co = [parse(BigInt, strip(l)) for l in eachline(ARGS[2]) if !isempty(strip(l))]
f = sum(F(co[i]) * x^(i - 1) for i in 1:length(co))
for (g, e) in factor(f)
    degree(g) == 1 && println("root ", lift(ZZ, -coeff(g, 0) * inv(coeff(g, 1))), " multiplicity ", e)
end
