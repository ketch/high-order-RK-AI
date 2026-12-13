# Exact structure of C_ab(a, .) over K = Q(a), a a root of psi: squarefree decomposition in K[b] (multiplicities of
# the fibre points), and the coefficients of the repeated-root part.  julia fibre_roots.jl spec.json psi_index
include("engine.jl")
using JSON
parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))
spec = JSON.parsefile(ARGS[1]); n = parse(Int, ARGS[2])
C = QP(spec["curve"]); nb = degs(C)[2]
Qt, T = polynomial_ring(QQ, "T")
psi = Qt([parseq(s) for s in spec["psis"][n]])
if degree(psi) == 1
    K = QQ; th = -coeff(psi, 0) // coeff(psi, 1)
else
    K, th = number_field(psi, "th")
end
Kb, b = polynomial_ring(K, "b")
cs = [zero(K) for _ in 0:nb]
for (i, j, nn, d) in C.t
    cs[j+1] += K(QQ(nn, d)) * th^i
end
Cb = Kb(cs)
println("[$(spec["name"]) psi $n] degree of C_ab(a, b) in b: $(degree(Cb)) (formal $nb)")
let g = Cb, m = 0
while degree(g) > 0
    gn = gcd(g, derivative(g))
    println("  roots of multiplicity > $m: polynomial of degree $(degree(g)); ", degree(g) <= 3 ? string(g * inv(leading_coefficient(g))) : "")
    g = gn; m += 1
end
end
