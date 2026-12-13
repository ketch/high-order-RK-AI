# Exploration 3: the points (b,c) where W and the Y-leading coefficients of D, E, R1 vanish (over QQ).
include("parse.jl")
using Groebner
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
lcY(f) = (d = degree(f, 1); sum((cc * monomial(R, [0, e[2], e[3]]) for (cc, e) in zip(coefficients(f), exponent_vectors(f)) if e[1] == d)))
LD, LE, LR1 = lcY(D), lcY(E), lcY(R1)
for (n, f) in [("LD", LD), ("LE", LE), ("LR1", LR1), ("W", W)]
    fa = factor(f)
    println(n, ": ", [(string(k)[1:min(end,80)], v) for (k, v) in fa])
end
flush(stdout)
S, (cc, bb) = polynomial_ring(QQ, ["c", "b"]; internal_ordering=:lex)
tocb(f) = sum(QQ(co) * cc^e[2] * bb^e[3] for (co, e) in zip(coefficients(f), exponent_vectors(f)))
G = groebner([tocb(W), tocb(LD), tocb(LE)], ordering=Lex())
println("lex GB of <W,LD,LE> over QQ: ", length(G), " elements")
for g in G
    println("  ", string(g)[1:min(end,300)])
end
G2 = groebner([tocb(W), tocb(LD), tocb(LE), tocb(LR1)], ordering=Lex())
println("same with LR1 added: equal = ", G2 == G)
# factor the univariate element in b
ub = G[1]
println("univariate: ", factor(ub))
