# Exploration 2: second eliminants r2 = Res_Y(E,R1), r2D = Res_Y(D,R1) mod p; univariate u_b, u_c mod p;
# common zeros of W and the Y-leading coefficients mod p; vdim of <F mod p> with Groebner.jl.
include("parse.jl")
using Groebner
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
p = parse(Int, ARGS[1])
Fp = Native.GF(ZZ(p))
Rp, (Yp, cp, bp) = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
Wp, Dp, Ep, R1p = red(W), red(D), red(E), red(R1)
# Y-leading coefficients (over ZZ), as polynomials in c, b
lcY(f) = (d = degree(f, 1); sum((cc * monomial(R, [0, e[2], e[3]]) for (cc, e) in zip(coefficients(f), exponent_vectors(f)) if e[1] == d)))
LD, LE, LR1 = lcY(D), lcY(E), lcY(R1)
println("Y-degrees D,E,R1: ", degree(D,1), " ", degree(E,1), " ", degree(R1,1)); flush(stdout)
for (nm, A) in [("E", Ep), ("D", Dp)]
    t = @elapsed r2 = resultant(A, R1p, 1)
    println("Res_Y($nm,R1) mod p: ", round(t, digits=2), " s, terms ", length(r2), " degs(c,b) ", degree(r2,2), " ", degree(r2,3)); flush(stdout)
    g = gcd(r2, Wp)
    println("   gcd with W: total degree ", total_degree(g)); flush(stdout)
    t = @elapsed ub = resultant(Wp, r2, 2)
    println("   u_b = Res_c(W,r2) mod p: ", round(t, digits=2), " s, deg_b ", degree(ub, 3)); flush(stdout)
    t = @elapsed uc = resultant(Wp, r2, 3)
    println("   u_c = Res_b(W,r2) mod p: ", round(t, digits=2), " s, deg_c ", degree(uc, 2)); flush(stdout)
end
# common zeros of W, LD, LE, LR1 mod p
t = @elapsed G = groebner([red(W), red(LD), red(LE), red(LR1)])
println("GB of <W, LD, LE, LR1> mod p: ", G, "  (", round(t, digits=2), " s)")
t = @elapsed G = groebner([red(W), red(LD), red(LE)])
println("GB of <W, LD, LE> mod p: number ", length(G), " LMs ", [leading_monomial(g) for g in G], "  (", round(t, digits=2), " s)")
flush(stdout)
# vdim of <F mod p>
t = @elapsed G = groebner([Wp, Dp, Ep, R1p])
lms = [exponent_vector(leading_monomial(g), 1) for g in G]
# count standard monomials (box bounded by pure powers)
function count_std(lms)
    nY = minimum(e[1] for e in lms if e[2] == 0 && e[3] == 0)
    nc = minimum(e[2] for e in lms if e[1] == 0 && e[3] == 0)
    nb = minimum(e[3] for e in lms if e[1] == 0 && e[2] == 0)
    cnt = 0
    for i in 0:nY-1, j in 0:nc-1, k in 0:nb-1
        any(e -> e[1] <= i && e[2] <= j && e[3] <= k, lms) || (cnt += 1)
    end
    cnt
end
println("GB of <F mod p>: ", length(G), " elements, ", round(t, digits=2), " s, standard monomials ", count_std(lms))
