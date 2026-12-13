# Exploration 7: points with c = infinity (w = 1/c), mod p; charts (Y, w, b) and (z, w, b).
include("parse.jl")
using Groebner
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D, E = P["W"], P["Ds"], P["Es"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
lcW = sum(cc * b^e[3] for (cc, e) in zip(coefficients(W), exponent_vectors(W)) if e[2] == 21)
Zb, x = polynomial_ring(ZZ, "x")
println("lc_c(W) factors: ", [(string(k), v) for (k, v) in factor(Zb([coeff(lcW, [0,0,i]) for i in 0:21]))])
p = parse(Int, ARGS[1])
Fp = Native.GF(ZZ(p))
Rw, (Yw, ww, bw) = polynomial_ring(Fp, ["Y", "w", "b"]; internal_ordering=:degrevlex)
Rzw, (zz, w2, b2) = polynomial_ring(Fp, ["z", "w", "b"]; internal_ordering=:degrevlex)
dY(f) = degree(f, 1); dc(f) = degree(f, 2)
function wchart(f)
    C = MPolyBuildCtx(Rw)
    for (co, e) in zip(coefficients(f), exponent_vectors(f)); push_term!(C, Fp(co), [e[1], dc(f) - e[2], e[3]]); end
    finish(C)
end
function zwchart(f)
    C = MPolyBuildCtx(Rzw)
    for (co, e) in zip(coefficients(f), exponent_vectors(f)); push_term!(C, Fp(co), [dY(f) - e[1], dc(f) - e[2], e[3]]); end
    finish(C)
end
println("Z-degrees (Y, c): W ", (dY(W), dc(W)), " D ", (dY(D), dc(D)), " E ", (dY(E), dc(E)), " R1 ", (dY(R1), dc(R1)))
function nstd(G)
    lms = [exponent_vector(leading_monomial(g), 1) for g in G]
    n = [minimum((e[i] for e in lms if all(e[j] == 0 for j in 1:3 if j != i)); init=typemax(Int)) for i in 1:3]
    any(==(typemax(Int)), n) && return -1
    cnt = 0
    for i in 0:n[1]-1, j in 0:n[2]-1, k in 0:n[3]-1
        any(e -> e[1] <= i && e[2] <= j && e[3] <= k, lms) || (cnt += 1)
    end
    cnt
end
Fw = [wchart(W), wchart(D), wchart(E), wchart(R1)]
for N in [1, 2, 4, 8, 16, 32, 64]
    G = groebner(vcat(Fw, [ww^N]))
    println("(Y,w) chart, + w^$N: dim ", nstd(G)); flush(stdout)
end
Fzw = [zwchart(W), zwchart(D), zwchart(E), zwchart(R1)]
for N in [1, 2, 4, 8, 16, 32]
    G = groebner(vcat(Fzw, [zz^N, w2^N]))
    println("(z,w) chart, + z^$N, w^$N: dim ", nstd(G)); flush(stdout)
end
