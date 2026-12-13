# Weighted degree bounds from the exact supports (formal-degree Sylvester determinants):
#   r   = det Syl_Y(D, R1; 3, 18):   wt(r)   <= 18 wt(D) + 3 wt(R1) - 54 w_Y
#   u_b = det Syl_c(W, r; 21, 228):  wt(u_b) <= 228 wt(W) + 21 wt(r) - 21*228 w_c
#   u_c = det Syl_b(W, r; 21, 258):  wt(u_c) <= 258 wt(W) + 21 wt(r) - 21*258 w_b
# (every term of a Sylvester determinant with formal degrees m, n has weight <= n A + m B - m n w_v).
include("parse.jl")
const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D = P["W"], P["Ds"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
@assert degree(D, 1) == 3 && degree(R1, 1) == 18 && degree(W, 1) <= 0 && degree(W, 2) == 21
wt(f, w) = maximum(sum(Rational{BigInt}.(e) .* w) for e in exponent_vectors(f))
wr(w) = 18 * wt(D, w) + 3 * wt(R1, w) - 54 * w[1]
for wY in [-2//1, -1//1, -1//2, 0//1, 1//2, 1//1]
    println("deg_c r <= ", wr([wY, 1//1, 0//1]), "   (weights Y, c, b = ", (wY, 1, 0), ")")
end
for wY in [-2//1, -1//1, -1//2, 0//1, 1//2, 1//1]
    println("deg_b r <= ", wr([wY, 0//1, 1//1]), "   (weights Y, c, b = ", (wY, 0, 1), ")")
end
w = [-1//1, -1//1, 1//1]
println("deg_b u_b <= ", 228 * wt(W, w) + 21 * wr(w) - 21 * 228 * w[2], "   (weights ", Tuple(w), ")")
w = [0//1, 1//1, 0//1]
println("deg_c u_c <= ", 258 * wt(W, w) + 21 * wr(w) - 21 * 258 * w[3], "   (u_c = det Syl_b(W, r; 21, 258), weights ", Tuple(w), ")")
