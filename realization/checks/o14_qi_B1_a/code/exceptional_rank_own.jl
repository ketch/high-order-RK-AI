# Check A, task B1 (Q7): on the exceptional II-beta pencils (chart n = a A + P; the reciprocal chart differs only by
# a -> 1/a, and [u:v] = [1:0] is the excluded pure direction; the conditions below are homogeneous in [u:v]):
#  (i) the cubic E(D) is not identically zero at any admissible pencil point;
#  (ii) the 4 x 4 matrix of rows 3..6 never has rank <= 2 at an admissible point.
# Admissible: opening quartic vector q != 0 (signed minors of the first four columns of F, N, NJ, content removed).
# Groebner bases over Q (Groebner.jl); the quadratic field is handled by keeping k as a variable with its relation.
include(joinpath(@__DIR__, "iib_common.jl"))
using Groebner
Rk, (y, w, D, a, k) = polynomial_ring(QQ, ["y", "w", "D", "a", "k"])
isone_ideal(G) = length(G) == 1 && total_degree(G[1]) == 0
gb(I) = groebner(I, ordering = DegRevLex())
for which in ("5/6", "3/2", "quad")
    rel = which == "5/6" ? [6k - 5] : which == "3/2" ? [2k - 3] : [9k^2 - 23k + 15]
    x = which == "5/6" ? zero(k) : which == "3/2" ? 2 + zero(k) : 5 - 3k
    A_, P_, e_, p_, F = opening_rows(k, x)
    n = [a*A_[j] + P_[j] for j in 1:6]
    S4 = [F[1:4], n[1:4], [n[j + 1]*QQ(1, j + 1) for j in 1:4]]
    qraw = [(-1)^(i + 1)*det3([S4[1][j] for j in 1:4 if j != i], [S4[2][j] for j in 1:4 if j != i], [S4[3][j] for j in 1:4 if j != i]) for i in 1:4]
    M = rows36(n, D)
    Eraw = det4(M)
    Ec = [coeff(Eraw, [3], [i]) for i in 0:3]
    # (i)
    G = gb(vcat(Ec, rel))
    qz = isone_ideal(G) ? true : all(isone_ideal(gb(vcat(G, [w*qi - 1]))) for qi in qraw)
    println("[X] ", which, ": all coefficients of E vanish only where the opening vector q vanishes: ", qz,
            isone_ideal(G) ? " (no such point at all)" : "")
    # (ii)
    mins = [f for f in minors3(M) if f != 0]
    G2 = gb(vcat(mins, rel))
    qz2 = isone_ideal(G2) ? true : all(isone_ideal(gb(vcat(G2, [w*qi - 1]))) for qi in qraw)
    println("[X] ", which, ": rank <= 2 of rows 3..6 only where q = 0: ", qz2, isone_ideal(G2) ? " (no such point at all)" : "")
    if !qz2
        G3 = gb(vcat(G2, [y*(D - x) - 1]))
        println("    after excluding D = x: ", isone_ideal(G3) ? "no point" : "points remain")
    end
end
