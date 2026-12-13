# Check A, task B1 (Q7): zero normalized nodes on the exceptional II-beta pencils (chart n = a A + P; the pure
# direction is excluded separately and the conditions are homogeneous in [u:v]).  D = 0: the five rows j = 2..6
# in (T, s, beta, 1) must have all 4 x 4 minors zero; T = 0: five rows in (D, R = Ds, s, beta, 1), determinant zero
# and v_R v_1 - v_D v_s = 0 for every four-row cofactor vector v.  Groebner bases over Q with the defining relation
# of k; remaining points tested for q = 0 (rank-deficient opening).
include(joinpath(@__DIR__, "iib_common.jl"))
using Groebner
Rk, (y, w, a, k) = polynomial_ring(QQ, ["y", "w", "a", "k"])
isone_ideal(G) = length(G) == 1 && total_degree(G[1]) == 0
gb(I) = groebner(I, ordering = DegRevLex())
for which in ("5/6", "3/2", "quad")
    rel = which == "5/6" ? [6k - 5] : which == "3/2" ? [2k - 3] : [9k^2 - 23k + 15]
    x = which == "5/6" ? zero(k) : which == "3/2" ? 2 + zero(k) : 5 - 3k
    A_, P_, _, _, F = opening_rows(k, x)
    n = [a*A_[j] + P_[j] for j in 1:6]
    S4 = [F[1:4], n[1:4], [n[j + 1]*QQ(1, j + 1) for j in 1:4]]
    qraw = [(-1)^(i + 1)*det3([S4[1][j] for j in 1:4 if j != i], [S4[2][j] for j in 1:4 if j != i], [S4[3][j] for j in 1:4 if j != i]) for i in 1:4]
    for node in ("D", "T")
        rows = []
        for j in 2:6
            if node == "D"
                push!(rows, [-j*(j + 1)*n[j - 1], -(j + 1)*n[j], -n[j], (j + 1)*(j + 2)*n[j]])
            else
                push!(rows, [-j*(j + 1)*n[j - 1], j*n[j - 1], -(j + 1)*n[j], -n[j], (j + 1)*(j + 2)*n[j]])
            end
        end
        if node == "D"
            eqs = [det4([rows[i] for i in 1:5 if i != o]) for o in 1:5]
        else
            eqs = [det(matrix(Rk, 5, 5, [rows[i][j] for i in 1:5 for j in 1:5]))]
            for o in 1:5
                sub = [rows[i] for i in 1:5 if i != o]
                v = [(-1)^(c_ + 1)*det(matrix(Rk, 4, 4, [sub[i][j] for i in 1:4 for j in 1:5 if j != c_])) for c_ in 1:5]
                push!(eqs, v[2]*v[5] - v[1]*v[3])
            end
        end
        eqs = [f for f in eqs if f != 0]
        G = gb(vcat(eqs, rel))
        qz = isone_ideal(G) ? true : all(isone_ideal(gb(vcat(G, [w*qi - 1]))) for qi in qraw)
        println("[X] ", which, ", ", node, " = 0: ", isone_ideal(G) ? "no point at all" :
                (qz ? "points only where q = 0 (rank-deficient opening)" : "ADMISSIBLE POINTS REMAIN"))
    end
end
