# Contents, degrees and basic identities of the own II-beta source polynomials (setup.jl). Output: logs/inspect_source.log
include(joinpath(@__DIR__, "setup.jl"))
S = build_source()
k, X, D, c = kk, XX, DD, cc
println("content of raw moments: ", factor(S.gn))
println("content of raw cofactors (rows 4,5,6): ", factor(S.gcof))
println("D-content of u*row3: ", factor(S.gE))
println("moments n_j: total (k,X) degrees ", [totdeg_kX(x) for x in S.n])
for (nm, p) in [("t", S.t), ("s0", S.s0), ("b0", S.b0), ("u", S.u), ("E", S.E), ("P", S.P), ("Q", S.Q)]
    println(rpad(nm, 3), " total (k,X) degree ", totdeg_kX(p), ", degrees in (k,X,D,c) ", degs(p))
end
# E versus the 4x4 determinant of rows 3..6
M4 = rows3to6(S.n, D)
d4 = det(matrix(QR, M4))
q, r = divrem(d4, S.E)
println("det(rows 3..6 augmented) / E: remainder zero = ", iszero(r), ", quotient = ", factor(q))
# degrees after the generic line substitution k = m X + b are the total (k,X) degrees (printed above)
# pure direction: e = -X^2 delta / 120
println("e == -X^2 delta/120: ", S.e == -X^2 * S.delta * QQ(1, 120))
# factor n_6 and the coefficients of E in D
println("n_6 = ", factor(S.n[6]))
println("E(D=0) = ", factor(evaluate(S.E, [3], [zero(QR)])))
println("lc_D(E) = ", factor(coeff(S.E, [3], [3])))
