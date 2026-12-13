# Debug / cross-check of the A system for j: compare recurrence.md's 6x6 determinant with the determinant of the
# Jacobian of the original rows at the centre, and with variants of the row-1 coefficient of H.
ARGS_SAVE = copy(ARGS); empty!(ARGS); push!(ARGS, "none")
include(joinpath(@__DIR__, "recur.jl"))
Kj, aj = number_field(Qx([-3, 25, -39, 18]), "kj")
pr = profile("j", Kj, aj, Kj(1 // 2), (36 * aj^2 - 63 * aj + 45) * QQ(1, 17), (-252 * aj^2 + 492 * aj - 230) * QQ(1, 17))
pr = merge(pr, (tag = "j",))
S = pr.S; L = pr.L; U = pr.U
println("w0 = ", MDATA[3], "  (A = ", AJ, ")")
for (Lf, emb, yv, mu) in extend(pr.K, pr.Py)
    Lz, z = polynomial_ring(Lf, "z")
    Se = emb(S); Le = [emb(x) for x in L]; Ue = [[emb(x) for x in u] for u in U]
    G = sum(AJ[j] * yv^j * (j - Se) * Le[j] for j in 1:6)
    V(j, u) = (j * (1 + z) * u[j] - (j + 1) * u[j+1]) * inv(Le[j])
    function detA(h1)
        rows = Vector{Vector{typeof(z)}}()
        push!(rows, [(1 + z) * G - 2 * (1 - Se), z * (1 - Se), Lz(-1), h1,
                     (1 + z) * sum(AJ[i] * yv^i * Ue[end][i+1] for i in 1:6), (1 + z) * sum(AJ[i] * yv^i * Ue[1][i+1] for i in 1:6)])
        for j in 2:6
            push!(rows, [Jj(j, Se) * z - (Se + 2) * (j - Se), z * (j - Se), Lz(-1), j == 2 ? 2 * (1 + z) * inv(Le[2]) : zero(Lz),
                         V(j, Ue[end]), V(j, Ue[1])])
        end
        det(matrix(Lz, 6, 6, [rows[i][q] for i in 1:6 for q in 1:6]))
    end
    gd = directA(pr, Lf, emb, yv, Lz, z)
    println("direct det: degree ", degree(gd), ", z | gd: ", iszero(coeff(gd, 0)))
    for (name, h1) in [("md: -2", Lz(-2)), ("(1+z) A1 y - 2", (1 + z) * AJ[1] * yv - 2), ("(1+z) S - 2", (1 + z) * Se - 2)]
        g = detA(h1)
        gg = gcd(g, gd)
        qr = divrem(gd, g)
        println("variant $name: degree ", degree(g), "; gcd degree with direct ", degree(gg), "; proportional ", iszero(qr[2]) && degree(qr[1]) == 0)
        g1 = divexact(g, z)
        println("   roots: g/z squarefree ", degree(gcd(g1, derivative(g1))) == 0, ", degree ", degree(g1))
    end
    gd1 = iszero(coeff(gd, 0)) ? divexact(gd, z) : gd
    println("direct/z: degree ", degree(gd1), " squarefree ", degree(gcd(gd1, derivative(gd1))) == 0, " root -1: ", iszero(evaluate(gd1, Lf(-1))))
end
