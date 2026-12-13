# Check A, task B1 (Q7): on the ordinary II-beta chart,
#  (a) the cubic E(D) is nonzero at every admissible opening shape;
#  (b) the 4 x 4 matrix of rows 3..6 (columns T, s, beta, 1) never has rank <= 2 at an admissible point;
#  (c) zero normalized double node D = 0 and zero simple node T = 0: the base loci.
# Method (own, different from ChatGPT's resultant projections): Groebner bases over Q (Groebner.jl, F4 with
# multi-modular lifting and its own correctness check) with Rabinowitsch saturation by the opening guards, then
# radical-membership tests for the quartic opening vector q (rank-deficient opening).
# "Admissible": k (k-1) != 0, X != 0 (rank content r = X^2 k^7 (k-1)^3), pure-direction factor delta != 0,
# quartic vector q != 0.  Run: julia ordinary_rank_own.jl PART   (PART = cubic | rank2 | zeroD | zeroT)
include(joinpath(@__DIR__, "iib_common.jl"))
using Groebner

part = ARGS[1]
Rk, (y, w, D, X, k) = polynomial_ring(QQ, ["y", "w", "D", "X", "k"])   # lex: y > w > D > X > k
n, e, p = ordinary_moments(k, X)
g = reduce(gcd, n); n = [divexact(v, g) for v in n]
delta = 6k*X^2 - 15k*X + 10k - 4X^3 + 9X^2 - 5X
guard = k*(k - 1)*X*delta
coefD(f, i) = coeff(f, [3], [i])
degD(f) = degree(f, 3)

# quartic opening vector q (signed 3 x 3 minors of the first four columns of rows F, N, NJ on V_5, content removed)
F = [k^j - k^3*(6k^2 - 15k + 10) for j in 1:5]
NJ = [n[j + 1]*QQ(1, j + 1) for j in 1:5]
S4 = [F[1:4], n[1:4], NJ[1:4]]
qraw = [(-1)^(i + 1)*det3([S4[1][j] for j in 1:4 if j != i], [S4[2][j] for j in 1:4 if j != i], [S4[3][j] for j in 1:4 if j != i]) for i in 1:4]
rc = reduce(gcd, qraw)
q = [divexact(v, rc) for v in qraw]
println("rank content r = ", factor(rc))

isone_ideal(G) = length(G) == 1 && total_degree(G[1]) == 0
sat(I, h) = vcat(I, [y*h - 1])
function report(I, label)
    t1 = time()
    G = groebner(sat(I, guard), ordering = DegRevLex())
    println(label, ": Groebner basis of the guarded ideal has ", length(G), " elements (", round(time() - t1, digits = 1), " s)",
            isone_ideal(G) ? "; it is the unit ideal (no admissible point)" : "")
    isone_ideal(G) && return G
    # radical membership of each q_i: V(I) inside V(q) ?
    inV = Bool[]
    for qi in q
        Gi = groebner(vcat(G, [w*qi - 1]), ordering = DegRevLex())
        push!(inV, isone_ideal(Gi))
    end
    println(label, ": every remaining point has q = 0 (rank-deficient opening): ", all(inV), " ", inV)
    return G
end

if part == "cubic"
    M = rows36(n, D)
    Eraw = det4(M)
    cE = reduce(gcd, [coefD(Eraw, i) for i in 0:3])
    println("content of the cubic: ", factor(cE))
    E = divexact(Eraw, cE)
    G = report([coefD(E, i) for i in 0:3], "(a) all four coefficients of E vanish")
    if !isone_ideal(G)
        Gl = groebner(G, ordering = Lex())
        println("lex basis (elements free of y, w): ", [string(f)[1:min(200, end)] for f in Gl if degree(f, 1) == 0 && degree(f, 2) == 0])
        # positive controls of the radical-membership test: k does not vanish at the remaining points (expect false),
        # the product of the two shape factors does (expect true)
        ctl1 = isone_ideal(groebner(vcat(G, [w*k - 1]), ordering = DegRevLex()))
        ctl2 = isone_ideal(groebner(vcat(G, [w*(18k^3 - 39k^2 + 25k - 3)*(6k^2 - 15k + 10) - 1]), ordering = DegRevLex()))
        println("controls: k vanishes on all remaining points: ", ctl1, " (expected false); ",
                "(18k^3-39k^2+25k-3)(6k^2-15k+10) vanishes there: ", ctl2, " (expected true)")
    end
elseif part == "rank2"
    M = rows36(n, D)
    mins = minors3(M)
    cm = reduce(gcd, mins)
    println("common content of the 16 minors: ", factor(cm))
    mins = [divexact(v, cm) for v in mins if v != 0]
    G = report(mins, "(b) all 3x3 minors of rows 3..6 vanish")
    if !isone_ideal(G)
        Gl = groebner(G, ordering = Lex())
        println("lex basis (elements free of y, w): ", [string(f)[1:min(300, end)] for f in Gl if degree(f, 1) == 0 && degree(f, 2) == 0])
        # do the remaining points have D = 0 or D = X ?
        println("remaining points all have D(D - X) = 0: ", isone_ideal(groebner(vcat(G, [w*D*(D - X) - 1]), ordering = DegRevLex())))
    end
elseif part == "zeroD"
    rows = Vector{Vector{typeof(k)}}()
    for j in 2:6          # D = 0: coefficients of (T, s, beta, 1)
        push!(rows, [-j*(j + 1)*n[j - 1], -(j + 1)*n[j], -n[j], (j + 1)*(j + 2)*n[j]])
    end
    m4 = [det4([rows[i] for i in 1:5 if i != o]) for o in 1:5]
    cm = reduce(gcd, m4)
    println("content of the five 4x4 minors: ", factor(cm))
    G = report([divexact(v, cm) for v in m4], "(c) D = 0: five-row system has an affine-rank solution")
    Gl = groebner(G, ordering = Lex())
    base = [f for f in Gl if degree(f, 1) == 0 && degree(f, 2) == 0]
    println("lex basis without y, w: ", length(base), " elements; degrees in (k, X): ", [(degree(f, 5), degree(f, 4)) for f in base])
    for f in base
        if degree(f, 3) == 0 && degree(f, 4) == 0
            println("  univariate in k: factors ", [(degree(p_, 5), m_) for (p_, m_) in factor(f)])
        end
    end
    open(joinpath(@__DIR__, "..", "w", "zeroD_lex.txt"), "w") do io
        for f in Gl; println(io, f); end
    end
elseif part == "zeroT"
    rows = Vector{Vector{typeof(k)}}()
    for j in 2:6          # T = 0: columns (D, R = D s, s, beta, 1)
        push!(rows, [-j*(j + 1)*n[j - 1], j*n[j - 1], -(j + 1)*n[j], -n[j], (j + 1)*(j + 2)*n[j]])
    end
    Mm = matrix(Rk, 5, 5, [rows[i][j] for i in 1:5 for j in 1:5])
    d5 = det(Mm)
    eqs = [d5]
    for o in 1:5
        sub = [rows[i] for i in 1:5 if i != o]
        v = [(-1)^(c_ + 1)*det(matrix(Rk, 4, 4, [sub[i][j] for i in 1:4 for j in 1:5 if j != c_])) for c_ in 1:5]
        push!(eqs, v[2]*v[5] - v[1]*v[3])       # v_R v_1 - v_D v_s
    end
    eqs = [f for f in eqs if f != 0]
    cm = reduce(gcd, eqs)
    println("content of the T = 0 equations: ", factor(cm))
    G = report([divexact(f, cm) for f in eqs], "(c) T = 0: five-column system with R = D s")
    Gl = groebner(G, ordering = Lex())
    base = [f for f in Gl if degree(f, 1) == 0 && degree(f, 2) == 0]
    println("lex basis without y, w: ", length(base), " elements; degrees in (k, X): ", [(degree(f, 5), degree(f, 4)) for f in base])
    for f in base
        if degree(f, 3) == 0 && degree(f, 4) == 0
            println("  univariate in k: factors ", [(degree(p_, 5), m_) for (p_, m_) in factor(f)])
        end
    end
    open(joinpath(@__DIR__, "..", "w", "zeroT_lex.txt"), "w") do io
        for f in Gl; println(io, f); end
    end
end
