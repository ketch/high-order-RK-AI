# Check A, task B1 (Q7): exact exclusion of the small pencil orbits over the quadratic field (9k^2-23k+15 = 0,
# x = 5 - 3k, chart n = a A + P), for every pivot i: the ideal
#   (quad(k), f(a), E_i, P_i, Q_i, earlier raw pivots u_j (j < i), y c D u_i t_i (t_i - D u_i)(D - x u_i... ) - 1)
# in Q[y, c, D, a, k] is the unit ideal iff no admissible point (nonzero scale c, nonzero pivot, D, T != 0, D != T,
# D != x, T != x) on the orbit f(a) = 0 satisfies the pivot-i equations with a common scale.  Groebner.jl over Q.
# Positive control: the same ideal for the high orbit (degree 264) is NOT the unit ideal (it has scale solutions
# that fail only the opposite trace).  Run: julia quad_small_exact.jl PIVOT
include(joinpath(@__DIR__, "iib_common.jl"))
using Groebner
pivot = parse(Int, ARGS[1])
which = length(ARGS) > 1 ? ARGS[2] : "quad"
R, (y, w, c, D, a, k) = polynomial_ring(QQ, ["y", "w", "c", "D", "a", "k"])
quad = which == "quad" ? 9k^2 - 23k + 15 : which == "3/2" ? 2k - 3 : 6k - 5
x = which == "quad" ? 5 - 3k : which == "3/2" ? 2 + zero(k) : zero(k)
A_, P_, _, _, _ = opening_rows(k, x)
n = [a*A_[j] + P_[j] for j in 1:6]
M = rows36(n, D)
cofp(om) = cofactors3([M[j] for j in 1:4 if j != om]...)
cv = cofp(pivot + 1)
t, s0, b0, u = cv
E = sum(M[pivot + 1][i]*cv[i] for i in 1:4)
N = Nvector(n, D, t, s0, b0, u)
P, Q = scale_polys(N, D, t, s0, b0, u)
Pc = sum(P[i]*c^(i - 1) for i in 1:7); Qc = sum(Q[i]*c^(i - 1) for i in 1:8)
earlier = [cofp(j + 1)[4] for j in 0:pivot - 1]
guard = D*u*t*(t - D*u)*(D - x)*(t - x*u)       # node guards; c != 0 imposed in stage 2
redk(f) = divrem(f, [quad])[2]          # reduce modulo the quadratic in k (normal form)
base = [quad, redk(E), [redk(v) for v in earlier]...]
Qa, aq = polynomial_ring(QQ, "a")
toaq(str) = replace(replace(str, r"\bx\b" => "aq"), r"\ba\b" => "aq")
fname = which == "quad" ? "exceptional_r_quad_p$(pivot).txt" : "exceptional_r_" * replace(which, "/" => "_") * (pivot == 0 ? ".txt" : "_p$(pivot).txt")
lines = readlines(joinpath(@__DIR__, "..", "w", fname))
facs = [(parse(Int, split(l)[1]), Qa(eval(Meta.parse(toaq(join(split(l)[2:end], " ")))))) for l in lines]
isone_ideal(G) = length(G) == 1 && total_degree(G[1]) == 0
maxdeg = parse(Int, get(ENV, "MAXDEG", "100000"))
for (m, f) in sort(filter(z -> degree(z[2]) <= maxdeg, facs), by = z -> degree(z[2]))
    fa = sum(coeff(f, i)*a^i for i in 0:degree(f))
    t1 = time()
    # stage 0: the zero-dimensional node ideal (relation, orbit, cubic, earlier raw pivots); reduce the guard and the
    # c-coefficients of P, Q to normal forms modulo it before saturating (same ideal, smaller generators)
    G0 = groebner(vcat(base, [fa]), ordering = DegRevLex())
    if isone_ideal(G0)
        println("[X] ", which, " pivot ", pivot, ", orbit degree ", degree(f), ": no node at all")
        continue
    end
    nf(h) = normalform(G0, h, ordering = DegRevLex())
    gN = nf(redk(guard))
    PN = sum(nf(redk(P[i]))*c^(i - 1) for i in 1:7); QN = sum(nf(redk(Q[i]))*c^(i - 1) for i in 1:8)
    G1 = groebner(vcat(G0, [y*gN - 1]), ordering = DegRevLex())
    println("   stage 1 (admissible nodes): ", isone_ideal(G1) ? "none" : "basis of $(length(G1)) elements"); flush(stdout)
    dropQ = get(ENV, "DROP_Q", "0") == "1"       # positive control: without Q a scale root of P must survive
    G = isone_ideal(G1) ? G1 : groebner(vcat(G1, dropQ ? [PN, w*c - 1] : [PN, QN, w*c - 1]), ordering = DegRevLex())
    dropQ && print("[control, Q deleted] ")
    println("[X] ", which, " pivot ", pivot, ", orbit degree ", degree(f), " (multiplicity ", m, "): admissible solutions with a common scale: ",
            isone_ideal(G) ? "none (unit ideal)" : "EXIST (basis of " * string(length(G)) * " elements)", "  [", round(time() - t1, digits = 1), " s]")
    flush(stdout)
end
