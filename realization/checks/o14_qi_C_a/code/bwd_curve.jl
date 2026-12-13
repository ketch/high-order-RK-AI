# Q16/Q17: own I-beta / II-alpha source curve C(a, D) from src.jl (backward chart), its comparison with
# ChatGPT's table (first form of the round-5 source table, used only for comparison), and the degree
# data used in round 6: bidegrees of the moments n_1..n_6 after removing their common content and of the
# primitive numerator and denominator of T.
# usage: julia bwd_curve.jl STATE TABLE OUTDIR
include(joinpath(@__DIR__, "src.jl"))
state = Symbol(ARGS[1]); table = ARGS[2]; outdir = ARGS[3]
S, (av, Dv) = polynomial_ring(QQ, ["a", "D"])
Fr = fraction_field(S)
t0 = time()
T, s, be, n, v = bwd_source(state, Fr(av), Fr(Dv))
bd(h) = (degree(h, 1), degree(h, 2))
println(state, ": cofactors (t, s0, b0, e) bidegrees ", [bd(numerator(x)) for x in v])
println("T = t/u: primitive numerator bidegree ", bd(numerator(T)), ", denominator bidegree ", bd(denominator(T)))
println("  numerator factors ", [(bd(g), e) for (g, e) in factor(numerator(T))])
println("  denominator factors ", [(bd(g), e) for (g, e) in factor(denominator(T))])
# moments n_1..n_6 over a common denominator, common content removed
l = reduce(lcm, [denominator(n[j + 1]) for j in 1:6])
nums = [numerator(n[j + 1] * l) for j in 1:6]
g = reduce(gcd, nums)
nums = [divexact(x, g) for x in nums]
println("moments n_1..n_6 after removing the common content: bidegrees ", [bd(x) for x in nums], ", max ", (maximum(bd(x)[1] for x in nums), maximum(bd(x)[2] for x in nums)))
P, Q = scale_polys(Fr(Dv), T, s, be, n)
lP = reduce(lcm, [denominator(x) for x in P]); lQ = reduce(lcm, [denominator(x) for x in Q])
Pc = [numerator(x * lP) for x in P]; Qc = [numerator(x * lQ) for x in Q]
println("scale rows: P coefficient bidegrees ", [bd(x) for x in Pc])
println("            Q coefficient bidegrees ", [bd(x) for x in Qc])
open(joinpath(outdir, "PQ_$(state).txt"), "w") do io
    for (name, row) in (("P", Pc), ("Q", Qc)), k in 1:length(row)
        for (e, x) in zip(exponent_vectors(row[k]), coefficients(row[k]))
            println(io, name, " ", k - 1, " ", e[1], " ", e[2], " ", x)
        end
    end
end
Sc, c = polynomial_ring(S, "c")
Pp = sum(Pc[k] * c^(k - 1) for k in 1:7); Qp = sum(Qc[k] * c^(k - 1) for k in 1:8)
t1 = time()
Res = resultant(Pp, Qp)
println("Res_c(P,Q): bidegree ", bd(Res), " in ", round(time() - t1, digits = 1), " s")
fac = factor(Res)
C = nothing
for (h, e) in fac
    println("  factor bidegree ", bd(h), " multiplicity ", e, length(h) <= 8 ? "  = $h" : "  ($(length(h)) terms)")
    bd(h) == (90, 54) && (global C = h)
end
den = reduce(lcm, [denominator(x) for x in coefficients(C)])
Cz = C * den
g0 = reduce(gcd, [numerator(x) for x in coefficients(Cz)])
Cz = Cz * (1 // g0)
coeff(Cz, [90, 54]) < 0 && (Cz = -Cz)
println("C: ", length(Cz), " terms, max coefficient bits ", maximum(nbits(numerator(x)) for x in coefficients(Cz)))
open(joinpath(outdir, "C_$(state).txt"), "w") do io
    for (e, x) in zip(exponent_vectors(Cz), coefficients(Cz))
        println(io, e[1], " ", e[2], " ", numerator(x))
    end
end
# compare with the table (first form): line 1 = number of terms, then "i j num den"
lines = readlines(table)
nt = parse(Int, lines[1])
Ct = zero(S)
for k in 2:(nt + 1)
    w = split(lines[k])
    global Ct += QQ(parse(BigInt, w[3]), parse(BigInt, w[4])) * av^parse(Int, w[1]) * Dv^parse(Int, w[2])
end
q = Cz * coeff(Ct, [90, 54]) - Ct * coeff(Cz, [90, 54])
println("own C equals the table's first form up to a rational factor: ", iszero(q))
println("total ", round(time() - t0, digits = 1), " s")
