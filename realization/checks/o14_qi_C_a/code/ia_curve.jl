# I-alpha source curve over Q from the own source equations (src.jl): Res_c(P, Q), its factorization,
# comparison with ChatGPT's curve (bb/ia.json, used only for comparison), and the global scale
# c = U/V from the two first signed maximal minors of the 11 x 12 matrix of degree-11 multiples.
# usage: julia ia_curve.jl IAJSON OUTDIR
include(joinpath(@__DIR__, "src.jl"))
iajson, outdir = ARGS[1], ARGS[2]
S, (Dv, Tv) = polynomial_ring(QQ, ["D", "T"])
Fr = fraction_field(S)
t0 = time()
s, be, n = ia_source(Fr(Dv), Fr(Tv))
println("s = ", s); println("beta = ", be)
for j in 0:2; println("n$j = ", n[j + 1]); end
P, Q = scale_polys(Fr(Dv), Fr(Tv), s, be, n)
function clear(v)
    l = reduce(lcm, [denominator(x) for x in v])
    [numerator(x * l) for x in v], l
end
Pc, lP = clear(P); Qc, lQ = clear(Q)
println("P denominator lcm: ", factor(lP), "; Q denominator lcm: ", factor(lQ))
println("deg_c P = 6 with leading coefficient ", Pc[7], "; deg_c Q = 7 with leading coefficient ", Qc[8])
Sc, c = polynomial_ring(S, "c")
Pp = sum(Pc[k] * c^(k - 1) for k in 1:7); Qp = sum(Qc[k] * c^(k - 1) for k in 1:8)
Res = resultant(Pp, Qp)
println("Res_c(P,Q): bidegree (", degree(Res, 1), ",", degree(Res, 2), "), ", round(time() - t0, digits = 1), " s")
fac = factor(Res)
println("unit ", unit(fac))
C = nothing
for (g, e) in fac
    bd = (degree(g, 1), degree(g, 2))
    println("  factor bidegree ", bd, " multiplicity ", e, length(g) <= 6 ? "  = $g" : "  ($(length(g)) terms)")
    if bd == (36, 18)
        global C = g
    end
end
@assert C !== nothing
# primitive integer form with positive leading coefficient
den = reduce(lcm, [denominator(x) for x in coefficients(C)])
Cz = C * den
g0 = reduce(gcd, [numerator(x) for x in coefficients(Cz)])
Cz = Cz * (1 // g0)
lcz = coeff(Cz, [36, 18])
lcz < 0 && (Cz = -Cz)
println("C primitive, number of terms ", length(Cz), ", max coefficient bits ", maximum(nbits(numerator(x)) for x in coefficients(Cz)))
# all other factors are guards
others = [g for (g, e) in fac if g != C]
println("other factors: ", others)
# compare with ChatGPT's curve
str = replace(strip(read(iajson, String)), "a" => "Dv", "b" => "Tv")   # curve string extracted from bb/ia.json
Cg = eval(Meta.parse(str))
q = Cz * coeff(Cg, [36, 18]) - Cg * coeff(Cz, [36, 18])
println("own C equals ChatGPT's curve up to a rational factor: ", iszero(q))
open(joinpath(outdir, "C_ia.txt"), "w") do io
    for (e, x) in zip(exponent_vectors(Cz), coefficients(Cz))
        println(io, e[1], " ", e[2], " ", numerator(x))
    end
end
# global scale: rows c^i P (i = 0..5) and c^i Q (i = 0..4), 12 columns c^0..c^11
rows = Vector{Vector{elem_type(S)}}()
for (row, cnt) in ((Pc, 6), (Qc, 5)), i in 0:(cnt - 1)
    r = [zero(S) for _ in 1:12]
    for k in 1:length(row); r[i + k] = row[k]; end
    push!(rows, r)
end
M = matrix(S, 11, 12, vcat([permutedims(r) for r in rows]...))
t1 = time()
V = det(M[:, 2:12])
U = -det(M[:, [1; 3:12]])
println("minors computed in ", round(time() - t1, digits = 1), " s")
G = gcd(U, V)
println("common content of U, V: ", factor(G))
U2 = divexact(U, G); V2 = divexact(V, G)
println("bidegrees after removing the content: U (", degree(U2, 1), ",", degree(U2, 2), "), V (", degree(V2, 1), ",", degree(V2, 2), ")")
# control: at (1009, 2, 802) U/V = 320
F = Nemo.Native.GF(1009)
ev(h) = evaluate(map_coefficients(x -> F(numerator(x)) // F(denominator(x)), h), [F(2), F(802)])
println("control (p,D,T) = (1009,2,802): V = ", ev(V2), ", U/V = ", ev(U2) // ev(V2))
open(joinpath(outdir, "UV_ia.txt"), "w") do io
    for (name, h) in (("U", U2), ("V", V2))
        for (e, x) in zip(exponent_vectors(h), coefficients(h))
            println(io, name, " ", e[1], " ", e[2], " ", x)
        end
    end
end
println("total ", round(time() - t0, digits = 1), " s")
