# Step A: the I-alpha source curve C(D,T) from our own equations.
# usage: julia curve.jl <prime or 0 for QQ> <outfile> [ia.json path for comparison]
include(joinpath(@__DIR__, "iacore.jl"))

p = parse(Int, ARGS[1])
outf = ARGS[2]
iajson = length(ARGS) >= 3 ? ARGS[3] : ""
K0 = p == 0 ? QQ : Nemo.Native.GF(p)
S, (Dv, Tv) = polynomial_ring(K0, ["D", "T"])
Fr = fraction_field(S)
md = moment_data()
t0 = time()
s, be, n = ia_source(Fr(Dv), Fr(Tv))
println("s = ", s)
println("beta = ", be)
for j in 0:2
    println("n$j = ", n[j])
end
# check all recurrence rows 2..6 hold identically
println("rows 2..6 residuals zero: ", all(j -> iszero(rowres(j, Fr(Dv), Fr(Tv), s, be, n)), 2:6))
P, Q = scale_polys(Fr(Dv), Fr(Tv), s, be, n, md)
function clear(v)
    l = reduce(lcm, [denominator(x) for x in v])
    [numerator(x * l) for x in v], l
end
Pc, lP = clear(P); Qc, lQ = clear(Q)
println("P denominators lcm: ", factor(lP))
println("Q denominators lcm: ", factor(lQ))
println("deg_c P = ", length(ptrim(P)) - 1, ", leading ", P[end], "; deg_c Q = ", length(ptrim(Q)) - 1, ", leading ", Q[end])
Sc, c = polynomial_ring(S, "c")
Pp = sum(Pc[k] * c^(k - 1) for k in 1:length(Pc))
Qp = sum(Qc[k] * c^(k - 1) for k in 1:length(Qc))
Res = resultant(Pp, Qp)
println("resultant computed in ", round(time() - t0, digits = 1), " s; degrees (D,T) = ", degree(Res, 1), ", ", degree(Res, 2))
fac = factor(Res)
println("unit: ", unit(fac))
mov = nothing
for (g, e) in fac
    dd = (degree(g, 1), degree(g, 2))
    println("factor bidegree ", dd, " multiplicity ", e, (length(g) <= 12 ? "  = $(g)" : "  (terms $(length(g)))"))
    if dd[1] > 4 && dd[2] > 4
        global mov = g
    end
end
# write the big factor as list of (i, j, coeff) for D^i T^j
open(outf, "w") do io
    for (cf, ex) in zip(coefficients(mov), exponent_vectors(mov))
        println(io, ex[1], " ", ex[2], " ", cf)
    end
end
println("moving factor bidegree (", degree(mov, 1), ",", degree(mov, 2), ") written to ", outf)
# comparison with the strings extracted from ia.json (a = D, b = T); file lines name|num|den
if iajson != ""
    Sab, (a, b) = polynomial_ring(K0, ["a", "b"])
    function pp(sx)
        sx = replace(replace(sx, " - " => " + -"), " " => "")
        H = zero(Sab)
        for tm in split(sx, "+")
            isempty(tm) && continue
            sg = 1
            if startswith(tm, "-")
                sg = -1; tm = tm[2:end]
            end
            cf = BigInt(1); ia = 0; ib = 0
            for q in split(tm, "*")
                if startswith(q, "a")
                    ia = occursin("^", q) ? parse(Int, split(q, "^")[2]) : 1
                elseif startswith(q, "b")
                    ib = occursin("^", q) ? parse(Int, split(q, "^")[2]) : 1
                else
                    cf = parse(BigInt, q)
                end
            end
            H += K0(sg * cf) * a^ia * b^ib
        end
        evaluate(H, [Dv, Tv])
    end
    data = Dict{String,Any}()
    for ln in eachline(iajson)
        nm, num, den = split(ln, "|")
        data[nm] = Fr(pp(num)) // Fr(pp(den))
    end
    Gm = numerator(data["curve"])
    lcB = leading_coefficient(mov); lcG = leading_coefficient(Gm)
    println("ia.json curve bidegree (", degree(Gm, 1), ",", degree(Gm, 2), "); equal to ours up to a scalar: ", iszero(lcG * mov - lcB * Gm))
    println("s agrees with ia.json: ", data["s"] == s)
    println("beta agrees with ia.json: ", data["beta"] == be)
    println("n0..n6 agree with ia.json: ", [data["n$j"] == n[j] for j in 0:6])
end
