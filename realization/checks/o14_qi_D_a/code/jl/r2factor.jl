# Interpolate R2 exactly over QQ from integer values (degree bound 3000 = 7*240 + 11*120, needs >= 3001 values),
# check it on the remaining values, factor over QQ, write the factors.
# usage: julia r2factor.jl vals.txt bound outprefix
using Nemo
Qx, k = polynomial_ring(QQ, "k")
xs = QQFieldElem[]; ys = QQFieldElem[]
for ln in eachline(ARGS[1])
    a, b = split(ln)
    b == "skip" && continue
    push!(xs, QQ(parse(BigInt, a))); push!(ys, QQ(parse(BigInt, b)))
end
bound = parse(Int, ARGS[2])
println("values: ", length(xs), " degree bound ", bound)
@assert length(xs) >= bound + 1
n = bound + 1
t = @elapsed R = interpolate(Qx, xs[1:n], ys[1:n])
println("interpolated in ", t, " s; degree ", degree(R))
for i in n+1:length(xs)
    @assert evaluate(R, xs[i]) == ys[i]
end
println("checked at ", length(xs) - n, " further values")
iszero(R) && (println("R2 is identically zero"); exit())
den = denominator(R)
Rz = R * den
cont = content(Rz)
println("content and leading coefficient: ", cont, " (size bits ", nbits(numerator(cont)), ")")
t = @elapsed fl = factor(Rz)
println("factored in ", t, " s")
facs = sort([(degree(g), e, g) for (g, e) in fl], by = x -> (x[1], x[2]))
open(ARGS[3] * "_factors.txt", "w") do io
    for (d, e, g) in facs
        println(io, d, " ", e, " ", join([string(coeff(g, i)) for i in 0:d], ","))
    end
end
for (d, e, g) in facs
    println("factor degree ", d, " multiplicity ", e, d <= 4 ? string("  ", g) : "")
end
println("sum of degree*multiplicity = ", sum(d * e for (d, e, g) in facs))
