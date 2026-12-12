# Bush and tall-tree defects of order P+1 with the stated coefficient error bound as balls (checker B, 2026-12-12;
# copied from realization/checks/cgpt_order36_147_b/, changed: precision 2000 bits, 40-digit midpoints, and an optional
# stated ball MID RAD for the bush, with an Arb test whether the bush enclosure lies inside it).
# usage: julia bush_radius.jl FILE P RELERR [ALL [MID RAD]]
# Every listed entry x becomes the ball x +/- RELERR*max(1,|x|); with ALL = 1 also every unlisted strictly-lower a_ij
# and unlisted b_i gets radius RELERR. Prints midpoint and radius of the enclosures of
#   bush: (P+1) b.c^P - 1 with c = A1,   tall: (P+1)! b.A^P 1 - 1,
# and the header interval for comparison (no comparison logic: printed for the reader).
using Nemo, Printf
const R = ArbField(2000)
file, p, relerr = ARGS[1], parse(Int, ARGS[2]), ARGS[3]; allb = length(ARGS) >= 4 && ARGS[4] == "1"
aent = Dict{Tuple{Int,Int},String}(); bent = Dict{Int,String}(); head = String[]
for line in eachline(file)
    w = split(line); isempty(w) && continue
    if startswith(w[1], "#"); push!(head, line); continue; end
    w[1] == "a" ? (aent[(parse(Int, w[2]), parse(Int, w[3]))] = w[4]) : (bent[parse(Int, w[2])] = w[3])
end
s = maximum(keys(bent)); rel = R(relerr)
bl(str) = (x = R(str); ball(x, rel * max(R(1), abs(x))))
A = zero_matrix(R, s, s); b = zero_matrix(R, 1, s)
allb && for i in 2:s, j in 1:i-1; A[i, j] = bl("0"); end
allb && for i in 1:s; b[1, i] = bl("0"); end
for ((i, j), v) in aent; A[i, j] = bl(v); end
for (i, v) in bent; b[1, i] = bl(v); end
one = matrix(R, s, 1, [R(1) for _ in 1:s]); c = A * one
cp = matrix(R, s, 1, [c[i, 1]^p for i in 1:s])
bush = (p + 1) * (b * cp)[1, 1] - 1
V = one; for k in 1:p; global V = A * V; end
tall = R(factorial(big(p + 1))) * (b * V)[1, 1] - 1
pr(name, x) = println(name, ": midpoint ", string(round(BigFloat(midpoint(x)), sigdigits = 40)), "  radius ",
                      @sprintf("%.3e", Float64(BigFloat(radius(x)))), "  contains 0: ", contains_zero(x))
println("file $file  P $p  RELERR $relerr  unlisted entries as balls: $allb")
println(@sprintf("largest radius of c = A1: %.3e", Float64(maximum(BigFloat(radius(c[i, 1])) for i in 1:s))))
pr("bush (P+1) b.c^P - 1", bush); pr("tall (P+1)! b.A^P 1 - 1", tall)
println("header: ", head[end])
if length(ARGS) >= 6
    st = ball(R(ARGS[5]), R(ARGS[6]))
    println("stated bush ball [", ARGS[5], " +/- ", ARGS[6], "]; Arb: bush enclosure contained in stated ball: ", contains(st, bush),
            "; distance of bush midpoint to stated midpoint: ", string(round(BigFloat(abs(midpoint(bush) - R(ARGS[5]))), sigdigits = 6)))
end
