# Task 2 step 1: rebuild the regular II-beta F2 curve C(k,x) and its shape v from the README
# definitions (ordinary II-beta chart, F2 flag, second-integral tail), exactly over Q, and compare
# with the coefficient file remaining.json (used only as data for the comparison).
using Nemo
const R, (k, x) = polynomial_ring(QQ, ["k", "x"])
# polynomials in t: Vector of coefficients, index i <-> t^(i-1)
tp(v...) = collect(R.(v))
function pmul(a, b)
    c = [zero(R) for _ in 1:(length(a)+length(b)-1)]
    for i in eachindex(a), j in eachindex(b); c[i+j-1] += a[i]*b[j]; end
    c
end
padd(a, b) = (n = max(length(a), length(b)); [ (i<=length(a) ? a[i] : zero(R)) + (i<=length(b) ? b[i] : zero(R)) for i in 1:n])
pscale(s, a) = [s*ai for ai in a]
Jint(a) = vcat([zero(R)], [a[i] * QQ(1, i) for i in eachindex(a)])     # integral 0..t
tshift(a) = vcat([zero(R)], a)
coeffs_range(a, lo, hi) = [ (i+1 <= length(a)) ? a[i+1] : zero(R) for i in lo:hi ]   # t^lo..t^hi

q4 = pmul(pmul(pmul(tp(0,1), tp(-1,1)), [R(QQ(-1, 2)), one(R)]), [-k, one(R)])
h = pmul([-x, one(R)], q4)
Fm = Dict(j => k^j - k^3*(6k^2 - 15k + 10) for j in 1:7)
A = Dict(1 => one(R)); P = Dict(1 => zero(R))
for j in 1:6; A[j+1] = x*A[j]; P[j+1] = x*P[j] + Fm[j]; end
J2q4 = Jint(Jint(q4))
mom(poly, seq) = sum(poly[i+1]*seq[i] for i in 1:length(poly)-1 if !iszero(poly[i+1]); init=zero(R))
e = mom(J2q4, A); p = mom(J2q4, P)
N = Dict(j => p*A[j] - e*P[j] for j in 1:7)
rows = [[Fm[j] for j in 1:5], [N[j] for j in 1:5], [divexact(N[j+1], R(j+1)) for j in 1:5]]
S = matrix(R, 3, 4, [rows[r][c] for r in 1:3 for c in 1:4])
raw = [(-1)^(j-1) * det(S[:, [c for c in 1:4 if c != j]]) for j in 1:4]
g = reduce(gcd, raw)
println("cofactor content: ", factor(g))
qv = vcat([zero(R)], [divexact(r, g) for r in raw], [zero(R)])   # q as poly in t (t^0..t^5)
hv = h
# check rows kill h, q
for r in rows
    @assert sum(r[j]*hv[j+1] for j in 1:5) == 0
    @assert sum(r[j]*qv[j+1] for j in 1:5) == 0
end
# F2 flag minors: 6 rows (t^1..t^6), columns h, q, t h, t q, J f with f = h + lam q
cols0 = [hv, qv, tshift(hv), tshift(qv)]
function minors5(lastcol)
    M = [coeffs_range(c, 1, 6) for c in vcat(cols0, [lastcol])]
    out = elem_type(R)[]
    for del in 1:6
        rs = [r for r in 1:6 if r != del]
        push!(out, det(matrix(R, 5, 5, [M[c][r] for r in rs for c in 1:5])))
    end
    out
end
Am = minors5(Jint(hv)); Bm = minors5(Jint(qv))
println("pairs nonzero: ", [(!iszero(a), !iszero(b)) for (a,b) in zip(Am,Bm)])
i0 = findfirst(!iszero, Bm)
gg = gcd(Am[i0], Bm[i0]); m = divexact(Am[i0], gg); n = divexact(Bm[i0], gg)
for i in 1:6
    @assert Am[i]*n == Bm[i]*m   # proportional pairs
end
println("flag pair (m,n) degrees: ", degrees(m), " ", degrees(n), "  gcd of pair multipliers: ", factor(reduce(gcd, [iszero(Bm[i]) ? divexact(Am[i], m) : divexact(Bm[i], n) for i in 1:6])))
fstar = padd(pscale(n, hv), pscale(-m, qv))
cont = reduce(gcd, fstar[2:6])
println("content of n h - m q: ", factor(cont))
v = [divexact(fstar[i+1], cont) for i in 1:5]
println("shape degrees: ", [degrees(vi) for vi in v])
fv = vcat([zero(R)], v)
Q2 = [fv, tshift(fv), tshift(tshift(fv)), Jint(fv), tshift(Jint(fv)), Jint(Jint(fv)), Jint(Jint(qv))]
T = matrix(R, 7, 7, [coeffs_range(Q2[c], 1, 7)[r] for r in 1:7 for c in 1:7])
@time D = det(T)
println("tail determinant degrees: ", degrees(D))
@time fD = factor(D)
C = zero(R)
for (fa, mu) in fD
    println("  factor degrees ", degrees(fa), " multiplicity ", mu, (total_degree(fa) <= 3 ? string("  ", fa) : ""))
    if degrees(fa) == [48, 29]; global C = fa; end
end
# compare with remaining.json (a -> k, b -> x)
jl_lines = readlines(ARGS[1])   # curve, 5 shape coordinates, flag pair (from remaining.json)
parseR(s) = (a = k; b = x; eval(Meta.parse(replace(s, "/" => "//"))))
a = k; b = x
Cj = eval(Meta.parse(replace(jl_lines[1], "/" => "//")))
ratio = divexact(Cj, C)  # must be a constant
println("C (mine) vs json: quotient constant? ", is_constant(ratio), "  ", ratio)
vj = [eval(Meta.parse(replace(s, "/" => "//"))) for s in jl_lines[2:6]]
rs = [vj[i] * v[1] == vj[1] * v[i] for i in 1:5]
println("shape proportional to json shape: ", all(rs), "  ratio v_json/v_mine: ", vj[1] * inv(leading_coefficient(vj[1])) == v[1] * inv(leading_coefficient(v[1])) ? divexact(vj[1], v[1]) : "nonconstant")
mj = [eval(Meta.parse(replace(s, "/" => "//"))) for s in jl_lines[7:8]]
println("flag pair proportional to json: ", mj[1]*n == mj[2]*m)
# write C and v as term lists: one line per polynomial, terms "e1,e2:num/den" separated by ";"
function terms(pp)
    join(["$(ev[1]),$(ev[2]):$(numerator(cf))/$(denominator(cf))" for (ev, cf) in zip(exponent_vectors(pp), coefficients(pp))], ";")
end
open("regular_polys.txt", "w") do io
    println(io, terms(C))
    for i in 1:5; println(io, terms(v[i])); end
    for i in 1:6; println(io, terms(hv[i])); end
    for i in 1:6; println(io, terms(qv[i])); end
end
println("written regular_polys.txt (C, v1..v5, h_0..h_5, q_0..q_5)")
