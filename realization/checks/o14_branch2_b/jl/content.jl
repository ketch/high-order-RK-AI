# Common factor of the seven raw signed cofactors m_0..m_6 of Q_2(v(k,x)) (labels [M]).
# On random lines x = x0 (resp. k = k0) interpolate the cofactors as polynomials in k (degree <= 84)
# (resp. in x, degree <= 48) and take their gcd. A common factor depending on k alone shows up on
# every line x = x0; one depending on x alone on every line k = k0.
# usage: julia content.jl p polyfile
include("common_modp.jl")
using Random; Random.seed!(7)
const p = parse(Int, ARGS[1]); qs = readqpolys(ARGS[2])
const Vm = [modmat(qs[1+i], p) for i in 1:5]
F = GF(p); Rt, t = polynomial_ring(F, "t")
function line_gcd(fixk::Bool, val::Int, N::Int)
    pts = elem_type(F)[]; vals = [elem_type(F)[] for _ in 1:7]
    for s in 1:(N + 6)
        k0, x0 = fixk ? (val, s) : (s, val)
        f = [horner_int(evalk_int(Vm[i], k0, p), x0, p) for i in 1:5]
        m = cofactors_int(f, p)
        push!(pts, F(s)); for j in 1:7; push!(vals[j], F(m[j])); end
    end
    polys = [interpolate(Rt, pts[1:N+1], vals[j][1:N+1]) for j in 1:7]
    for j in 1:7, i in N+2:length(pts); @assert polys[j](pts[i]) == vals[j][i]; end
    g = reduce(gcd, polys)
    (g, [degree(q) for q in polys])
end
for trial in 1:3
    x0 = rand(2:p-1); g, d = line_gcd(false, x0, 84)
    println("line x = $x0: cofactor degrees in k ", d, "; gcd = ", g)
    k0 = rand(2:p-1); g, d = line_gcd(true, k0, 48)
    println("line k = $k0: cofactor degrees in x ", d, "; gcd = ", g)
end
