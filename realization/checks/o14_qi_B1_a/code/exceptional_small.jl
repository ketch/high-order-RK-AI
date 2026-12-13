# Check A, task B1 (Q7): exact treatment of a rational non-guard pencil value on an exceptional II-beta chart
# (3/2 chart: a = 1005/1024).  Over Q: common nodes of E and H at a = a*, guard nodes stripped (D = 0, D = x,
# u = 0, T = 0, T = x, D = T), and for each remaining irreducible node factor the exact scale gcd of P, Q over its
# number field (pivot-0 solution).  gcd = 1 excludes the orbit exactly.  Run: julia exceptional_small.jl 3/2 1005/1024
include(joinpath(@__DIR__, "place_tools.jl"))
which = ARGS[1]
kval = which == "5/6" ? QQ(5, 6) : QQ(3, 2); xval = which == "5/6" ? QQ(0) : QQ(2)
num, den = parse.(Int, split(ARGS[2], "/"))
astar = QQ(num, den)
pivot = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 0
A_, P_, _, _, _ = opening_rows(kval, xval)
nv = [astar*A_[j] + P_[j] for j in 1:6]
QD, D = polynomial_ring(QQ, "D")
M = rows36([QD(v) for v in nv], D)
cofp(Mx) = cofactors3([Mx[j] for j in 1:4 if j != pivot + 1]...)
cv = cofp(M)
E = sum(M[pivot + 1][i]*cv[i] for i in 1:4)
earlier = [cofactors3([M[j] for j in 1:4 if j != i + 1]...)[4] for i in 0:pivot - 1]
t, s0, b0, u = cv
# H(a*, D) by D-interpolation of exact Sylvester resultants
Dvals = QQFieldElem[]; Hvals = QQFieldElem[]
for d0 in -29:28
    D0 = QQ(d0)
    tt, ss, bb, uu = [evaluate(v, D0) for v in cv]
    N = Nvector(nv, D0, tt, ss, bb, uu)
    P, Q = scale_polys(N, D0, tt, ss, bb, uu)
    push!(Dvals, D0); push!(Hvals, sylvester_res(P, Q))
end
H = interpolate(QD, Dvals, Hvals)
g = gcd(E, H)
for uj in earlier
    global g = gcd(g, uj)
end
println("[X] ", which, " chart, a = ", astar, ", pivot ", pivot, ": E degree ", degree(E), ", gcd(E, H, earlier pivots) degree ", degree(g), " factors ",
        [(degree(f), m) for (f, m) in factor(g)])
for (f, m) in factor(g)
    tags = String[]
    rem(D, f) == 0 && push!(tags, "D=0")
    rem(D - xval, f) == 0 && push!(tags, "D=x")
    rem(u, f) == 0 && push!(tags, "u=0")
    rem(t, f) == 0 && push!(tags, "T=0")
    rem(t - xval*u, f) == 0 && push!(tags, "T=x")
    rem(t - D*u, f) == 0 && push!(tags, "D=T")
    if !isempty(tags)
        println("   node factor degree ", degree(f), ": guard ", tags)
        continue
    end
    K2, d = number_field(f, "d")
    nK = [K2(v) for v in nv]
    sol = local_solution(K2, nK, d; omit = pivot + 1)
    T, s, beta, _ = sol
    P, Q = scale_polys_at(K2, nK, d, T, s, beta)
    Kc, c = polynomial_ring(K2, "c")
    Pc = sum(P[i]*c^(i - 1) for i in 1:7); Qc = sum(Q[i]*c^(i - 1) for i in 1:8)
    gs = gcd(Pc, Qc)
    println("   node factor degree ", degree(f), ": exact scale degrees ", degree(Pc), ", ", degree(Qc),
            "; P(0) != 0: ", coeff(Pc, 0) != 0, "; exact scale gcd degree over the node field: ", degree(gs))
end
