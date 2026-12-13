# Check B, round 10: exact upper bound for deg c on the I-beta and II-alpha sources (own code).
# Source equations: src_own.jl (check B of the B-B inputs, o14_bb_inputs_b, own derivation from the definitions).
# P(a, D, c), Q(a, D, c): the two scale polynomials (theta equation and row 1), cleared and made primitive over
# Q[a, D]. R(a, c) = Res_D(P, Q). We compute R(a, c0) exactly over Q at deg_c(R) + 1 integer scales c0 (resultant
# over Q[a] directly), the gcd G(a) of these specializations and the maximal a-degree; then G divides R(a, c)
# (interpolation in c) and deg_a(R / G) <= max_c0 deg R(a, c0) - deg G. [X]
# usage: deg72.jl Ib|IIa
include(joinpath(@__DIR__, "src_own.jl"))
st = ARGS[1]
function high_symbolic(st, a)
    if st == "IIa"
        A = a^3 * (6a^2 - 15a + 10)
        return [j * (a^(j - 1) - A) for j in 2:6]
    else
        P = [one(a)]; W = [zero(a)]
        for j in 2:5
            push!(P, a * P[end]); push!(W, a * W[end] + j)
        end
        L(v) = 2v[5] - 6v[4] + 5v[3]
        return [P[k] * L(W) - W[k] * L(P) for k in 1:5]
    end
end
S, (a, D) = polynomial_ring(QQ, ["a", "D"])
hv = high_symbolic(st, a)
g = reduce(gcd, hv); hv = [divexact(h, g) for h in hv]
src = source_ratfun(st, nothing, S, D; hv = hv)
function prim(v)
    g = reduce(gcd, [x for x in v if !iszero(x)])
    [divexact(x, g) for x in v]
end
P = prim(src.P); Q = prim(src.Q)
degc(v) = findlast(!iszero, v) - 1
dPD = maximum(degree(x, 2) for x in P); dQD = maximum(degree(x, 2) for x in Q)
dPa = maximum(degree(x, 1) for x in P); dQa = maximum(degree(x, 1) for x in Q)
println("$st: deg_c P = $(degc(P)), deg_c Q = $(degc(Q)); (deg_a, deg_D) of P: ($dPa, $dPD), of Q: ($dQa, $dQD)")
Nc = dQD * degc(P) + dPD * degc(Q)
Na = dQD * dPa + dPD * dQa
println("bounds: deg_c R <= $Nc, deg_a R <= $Na; using $(Nc + 1) scales")
Qa, x = polynomial_ring(QQ, "x")
QaD, y = polynomial_ring(Qa, "y")
function spec(v, c0)
    # sum_i v[i] c0^(i-1) as a polynomial in y (= D) over Q[x] (x = a)
    tot = zero(S)
    for (i, z) in enumerate(v); tot += z * c0^(i - 1); end
    cs = [zero(Qa) for _ in 0:degree(tot, 2)]
    for (cf, ex) in zip(coefficients(tot), exponent_vectors(tot))
        cs[ex[2]+1] += cf * x^ex[1]
    end
    QaD(cs)
end
G = zero(Qa); m = -1; dmin = typemax(Int)
for c0 in 1:Nc+1
    p1 = spec(P, c0); q1 = spec(Q, c0)
    (degree(p1) == dPD && degree(q1) == dQD) || println("  c0 = $c0: D-degree drops (", degree(p1), ", ", degree(q1), ")")
    r = resultant(p1, q1)
    global m = max(m, degree(r)); global dmin = min(dmin, degree(r))
    global G = gcd(G, r)
end
println("$st: max deg_a R(a, c0) = $m (min $dmin) over $(Nc + 1) scales; deg gcd G = $(degree(G)); bound deg_a(R/G) <= $(m - degree(G))")
fac = factor(G)
println("G factors (degree^multiplicity): ", sort([(degree(f), e) for (f, e) in fac], rev = true))
for (f, e) in sort(collect(fac), by = x -> (degree(x[1]), x[2]))
    println("   ", e, " x  ", f)
end
println("high moments used: ", hv)
