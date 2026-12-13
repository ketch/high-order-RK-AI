# Check A, task B1 (Q8): the polynomial facts behind the seven forced lower bounds of bb/first-pivot-proof.md,
# recomputed on the own construction (iib_common.jl), plus the global total-degree bound 1641.
include(joinpath(@__DIR__, "iib_common.jl"))

Rk, (k, X, D) = polynomial_ring(QQ, ["k", "X", "D"])
n, e, p = ordinary_moments(k, X)
g = reduce(gcd, n); n = [divexact(v, g) for v in n]
M = rows36(n, D)
Eraw = det4(M)
coefD(f, i) = coeff(f, [3], [i])
degD(f) = degree(f, 3)
E = divexact(Eraw, reduce(gcd, [coefD(Eraw, i) for i in 0:3]))
cof = cofactors3(M[2], M[3], M[4])
cc = reduce(gcd, [coefD(v, i) for v in cof for i in 0:degD(v)])
t, s0, b0, u = [divexact(v, cc) for v in cof]
N = Nvector(n, D, t, s0, b0, u)
P, Q = scale_polys(N, D, t, s0, b0, u)
totdeg(f) = f == 0 ? -1 : maximum(sum(ex[1:2]) for ex in exponent_vectors(f))
println("[X] (k,X)-total degree bounds: E ", totdeg(E), ", P ", maximum(totdeg.(P)), ", Q ", maximum(totdeg.(Q)),
        "; D-degrees P ", maximum(degD.(P)), ", Q ", maximum(degD.(Q)))
dR = 7*maximum(totdeg.(P)) + 6*maximum(totdeg.(Q)); dDR = 7*maximum(degD.(P)) + 6*maximum(degD.(Q))
println("[P] hence deg R <= ", dR, " (D-degree <= ", dDR, "), deg H <= 3*", dR, " + ", dDR, "*", totdeg(E), " = ", 3*dR + dDR*totdeg(E))

isdiv(f, L) = f == 0 || divides(f, L)[1]
coeffsD(f) = [coefD(f, i) for i in 0:max(degD(f), 0)]
function order_in(f, L)       # exact divisibility order of a nonzero polynomial
    m = 0
    while true
        ok, q = divides(f, L)
        ok || return m
        f = q; m += 1
    end
end
Ecoef = coeffsD(E)
delta = 6k*X^2 - 15k*X + 10k - 4X^3 + 9X^2 - 5X

for (z, nm) in ((k, "k"), (X, "X"))
    println("--- divisor ", nm)
    println("  orders of n_1..n_6: ", [order_in(v, z) for v in n])
    @assert [order_in(v, z) for v in n][2:6] |> x -> all(x .>= [1, 2, 2, 2, 2])
    println("  E_0 divisible: ", isdiv(Ecoef[1], z), "; E_1, E_3 divisible: ", isdiv(Ecoef[2], z), ", ", isdiv(Ecoef[4], z))
    @assert isdiv(Ecoef[1], z) && !isdiv(Ecoef[2], z) && !isdiv(Ecoef[4], z)
    println("  all coefficients of t divisible: ", all(isdiv(c_, z) for c_ in coeffsD(t)))
    @assert all(isdiv(c_, z) for c_ in coeffsD(t))
    println("  D^0 coefficients of t, s0, b0, u divisible: ", [isdiv(coefD(v, 0), z) for v in (t, s0, b0, u)])
    @assert all(isdiv(coefD(v, 0), z) for v in (t, s0, b0, u))
end

println("--- divisor delta (pure direction; e = -X^2 delta/120): ", divides(e, delta)[1])
@assert all(isdiv(n[j] - n[1]*X^(j - 1), delta) for j in 1:6)
@assert !isdiv(n[1]*X, delta)
println("  n_j = n_1 X^(j-1) mod delta, n_1 X nonzero mod delta")
@assert all(isdiv(c_, delta) for c_ in coeffsD(t - X*u)) && all(isdiv(c_, delta) for c_ in coeffsD(s0 - 2u)) &&
        all(isdiv(c_, delta) for c_ in coeffsD(b0))
println("  cofactors = u (X, 2, 0, 1) mod delta")
dern(f, i, j) = j == 0 ? f : dern(Nemo.derivative(f, i), i, j - 1)
taylor(f, j) = evaluate(dern(f, 3, j) * QQ(1, factorial(j)), [k, X, X])   # j-th Taylor coefficient at D = X
for f in (E, t, s0, b0, u)
    @assert isdiv(taylor(f, 0), delta) && isdiv(taylor(f, 1), delta)
end
@assert !isdiv(taylor(E, 2), delta) && !isdiv(taylor(u, 2), delta)
@assert !isdiv(Ecoef[4], delta)
println("  E, t, s0, b0, u vanish to order two at D = X mod delta; second Taylor coefficients of E and u nonzero; lc(E) unit")

# identities Q = 54 D X u c P with geometric moments (n_j = X^(j-1)); variables independent
Rs, (Xs, Ds, Us, Ss) = polynomial_ring(QQ, ["X", "D", "U", "S"])
ng = [Xs^(j - 1) for j in 1:6]
for (tt, ss, bb, nm) in ((Xs*Us, 2Us, zero(Us), "separate root: t = Xu, s0 = 2u, b0 = 0, D free"),
                         (Xs*Us, Ss, 2Us - Ss, "D = X: t = Xu, b0 = 2u - s, s free"))
    DD = nm[1] == 'D' ? Xs : Ds
    Ng = Nvector(ng, DD, tt, ss, bb, Us)
    Pg, Qg = scale_polys(Ng, DD, tt, ss, bb, Us)
    lam = 54*56*DD*Xs*Us             # Q here is 56 times row 1
    ok = Qg[1] == 0 && all(Qg[i + 1] == lam*Pg[i] for i in 1:7)
    println("  identity Q = 54 D X u c P (", nm, "): ", ok)
    @assert ok
end

println("--- L11, L22, L25, L3")
Rkx, (kk, xx) = polynomial_ring(QQ, ["k", "X"])
tokx(f) = evaluate(f, [kk, xx, zero(kk)])
tdeg(f) = maximum(sum(ex) for ex in exponent_vectors(f))
pick(f, d) = only([p_ for (p_, _) in factor(f) if tdeg(p_) == d])
L11 = pick(tokx(Ecoef[1]), 11)
RET = tokx(resultant(E, t, 3))
L22 = pick(RET, 22); L25 = pick(RET, 25); L3 = pick(tokx(n[6]), 3)
lift(L) = evaluate(L, [k, X])
L11, L22, L25, L3 = lift.((L11, L22, L25, L3))
for (L, nm) in ((L11, "L11"), (L22, "L22"), (L25, "L25"), (L3, "L3"), (delta, "delta"), (k, "k"), (X, "X"))
    @assert !isdiv(Ecoef[4], L)
end
println("  leading coefficient of E is nonzero on all seven divisors")
@assert isdiv(Ecoef[1], L11) && !isdiv(Ecoef[2], L11)
println("  L11: zero node, simple (E_1 nonzero mod L11)")
# L22: linear pseudo-remainder of E by t gives the common node
function linear_common(f, g)      # g quadratic in D: pseudo-remainder of f by g, returns (r1, r0)
    r = f
    lc_g = coefD(g, 2)
    while degD(r) >= 2
        d = degD(r)
        r = lc_g*r - coefD(r, d)*D^(d - 2)*g
    end
    return coefD(r, 1), coefD(r, 0)
end
homog(f, num, den) = sum(coefD(f, i)*num^i*den^(degD(f) - i) for i in 0:degD(f))
r1, r0 = linear_common(E, t)
@assert !isdiv(r1, L22)
@assert isdiv(homog(t, -r0, r1), L22) && isdiv(homog(E, -r0, r1), L22) && !isdiv(homog(u, -r0, r1), L22)
println("  L22: E and t share the node -r0/r1 of the linear pseudo-remainder over its function field; u nonzero there")
# L25: common node of t and u from u2*t - t2*u (linear), all five vanish there
l1 = coefD(coefD(u, 2)*t - coefD(t, 2)*u, 1); l0 = coefD(coefD(u, 2)*t - coefD(t, 2)*u, 0)
@assert !isdiv(l1, L25)
println("  L25: values of E, t, s0, b0, u at the common node divisible by L25: ",
        [isdiv(homog(f, -l0, l1), L25) for f in (E, t, s0, b0, u)])
@assert all(isdiv(homog(f, -l0, l1), L25) for f in (E, t, s0, b0, u))
@assert isdiv(n[6], L3)
@assert isdiv(P[7], n[6]) && isdiv(Q[8], n[6])
println("  L3: n_6 = 0, and the leading scale coefficients P_6, Q_7 are multiples of n_6")
# P_j multiple of N_j, Q_j combination of D t N_{j-1}, D u N_j (structural, from scale_polys); Q_7 multiple of D t N_6
@assert isdiv(Q[8], D*t) && isdiv(Q[8], N[7]) && all(isdiv(P[j + 1], N[j + 1]) for j in 1:6)
println("[X] all polynomial facts used by the seven forced lower bounds hold")
