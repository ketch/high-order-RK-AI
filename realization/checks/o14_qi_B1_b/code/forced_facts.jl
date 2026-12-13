# Exact polynomial facts used by the hand proofs of the forced orders (bb/first-pivot-proof.md, "Seven forced
# factors"), checked on the own polynomials. Output: logs/forced_facts.log
include(joinpath(@__DIR__, "setup.jl"))
S = build_source()
k, X, D, c = kk, XX, DD, cc
dvd(a, b) = iszero(b) || Nemo.divides(b, a)[1]   # does a divide b
yes(b) = b ? "yes" : "NO"
Lpoly = Dict{String,typeof(k)}()
for ln in readlines("work/forced.txt")
    nm, d, ps = split(ln, " ", limit = 3)
    Lpoly[nm] = eval(Meta.parse(replace(ps, "k" => "kk", "X" => "XX")))
end
coefD(p, i) = coeff(p, [3], [i])
lcE = coefD(S.E, 3)
println("== leading coefficient of E in D is not divisible by any forced divisor (unit at its generic point)")
for nm in ["k", "X", "delta", "L11", "L22", "L25", "L3"]
    println("  ", rpad(nm, 6), " divides lc(E)? ", dvd(Lpoly[nm], lcE))
end
for (nm, v) in [("k", k), ("X", X)]
    println("== coordinate divisor ", nm)
    println("  v(n_j) >= (0,1,2,2,2,2): ", yes(all(dvd(v^e, S.n[j]) for (j, e) in zip(1:6, [0, 1, 2, 2, 2, 2]))),
            "; n_1 not divisible: ", yes(!dvd(v, S.n[1])))
    println("  every coefficient of t divisible by ", nm, ": ", yes(dvd(v, S.t)))
    println("  constant terms in D of t, s0, b0, u divisible: ",
            yes(all(dvd(v, coefD(p, 0)) for p in (S.t, S.s0, S.b0, S.u))))
    println("  E mod ", nm, ": E_0 divisible ", yes(dvd(v, coefD(S.E, 0))), ", E_1 not divisible ",
            yes(!dvd(v, coefD(S.E, 1))), ", E_3 not divisible ", yes(!dvd(v, lcE)),
            "  (one simple zero node, two nonzero nodes)")
end
# --- modulo delta: k = (4X^3 - 9X^2 + 5X)/(6X^2 - 15X + 10); substitute and clear the denominator
println("== pure divisor delta")
num = 4 * X^3 - 9 * X^2 + 5 * X; den = 6 * X^2 - 15 * X + 10
println("  delta == den*k - num: ", S.delta == den * k - num)
function subk(p)   # p(num/den, X, D, c) * den^deg_k(p)
    dk = degree(p, 1); r = zero(QR)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        r += cf * num^ex[1] * den^(dk - ex[1]) * X^ex[2] * D^ex[3] * c^ex[4]
    end
    r, dk
end
# n_j = n_1 X^(j-1) mod delta: n_j den^a - n_1 X^(j-1) den^a
geo = all(begin
    a, da = subk(S.n[j]); b1, db = subk(S.n[1])
    iszero(a * den^db - b1 * X^(j - 1) * den^da)
end for j in 1:6)
println("  n_j = n_1 X^(j-1) mod delta: ", yes(geo), "; n_1 X not divisible by delta: ", yes(!dvd(S.delta, S.n[1] * X)))
# cofactor vector = u (X, 2, 0, 1) mod delta; entries divisible by (D - X)^2 mod delta
ts, dt_ = subk(S.t); us, du_ = subk(S.u); ss, ds_ = subk(S.s0); bs, db_ = subk(S.b0)
println("  t = X u, s0 = 2u, b0 = 0 mod delta: ", yes(iszero(ts * den^du_ - X * us * den^dt_)),
        " ", yes(iszero(ss * den^du_ - 2 * us * den^ds_)), " ", yes(iszero(bs)))
println("  (D - X)^2 divides t, s0, b0, u mod delta: ",
        yes(all(dvd((D - X)^2, p) for p in (ts, us, ss)) && (iszero(bs) || dvd((D - X)^2, bs))))
Es, dE_ = subk(S.E)
qE, rE = divrem(Es, (D - X)^2)
println("  E mod delta divisible by (D - X)^2: ", yes(iszero(rE)), "; quotient degree in D: ", degree(qE, 3),
        "; quotient at D = X nonzero: ", yes(!iszero(evaluate(qE, [3], [X]))))
# Q = 54 D X u c P mod delta
Ps, dP_ = subk(S.P); Qs, dQ_ = subk(S.Q)
lhs = Qs * den^(dP_ + du_); rhs = 54 * D * X * us * c * Ps * den^dQ_
println("  Q = 54 D X u c P mod delta: ", yes(iszero(lhs - rhs)))
# normalized identity at D = X with geometric moments (n_j = X^(j-1)), general cofactors with t = Xu, b0 = 2u - s
G2, (Xg, ug, sg, cg) = polynomial_ring(QQ, ["X", "u", "s", "c"])
ng = [Xg^(j - 1) for j in 1:6]
tg = Xg * ug; bg = 2 * ug - sg; Dg = Xg
Vg = 2 * Dg * tg
N0g = 2 * (3 * (Dg * ug + tg) - Dg * sg) * ng[1] + (bg - 3 * (4 * ug - sg)) * ng[2]
Ng = [Vg * ng[j] for j in 1:6]
Pg = sum(W0[j] * cg^j * Ng[j] for j in 1:6) - N0g
Jg = sum(WJ[j] * cg^j * Ng[j] for j in 1:6); fg = sum(WF1[j] * cg^j * Ng[j] for j in 1:6)
Qg = Dg * (cg * tg * Jg + (sg - 2 * ug) * N0g + (ug - cg * tg) * KAPPA * fg) - 2 * tg * N0g - (2 * (sg - 3 * ug) + bg) * Ng[1]
println("  normalized identity Q = 54 D X u c P at D = X, n geometric, t = Xu, b0 = 2u - s: ", yes(iszero(Qg - 54 * Dg * Xg * ug * cg * Pg)))
# rows j at D = X, geometric moments: row_j * u in (t, s, b0, u) and the claimed form 2jX(Xu - t) + (2u - s - b0)X^2
G3, (X3, t3, s3, b3, u3) = polynomial_ring(QQ, ["X", "t", "s", "b", "u"])
n3 = [X3^(j - 1) for j in 1:6]
for j in 3:6
    D3 = X3
    rowu = j * (j - 1) * D3 * t3 * n3[j-2] + j * (D3 * s3 - (j + 1) * (D3 * u3 + t3)) * n3[j-1] + ((j + 1) * (j + 2) * u3 - (j + 1) * s3 - b3) * n3[j]
    claim = 2 * j * X3 * (X3 * u3 - t3) + (2 * u3 - s3 - b3) * X3^2
    q, r = divrem(rowu, claim)
    println("  row ", j, " at D = X: ratio to the claimed form ", iszero(r) ? string(q) : "NOT a multiple")
end
println("== L11: L11 divides E(0) ", yes(dvd(Lpoly["L11"], coefD(S.E, 0))), "; E_1 not divisible ",
        yes(!dvd(Lpoly["L11"], coefD(S.E, 1))))
println("== L22: divides Res_D(E, t): ", yes(dvd(Lpoly["L22"], resultant(S.E, S.t, 3))))
# L25: the node from the linear pseudoremainder of E by u; all four cofactors and E vanish there mod L25
pr = E_rem = nothing
let
    Rd = S.u; Ed = S.E
    # pseudo-remainder of E (deg 3) by u (deg 2) in D, done by hand with leading coefficients
    lu = coefD(Rd, 2)
    r = Ed
    while degree(r, 3) >= 2
        dr = degree(r, 3)
        r = lu * r - coefD(r, dr) * D^(dr - 2) * Rd
    end
    a1 = coefD(r, 1); a0 = coefD(r, 0)
    L25 = Lpoly["L25"]
    println("== L25: linear pseudoremainder of E by u: leading coefficient divisible by L25? ", dvd(L25, a1))
    for (nm, p) in [("t", S.t), ("s0", S.s0), ("b0", S.b0), ("u", S.u), ("E", S.E)]
        dp = degree(p, 3)
        val = sum(coefD(p, i) * (-a0)^i * a1^(dp - i) for i in 0:dp)
        println("     ", rpad(nm, 3), " at D = -a0/a1 (cleared) divisible by L25: ", yes(dvd(L25, val)))
    end
end
println("== L3: L3 divides n_6: ", yes(dvd(Lpoly["L3"], S.n[6])), "; then P_6 and Q_7 divisible: ",
        yes(dvd(Lpoly["L3"], coeff(S.P, [4], [6])) && dvd(Lpoly["L3"], coeff(S.Q, [4], [7]))))
println("degree count: 82+82+3*50+11*7+22*7+25*19+3*3 = ", 82 + 82 + 150 + 77 + 154 + 475 + 9, "; 1641 - that = ", 1641 - (82 + 82 + 150 + 77 + 154 + 475 + 9))
