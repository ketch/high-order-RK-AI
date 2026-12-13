# Gap 3 of check D_a: chart 3 (ordinary II-beta F4), the chart points over the base points of the compact shape at
# k = -1/2 and over 18k^3-39k^2+25k-3 = 0, branch 2 (A1).  Spec (chart coordinates (a, b) = (k, x)):
# realization/checks/o14_a2_endcharts_b2/specs/basepts_chart3.json (copied by check D_a): h, q, chart curve C_ab.
# Flag F4: theta f in span(h, q) for f = h + lam q (3 x 3 minors of [h, q, theta f], linear in lam).
#
# k = -1/2: C_ab(-1/2, b) over Q, factored over Q; each irreducible factor g(b) is an exact point set; it is tested
#   at a degree-one place of Q[b]/g (lam from a residue flag minor with nonzero B_i; the residue shape h + lam q;
#   branch-2 test).  If every B_i vanishes at the residue, the exact status over Q[b]/g is computed.
# cubic: K = Q[k]/(18k^3-39k^2+25k-3).  C_ab(kappa, b) = (b - 1/2)^2 (b - r)^2 S(b) exactly over K,
#   r = (36k^2-63k+45)/17 (the two exact double points, treated exactly by check D_a, NOTES 4.4); S(b) is tested at
#   a degree-one place of K where S keeps its degree and is coprime to the reductions of b - 1/2 and b - r: every
#   residue root of S (one per F_p-irreducible factor) gets the branch-2 test.
# usage: julia cpts3.jl basepts_chart3.json
include("common.jl")

spec = JSON.parsefile(ARGS[1])
@assert spec["flag"] == "F4"
R2, (a, b) = polynomial_ring(QQ, ["a", "b"])
tm(ts) = sum((parseq(t[3], t[4]) * a^t[1] * b^t[2] for t in ts); init = zero(R2))
hsym = [tm(p) for p in spec["h"]]
qsym = [tm(p) for p in spec["q"]]
Cab = tm(spec["curve"])
println("C_ab bidegree ", (degree(Cab, 1), degree(Cab, 2)), "; h = ", hsym)

function flagF4(f, h, q)
    A = hcat(h, q, [j * f[j] for j in 1:5])
    [det_lap(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
end
# exact symbolic flag minors over Q[a,b]: A_i + lam B_i
Asym = flagF4(hsym, hsym, qsym)
Bsym = flagF4(hsym .+ qsym, hsym, qsym) .- Asym

# test one residue point (a0, b0) in a finite field K
function test_chart_point(K, a0, b0, F)
    h = [evalpoly_red(P, [a0, b0], K, F) for P in hsym]
    q = [evalpoly_red(P, [a0, b0], K, F) for P in qsym]
    Am = [evalpoly_red(P, [a0, b0], K, F) for P in Asym]
    Bm = [evalpoly_red(P, [a0, b0], K, F) for P in Bsym]
    i0 = findfirst(!iszero, Bm)
    if i0 === nothing
        return (all(iszero, Am) ? :residue_free_pencil : :residue_only_q, [], false)
    end
    lam = -Am[i0] * inv(Bm[i0])
    consistent = all(iszero(Am[i] + lam * Bm[i]) for i in 1:length(Am))
    consistent || return (:flag_inconsistent, [], true)
    f = [h[i] + lam * q[i] for i in 1:5]
    st, res = test_point(K, f)
    (st, res, true)
end

println("\n=== k = -1/2 ===")
Qb, B = polynomial_ring(QQ, "B")
Cm = evalpoly(Cab, [Qb(QQ(-1, 2)), B], Qb)
println("C_ab(-1/2, b): degree ", degree(Cm), " (b-degree of C_ab: ", degree(Cab, 2), ")")
for (g, e) in factor(Cm)
    println(" factor ", degree(g) <= 4 ? string(g) : string("of degree ", degree(g)), ", multiplicity ", e)
    done = false; p = 100000; tries = 0
    while !done && tries < 6
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p); Fx, X = polynomial_ring(F, "X")
        local gb
        try
            gb = sum(redq(F, coeff(g, i)) * X^i for i in 0:degree(g))
        catch
            continue
        end
        degree(gb) == degree(g) || continue
        rts = [r for r in roots(gb) if !iszero(evaluate(derivative(gb), r))]
        isempty(rts) && continue
        tries += 1
        st, res, flagok = test_chart_point(F, redq(F, QQ(-1, 2)), rts[1], F)
        println("   p = ", p, " b0 = ", rts[1], ": ", st, summ(res))
        if excluded_status(st) || st == :flag_inconsistent
            done = true
        elseif st in (:residue_free_pencil, :residue_only_q)
            # exact status over Q[b]/g
            if degree(g) == 1
                b0 = -coeff(g, 0) // coeff(g, 1)
                Bv = [evaluate(P, [QQ(-1, 2), b0]) for P in Bsym]; Av = [evaluate(P, [QQ(-1, 2), b0]) for P in Asym]
                qv = [evaluate(P, [QQ(-1, 2), b0]) for P in qsym]
                println("     exact at b = ", b0, ": all B_i = 0: ", all(iszero, Bv), ", all A_i = 0: ", all(iszero, Av), ", q_5 = ", qv[5])
                if all(iszero, Bv) && !all(iszero, Av)
                    println("     => only lam = oo: the shape is q, whose t^5 coefficient is zero (f_5 = 0): excluded")
                    done = true
                end
            end
            done || break
        end
    end
    println("   => ", done ? "EXCLUDED" : "NOT SETTLED")
end

println("\n=== 18k^3 - 39k^2 + 25k - 3 = 0 ===")
Qt, tt = polynomial_ring(QQ, "tt")
Lc = 18 * tt^3 - 39 * tt^2 + 25 * tt - 3
K, kap = number_field(Lc, "kap")
Kb, Bk = polynomial_ring(K, "Bk")
Ck = evalpoly(Cab, [Kb(kap), Bk], Kb)
r = (36 * kap^2 - 63 * kap + 45) * inv(K(17))
D = (Bk - inv(K(2)))^2 * (Bk - r)^2
println("C_ab(kappa, b): degree ", degree(Ck), "; divisible by (b - 1/2)^2 (b - r)^2: ", iszero(rem(Ck, D)))
S = divexact(Ck, D)
println("S: degree ", degree(S), "; gcd(S, (b - 1/2)(b - r)) degree ", degree(gcd(S, (Bk - inv(K(2))) * (Bk - r))),
        "; gcd(S, S') degree ", degree(gcd(S, derivative(S))))
redK(y, F, k0) = sum(redq(F, coeff(y, i)) * k0^i for i in 0:2)
settled = false; p = 100000; tries = 0
while !settled && tries < 6
    global p = Int(next_prime(ZZ(p) + 1))
    F = GF(p); Fx, X = polynomial_ring(F, "X")
    local Lb, rts, Sb, k0
    try
        Lb = sum(redq(F, coeff(Lc, i)) * X^i for i in 0:3)
    catch
        continue
    end
    rts = [rr for rr in roots(Lb) if !iszero(evaluate(derivative(Lb), rr))]
    isempty(rts) && continue
    k0 = rts[1]
    try
        Sb = sum(redK(coeff(S, i), F, k0) * X^i for i in 0:degree(S))
    catch
        continue
    end
    degree(Sb) == degree(S) || continue
    rb = redK(r, F, k0)
    degree(gcd(Sb, (X - inv(F(2))) * (X - rb))) == 0 || continue
    global tries += 1
    allok = true
    for (P, e) in factor(Sb)
        K2, b0 = degree(P) == 1 ? (F, -coeff(P, 0) * inv(coeff(P, 1))) : finite_field(P, "b")
        st, res, flagok = test_chart_point(K2, K2(k0), b0, F)
        println("   p = ", p, " k0 = ", k0, ": residue root of S of degree ", degree(P), " mult ", e, ": ", st, summ(res))
        (excluded_status(st) || st == :flag_inconsistent) || (allok = false)
    end
    println("   => ", allok ? "all residue roots of S excluded at this place" : "not settled at this place")
    global settled = allok
end
println("=> cubic simple points ", settled ? "EXCLUDED" : "NOT SETTLED")
