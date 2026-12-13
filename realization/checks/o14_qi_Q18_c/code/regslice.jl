# Gap 4: slices of the regular component of ordinary II-beta F2 (chart 3 F2), branch 2 (A1).
# Chart data (FINDINGS 234, copied by check D_a): h = t(t-1)(t-1/2)(t-k)(t-x), q (chart quartic), flag F2:
# J f in span(h, q, t h, t q) for f = h + lam q (six 5 x 5 minors, linear in lam: A_i + lam B_i).
# On a slice (k(s), x(s)) everything is univariate in s over K (Q or a quadratic field):
#   P(s) = gcd of all A_i, B_i (free-pencil points on the slice; reported, treated elsewhere);
#   f(s) = primitive part of B_i0 h - A_i0 q (after checking A_i B_j - A_j B_i = 0 identically on the slice);
#   T(s) = det[Q(f), J^2 q] (the tail of the chart).
# Bad roots (exact over K): gcd(T, f_1 f_5 * guards * pole factors) and gcd(T, M_1..M_7) (rank loss).
# T = Gbad * P with P coprime to all bad roots; every root of P is tested at a degree-one place of K (k0) with
# P keeping its degree: for each residue root s0 of P (one per F_p-irreducible factor), the branch-2 test on the
# residue shape f(s0).  Excluded at the place if every residue root gives no repeated scale or all openings fail.
# Slices: x = k, 1, 1/2, 0 and k = 1/2 (end_checks README "regular slices"), and the three stage-nine Hankel faces
# 6k^2-15k+10, 6k^2-4kx-11k+5x+5, 6kx^2-15kx+10k-4x^3+9x^2-5x (README "Hankel faces"), each parametrized.
# usage: julia regslice.jl chart3_F2.json [slice names]
include("common.jl")

R2, (k, x) = polynomial_ring(QQ, ["k", "x"])
ch = JSON.parsefile(ARGS[1])
tm(ts) = sum((parseq(t[3], t[4]) * k^t[1] * x^t[2] for t in ts); init = zero(R2))
hsym = [tm(p) for p in ch["h"]]
qsym = [tm(p) for p in ch["q"]]
Asym = [tm(p) for p in ch["A"]]
Bsym = [tm(p) for p in ch["B"]]
println("chart ", ch["chart"], " flag ", ch["flag"], "; h = ", hsym)
@assert ch["flag"] == "F2"

function flagF2(f, h, q, Rt)
    col(v, sh) = [(i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(Rt) for i in 1:6]
    Jf = [i >= 2 ? f[i-1] * inv(QQ(i)) : zero(Rt) for i in 1:6]
    A = hcat(col(h, 0), col(q, 0), col(h, 1), col(q, 1), Jf)
    [det_lap(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
end
# data control: at a rational point my minors and the stored (A, B) give the same pencil parameter lam = -A_i/B_i
# (the stored minors are mine in reverse row order with nonzero row scalings)
let k0 = QQ(3, 7), x0 = QQ(-5, 11)
    hv = [evaluate(p, [k0, x0]) for p in hsym]; qv = [evaluate(p, [k0, x0]) for p in qsym]
    A1 = flagF2(hv, hv, qv, QQ); B1 = flagF2(hv .+ qv, hv, qv, QQ) .- A1
    As = [evaluate(p, [k0, x0]) for p in Asym]; Bs = [evaluate(p, [k0, x0]) for p in Bsym]
    lm = [-A1[i] // B1[i] for i in 1:6]; ls = [-As[i] // Bs[i] for i in 1:6]
    println("data control: lam from my minors = lam from stored minors at (3/7, -5/11): ", all(==(lm[1]), vcat(lm, ls)),
            "; stored row 7-i = nonzero multiple of my row i: ", all(As[7-i] * B1[i] == Bs[7-i] * A1[i] && !iszero(As[7-i]) for i in 1:6))
end
E2 = 18 * k^3 * (x - 1)^2 + k^2 * (-12 * x^3 - 15 * x^2 + 65 * x - 37) + k * (24 * x^3 - 25 * x^2 - 21 * x + 20) - 12 * x^3 + 23 * x^2 - 10 * x

Qt, tt = polynomial_ring(QQ, "tt")
function slicefield(name)
    if name == "H1"
        K, kap = number_field(6 * tt^2 - 15 * tt + 10, "kap")
        return K, kap, 6 * tt^2 - 15 * tt + 10
    end
    QQ, QQ(0), tt
end

const SLICES = Dict(
    "x=k"   => (s, kap) -> (s, s),
    "x=1"   => (s, kap) -> (s, one(s)),
    "x=1/2" => (s, kap) -> (s, one(s) // (2 * one(s))),
    "x=0"   => (s, kap) -> (s, zero(s)),
    "k=1/2" => (s, kap) -> (one(s) // (2 * one(s)), s),
    "H1"    => (s, kap) -> (kap * one(s), s),
    "H2"    => (s, kap) -> (s, (6 * s^2 - 11 * s + 5) // (4 * s - 5)),
    "H3"    => (s, kap) -> ((4 * s^3 - 9 * s^2 + 5 * s) // (6 * s^2 - 15 * s + 10), s),
)
# polynomials in s whose roots are not chart points (pole of the parametrization)
poles(name, s) = name == "H2" ? [4 * s - 5] : name == "H3" ? [6 * s^2 - 15 * s + 10] : typeof(s)[]

function clear(vF, Kt)
    d = reduce(lcm, [denominator(c) for c in vF])
    [toKt(c * d, Kt) for c in vF]        # c*d has a constant denominator
end
function toKt(c, Kt)
    n = numerator(c); d = denominator(c)
    @assert degree(d) == 0
    n * inv(coeff(d, 0))
end
redK(y::QQFieldElem, F, k0) = redq(F, y)
redK(y, F, k0) = sum(redq(F, coeff(y, i)) * k0^i for i in 0:degree(parent(y))-1)
redpoly(P, F, k0, Ft) = sum((redK(coeff(P, i), F, k0) * gen(Ft)^i for i in 0:degree(P)); init = zero(Ft))

function run_slice(name)
    K, kap, Lk = slicefield(name)
    Kt, s = polynomial_ring(K, "s")
    FF = fraction_field(Kt)
    kf, xf = SLICES[name](FF(s), FF(kap))
    println("\n=== slice ", name, " over ", K == QQ ? "Q" : string("Q[k]/(", Lk, ")"), ": (k, x) = (", kf, ", ", xf, ") ===")
    hF = [evalpoly(p, [kf, xf], FF) for p in hsym]
    qF = [evalpoly(p, [kf, xf], FF) for p in qsym]
    h = clear(hF, Kt)
    q = clear(qF, Kt)
    A = flagF2(h, h, q, Kt)
    B = flagF2(h .+ q, h, q, Kt) .- A
    Pp = reduce(gcd, vcat(A, B))
    println("free-pencil points on the slice: gcd of all flag minors has degree ", degree(Pp))
    if all(iszero, B)
        println("all B_i vanish identically: only lam = oo (shape q, q_5 = 0) or a free pencil; STOP"); return
    end
    i0 = findfirst(!iszero, B)
    cons = all(iszero(A[i] * B[j] - A[j] * B[i]) for i in 1:6, j in 1:6)
    println("flag pairs proportional identically on the slice: ", cons)
    cons || (println("NOT HANDLED"); return)
    f0 = [B[i0] * h[i] - A[i0] * q[i] for i in 1:5]
    cf = reduce(gcd, f0)
    f = [divexact(c, cf) for c in f0]
    println("shape content degree ", degree(cf), "; primitive shape degrees ", [degree(c) for c in f])
    J2q = [zero(Kt) for _ in 1:7]
    for i in 1:5
        J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
    end
    T = det_lap(hcat(Qmat(f), J2q))
    if iszero(T)
        println("tail vanishes identically on the slice; h_1 = 0 and q_1 = 0 identically: ", iszero(h[1]), ", ", iszero(q[1]),
                iszero(h[1]) && iszero(q[1]) ? " => every shape in the opening plane has f_1 = 0: EXCLUDED (outer coefficient)" : " NOT HANDLED")
        return
    end
    M = signedM(f)
    guards = [toKt(numerator(kf) * one(FF), Kt), toKt((numerator(kf) - denominator(kf)) * one(FF), Kt), toKt(numerator(xf) * one(FF), Kt)]   # k, k - 1, x (chart guards)
    println("guard polynomials on the slice (k, k-1, x numerators): ", guards)
    bad1 = gcd(T, f[1] * f[5] * prod(guards) * prod(poles(name, s); init = one(Kt)))
    bad2 = reduce(gcd, vcat([T], M))
    Pg = T; Gb = one(Kt)
    while true
        d = gcd(Pg, bad1 * bad2)
        degree(d) <= 0 && break
        Pg = divexact(Pg, d); Gb *= d
    end
    println("tail degree ", degree(T), "; exact bad part degree ", degree(Gb), " (f_1 f_5 / guards / poles: gcd degree ", degree(bad1),
            ", rank loss: gcd degree ", degree(bad2), "); remaining degree ", degree(Pg))
    # free-pencil points (all flag minors zero): not regular-chart points with the shape f(s); they lie on the
    # common-quartic cubic E (gcd of the d_i) or at m = n = 0 (isolated pencil bases) or q = 0; separate them
    Ppart = one(Kt); Pg2 = Pg
    while true
        d = gcd(Pg2, Pp)
        degree(d) <= 0 && break
        Pg2 = divexact(Pg2, d); Ppart *= d
    end
    EF = evalpoly(E2, [kf, xf], FF)
    Es = toKt(EF * denominator(EF), Kt)
    println("free-pencil roots among the remaining tail roots: degree ", degree(Ppart),
            degree(Ppart) > 0 ? string("; on the common-quartic cubic E: ", iszero(rem(Es, divexact(Ppart, gcd(Ppart, derivative(Ppart)))))) : "")
    Pg = Pg2
    if K == QQ && degree(Pg) > 0
        println("remaining factors over Q (degree^multiplicity): ", join([string(degree(g), "^", e) for (g, e) in factor(Pg)], ", "))
    end
    degree(Pg) <= 0 && (println("=> slice ", name, ": no candidate outside the exact bad part: EXCLUDED"); return)
    settled = false
    p = 100000; tries = 0
    while !settled && tries < 8
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p)
        Ft, sb = polynomial_ring(F, "sb")
        local k0
        if K == QQ
            k0 = zero(F)
        else
            Lb = sum(redq(F, coeff(Lk, i)) * gen(Ft)^i for i in 0:degree(Lk))
            rts = [r for r in roots(Lb) if !iszero(evaluate(derivative(Lb), r))]
            isempty(rts) && continue
            k0 = rts[1]
        end
        local Pres, fres
        try
            Pres = redpoly(Pg, F, k0, Ft)
            fres = [redpoly(c, F, k0, Ft) for c in f]
        catch err
            continue
        end
        degree(Pres) == degree(Pg) || continue
        tries += 1
        allok = true
        for (Ps, ms) in factor(Pres)
            K2, s0 = degree(Ps) == 1 ? (F, -coeff(Ps, 0) * inv(coeff(Ps, 1))) : finite_field(Ps, "s")
            fb = [K2 == F ? evaluate(c, s0) : sum(K2(coeff(c, i)) * s0^i for i in 0:degree(c); init = zero(K2)) for c in fres]
            st, res = test_point(K2, fb)
            println("  p = ", p, (K == QQ ? "" : string(" k0 = ", k0)), ": residue root degree ", degree(Ps), " mult ", ms, ": ", st, summ(res))
            excluded_status(st) || (allok = false)
        end
        println("  => ", allok ? "EXCLUDED at this place" : "not settled at this place")
        flush(stdout)
        settled = allok
    end
    println("=> slice ", name, settled ? ": EXCLUDED" : ": NOT SETTLED")
end

names = length(ARGS) >= 2 ? ARGS[2:end] : ["x=k", "x=1", "x=1/2", "x=0", "k=1/2", "H1", "H2", "H3"]
for nm in names
    t0 = time()
    run_slice(nm)
    println("(", round(time() - t0, digits = 1), " s)")
    flush(stdout)
end
