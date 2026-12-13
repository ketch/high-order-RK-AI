# Common-quartic component, branch 2, phase C: place tests for the irreducible factors L(k) of R (cq2b.jl).
# At a degree-one place (p, k0) of L with lc_x E(k0) != 0: every residue point (k0, x0, z0) with E = 0 and T3 = 0
# (one per irreducible factor over F_p, then over F_p(x0)); T3(k0, x0, .) must keep z-degree 3 (else the point is
# reported as degenerate: z = oo).  Shape (t - z0) q_*(k0, x0); branch-2 test of branch2.jl.
# usage: julia cq2c.jl chart3_F2.json factors.txt i1 i2 pstart
include("branch2.jl")
using JSON
parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
R3, (k, x, z) = polynomial_ring(QQ, ["k", "x", "z"])
E = 18 * k^3 * (x - 1)^2 + k^2 * (-12 * x^3 - 15 * x^2 + 65 * x - 37) + k * (24 * x^3 - 25 * x^2 - 21 * x + 20) - 12 * x^3 + 23 * x^2 - 10 * x
ch = JSON.parsefile(ARGS[1])
tm(ts) = sum((parseq(t[3], t[4]) * k^t[1] * x^t[2] for t in ts); init = zero(R3))
q = [tm(p) for p in ch["q"]]
qs = [-k * x, k * x + k + x, -k - x - 1, one(R3)]
fsym = [-z * qs[1], qs[1] - z * qs[2], qs[2] - z * qs[3], qs[3] - z * qs[4], qs[4]]
Q = Qmat(fsym)
J2q = [zero(R3) for _ in 1:7]
for i in 1:5
    J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
end
T = det_lap(hcat(Q, J2q))
T3 = first(g for (g, e) in factor(T) if degree(g, 3) == 3)

function test_point(K, fb)
    st, cands = repeated_scales(K, fb)
    st == :candidates || return (st, [])
    res = []
    for (c0, g, fphys, K2) in cands
        all(iszero, g) && (push!(res, (:zero_partner, nothing)); continue)
        pt = prefix_test(K2, g, fphys)
        push!(res, (all(r[2] for r in pt) ? :excluded : :survives, [(r[1], r[2], r[3]) for r in pt]))
    end
    (all(r[1] == :excluded for r in res) ? :all_excluded : :not_excluded, res)
end
red3(P, F) = [(exponent_vector(P, i), F(numerator(coeff(P, i))) * inv(F(denominator(coeff(P, i))))) for i in 1:length(P)]

facs = [(parse(Int, split(l)[1]), parse(Int, split(l)[2]), [parse(BigInt, y) for y in split(split(l)[3], ",")]) for l in eachline(ARGS[2])]
i1 = parse(Int, ARGS[3]); i2 = min(parse(Int, ARGS[4]), length(facs)); pstart = parse(Int, ARGS[5])
for idx in i1:i2
    d, e, cs = facs[idx]
    println("factor #", idx, ": degree ", d, ", multiplicity ", e, d <= 3 ? string(", coefficients ", cs) : "")
    p = pstart; tries = 0; done = false
    while !done && tries < 6
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p); Fy, Y = polynomial_ring(F, "Y")
        Lb = sum(F(cs[i+1]) * Y^i for i in 0:d)
        degree(Lb) == d || continue
        rts = [r for r in roots(Lb) if !iszero(evaluate(derivative(Lb), r))]
        isempty(rts) && continue
        k0 = rts[1]
        rE = red3(E, F); rT = red3(T3, F); rq = [red3(c, F) for c in qs]
        Eb = sum((c * k0^ev[1] * Y^ev[2] for (ev, c) in rE); init = zero(Fy))
        degree(Eb) == 3 || continue
        tries += 1
        allok = true
        for (Px, mx) in factor(Eb)
            K1, x0 = degree(Px) == 1 ? (F, -coeff(Px, 0) * inv(coeff(Px, 1))) : finite_field(Px, "x")
            K1z, Z = polynomial_ring(K1, "Z")
            Tb = sum((K1(c) * K1(k0)^ev[1] * x0^ev[2] * Z^ev[3] for (ev, c) in rT); init = zero(K1z))
            if degree(Tb) < 3
                println("   p = ", p, " k0 = ", k0, ": x-factor degree ", degree(Px), " mult ", mx, ": tail z-degree ", degree(Tb), " (z = oo at the residue): degenerate")
                allok = false; continue
            end
            for (Pz, mz) in factor(Tb)
                K2, z0 = degree(Pz) == 1 ? (K1, -coeff(Pz, 0) * inv(coeff(Pz, 1))) : finite_field(Pz, "z")
                qv = [sum((K2(c) * K2(k0)^ev[1] * K2(x0)^ev[2] for (ev, c) in r); init = zero(K2)) for r in rq]
                fb = [-z0 * qv[1], qv[1] - z0 * qv[2], qv[2] - z0 * qv[3], qv[3] - z0 * qv[4], qv[4]]
                st, res = test_point(K2, fb)
                println("   p = ", p, " k0 = ", k0, ": x-factor degree ", degree(Px), " mult ", mx, ", z-factor degree ", degree(Pz), " mult ", mz, ": ", st,
                        isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [w[3] for w in r[2]]) for r in res]))
                st in (:all_excluded, :no_repeated_scale) || (allok = false)
            end
        end
        println("   => ", allok ? "EXCLUDED at this place" : "not settled at this place")
        flush(stdout)
        done = allok
    end
    done || println("   => NOT SETTLED")
end
