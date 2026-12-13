# Branch 2 at the base points of the compact shapes, in the original chart coordinates (a, b):
# all points of the chart curve C_ab over the roots of psi(a) (specs: realization/checks/o14_a2_endcharts_b2/specs/
# basepts_chart*.json).  At a degree-one place of Q[a]/psi (simple root a0, full b-degree of C_ab(a0, .)), every
# residue root b0 of C_ab(a0, .) (one per F_p-irreducible factor) is tested: lam from the flag minors
# (A_i + lam B_i), shape h + lam q, branch-2 test.  Residue roots that are multiple are reported separately (they are
# the exact multiple points treated in pt2.jl).
# usage: julia cpts2.jl spec.json
include("branch2.jl")
using JSON
parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))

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

function flag_minors(flag, f, h, q, K)
    if flag == "F2"
        col(v, sh) = [(i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(K) for i in 1:6]
        Jf = [i >= 2 ? f[i-1] * inv(K(i)) : zero(K) for i in 1:6]
        A = hcat(col(h, 0), col(q, 0), col(h, 1), col(q, 1), Jf)
        return [det_lap(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
    else
        A = hcat(h, q, [j * f[j] for j in 1:5])
        return [det_lap(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
    end
end

function main()
    spec = JSON.parsefile(ARGS[1]); flag = spec["flag"]
    ev(ts, a0, b0, F) = sum((F(parseq(string(t[3], "/", t[4])).num) * inv(F(parseq(string(t[3], "/", t[4])).den)) * a0^t[1] * b0^t[2] for t in ts); init = zero(F))
    for ps in spec["psis"]
        Qa, A0 = polynomial_ring(QQ, "A0")
        psi = Qa([parseq(s) for s in ps])
        println("[", spec["name"], "] psi = ", psi)
        p = 100000; done = false; tries = 0
        while !done && tries < 6
            p = Int(next_prime(ZZ(p) + 1))
            F = GF(p); Fx, X = polynomial_ring(F, "X")
            any(iszero(F(denominator(coeff(psi, j)))) for j in 0:degree(psi)) && continue
            pb = sum(F(numerator(coeff(psi, j))) * inv(F(denominator(coeff(psi, j)))) * X^j for j in 0:degree(psi))
            (degree(pb) == degree(psi) && degree(gcd(pb, derivative(pb))) == 0) || continue
            rts = roots(pb); isempty(rts) && continue
            a0 = rts[1]
            nb = maximum(t[2] for t in spec["curve"])
            Cb = sum((ev([t], a0, one(F), F) * X^t[2] for t in spec["curve"]); init = zero(Fx))
            degree(Cb) == nb || continue
            tries += 1
            allok = true
            for (P, e) in factor(Cb)
                K, b0 = degree(P) == 1 ? (F, -coeff(P, 0) * inv(coeff(P, 1))) : finite_field(P, "b")
                if e > 1
                    println("   p = ", p, ": residue root of degree ", degree(P), " multiplicity ", e, " (multiple point, treated exactly elsewhere)")
                    continue
                end
                h = [ev(x, K(a0), b0, K) for x in spec["h"]]
                q = [ev(x, K(a0), b0, K) for x in spec["q"]]
                Am = flag_minors(flag, h, h, q, K)
                Bm1 = flag_minors(flag, [h[i] + q[i] for i in 1:5], h, q, K)
                Bv = [Bm1[i] - Am[i] for i in 1:length(Am)]
                i0 = findfirst(!iszero, Bv)
                if i0 === nothing
                    println("   p = ", p, ": residue root of degree ", degree(P), ": all B_i = 0 (residue pencil point): inconclusive")
                    allok = false; continue
                end
                lam = -Am[i0] * inv(Bv[i0])
                consistent = all(iszero(Am[i] + lam * Bv[i]) for i in 1:length(Am))
                f = [h[i] + lam * q[i] for i in 1:5]
                st, res = test_point(K, f)
                println("   p = ", p, ": residue root of degree ", degree(P), ": flag consistent ", consistent, ", ", st,
                        isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [z[3] for z in r[2]]) for r in res]))
                (consistent && !(st in (:all_excluded, :no_repeated_scale))) && (allok = false)
            end
            done = allok
            println("   => ", allok ? "all simple residue points excluded at this place" : "not settled at this place")
        end
    end
end
main()
