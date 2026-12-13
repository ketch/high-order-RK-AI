# Gaps 1 and 2 of check D_a: common-quartic component of ordinary II-beta F2 (chart 3 F2), branch 2 (A1).
# Component: E(k,x) = 0 (the (3,3) cubic), shape f = (t - z) q_*, q_* = t(t-1)(t-k)(t-x), tail T3(k,x,z) = 0
# (the (10,8,3) factor of det[Q(f), J^2 q], q the chart quartic).  Set-up as in D_a's cq2a.jl / cq2c.jl.
#
# Part A (gap 2): the three (base, x) pairs at which T3 vanishes identically in z:
#   2k-3 (x = 2), 9k^2-23k+15 (x = 5-3k), 18k^3-39k^2+25k-3 (x = 1/2).
#   Exact Disc*(z) = Disc/z^10 over K = Q[k]/L (interpolation at 61 points, degree <= 55 before division, checked at
#   the unused points), then a degree-one place test: every residue root z0 of the reduced Disc*(z) (which keeps
#   its exact degree) gets the branch-2 test on the residue shape (t - z0) q_*(k0, x0).
# Part B (gap 1): the factors L_42 and 18k^2-37k+20 of the projection.  Exact rank-loss points over K = Q[k]/L:
#   roots x0 in K of E(kappa, x), then gcd over K[z] of T3(kappa,x0,z) and the seven signed minors M_j.
#   Then place tests at several degree-one places: the residue fibre {E(k0,x) = 0, T3(k0,x,z) = 0}, every point
#   tested; the rank-loss residue points are matched with the reductions of the exact rank-loss points
#   (simple residue point => unique characteristic-zero point over it).
# usage: julia cq_exact.jl chart3_F2.json cq_factors.txt
include("common.jl")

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
Tfull = det_lap(hcat(Q, J2q))
T3 = first(g for (g, e) in factor(Tfull) if degree(g, 3) == 3)
println("T3 degrees (k,x,z) = ", (degree(T3, 1), degree(T3, 2), degree(T3, 3)))
Msym = signedM(fsym)

facs = [(parse(Int, split(l)[1]), parse(Int, split(l)[2]), [parse(BigInt, y) for y in split(split(l)[3], ",")]) for l in eachline(ARGS[2])]
Qt, tt = polynomial_ring(QQ, "tt")
function basefield(cs)
    L = sum(QQ(cs[i+1]) * tt^i for i in 0:length(cs)-1)
    if degree(L) == 1
        return L, QQ, -coeff(L, 0) // coeff(L, 1)
    end
    K, kap = number_field(L, "kap")
    L, K, kap
end
# element of K (number field or QQ) reduced at the place kappa -> k0 in F
function redK(y, F, k0)
    y isa QQFieldElem && return redq(F, y)
    s = zero(F)
    for i in 0:degree(parent(y)) - 1
        s += redq(F, coeff(y, i)) * k0^i
    end
    s
end
# all primes p > p0 with a simple root k0 of L mod p (degree-one place), coefficients integral
function places(L, p0, n)
    out = []
    p = p0
    while length(out) < n
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p); Fy, Y = polynomial_ring(F, "Y")
        any(iszero(F(denominator(coeff(L, i)))) for i in 0:degree(L)) && continue
        Lb = sum(redq(F, coeff(L, i)) * Y^i for i in 0:degree(L))
        degree(Lb) == degree(L) || continue
        rts = [r for r in roots(Lb) if !iszero(evaluate(derivative(Lb), r))]
        isempty(rts) || push!(out, (p, rts[1]))
    end
    out
end

parts = length(ARGS) >= 3 ? ARGS[3:end] : ["A", "B9", "B5"]
println("\n=== Part A: points where the tail vanishes identically in z ===")
"A" in parts && for (cs, rname, rfun) in (([-3, 2], "2", kp -> 2 * one(parent(kp))), ([15, -23, 9], "5 - 3k", kp -> 5 - 3 * kp),
                          ([-3, 25, -39, 18], "1/2", kp -> inv(parent(kp)(2))))
    L, K, kap = basefield(cs)
    r = rfun(kap)
    println("base ", L, ", x = ", rname)
    Kz, Z = polynomial_ring(K, "Z")
    println("  E(kappa, x0) = 0: ", iszero(evalpoly(E, [kap, r, zero(K)], K)))
    T3z = evalpoly(T3, [Kz(kap), Kz(r), Z], Kz)
    println("  T3(kappa, x0, z) identically zero: ", iszero(T3z))
    fz = [evalpoly(P, [Kz(kap), Kz(r), Z], Kz) for P in fsym]
    zs = [K(i) for i in -30:30]
    vals = [hdisc([evaluate(c, z0) for c in fz], K) for z0 in zs]
    D = interpolate(Kz, zs[1:56], vals[1:56])
    @assert degree(D) <= 55
    @assert all(evaluate(D, zs[i]) == vals[i] for i in 57:61)
    @assert !iszero(D)
    Dst = divexact(D, Z^10)
    println("  exact Disc* degree ", degree(Dst), " (interpolated at 56 points, checked at 5 more)")
    Mz = signedM(fz)
    println("  exact gcd(Disc*, M_1..M_7) degree ", degree(reduce(gcd, vcat([Dst], Mz))),
            "; gcd(Disc*, f_1 f_5) degree ", degree(gcd(Dst, fz[1] * fz[5])))
    settled = false
    for (p, k0) in places(L, 100000, 6)
        F = GF(p); Fz, Zb = polynomial_ring(F, "Zb")
        Dres = sum(redK(coeff(Dst, i), F, k0) * Zb^i for i in 0:degree(Dst))
        if degree(Dres) != degree(Dst)
            println("  p = ", p, ": leading coefficient not a unit, next place"); continue
        end
        x0 = redK(r, F, k0)
        qv = [evalpoly_red(P, [F(k0), x0, zero(F)], F, F) for P in qs]
        allok = true
        for (Pz, mz) in factor(Dres)
            K2, z0 = degree(Pz) == 1 ? (F, -coeff(Pz, 0) * inv(coeff(Pz, 1))) : finite_field(Pz, "z")
            qK = [K2(c) for c in qv]
            fb = [-z0 * qK[1], qK[1] - z0 * qK[2], qK[2] - z0 * qK[3], qK[3] - z0 * qK[4], qK[4]]
            st, res = test_point(K2, fb)
            println("  p = ", p, " k0 = ", k0, ": residue z-factor degree ", degree(Pz), " mult ", mz, ": ", st, summ(res))
            excluded_status(st) || (allok = false)
        end
        println("  => ", allok ? "EXCLUDED at this place" : "not settled at this place")
        flush(stdout)
        if allok
            settled = true; break
        end
    end
    settled || println("  => NOT SETTLED")
end

println("\n=== Part B: rank-loss points over L_42 and 18k^2-37k+20 ===")
for idx in (9, 5)
    string("B", idx) in parts || continue
    d, e, cs = facs[idx]
    L, K, kap = basefield(cs)
    println("factor #", idx, ": degree ", d, ", multiplicity ", e)
    Kx, X = polynomial_ring(K, "X")
    Ex = evalpoly(E, [Kx(kap), X, zero(Kx)], Kx)
    Kz, Z = polynomial_ring(K, "Z")
    # auxiliary Res_z(T3, M_1) as a polynomial in x over K (formal z-degrees 3 and 5; x-degree <= 5*8 + 3*5 = 55),
    # by interpolation at 56 points, checked at 10 more
    t0 = time()
    xs = [K(i) for i in -33:32]
    function rz(xv)
        a = [coeff(evalpoly(T3, [Kz(kap), Kz(xv), Z], Kz), i) for i in 0:3]
        b = [coeff(evalpoly(Msym[1], [Kz(kap), Kz(xv), Z], Kz), i) for i in 0:5]
        det(sylv(a, b, K))
    end
    @assert maximum(degree(evalpoly(Msym[1], [Kz(kap), Kz(K(3)), Z], Kz)) for _ in 1:1) <= 5
    Rv = [rz(xv) for xv in xs]
    Rx = interpolate(Kx, xs[1:56], Rv[1:56])
    @assert all(evaluate(Rx, xs[i]) == Rv[i] for i in 57:66)
    G = gcd(Ex, Rx)
    println("  Res_z(T3, M_1) in K[x]: degree ", degree(Rx), " (", round(time() - t0, digits = 1), " s); gcd with E(kappa, x): degree ", degree(G))
    rx = typeof(kap)[]
    if degree(G) == 1
        push!(rx, -coeff(G, 0) * inv(coeff(G, 1)))
    elseif degree(G) >= 2
        # x = 0 is a root of E only over 18k^2-37k+20 (f_1 = 0 there); remove it and retry
        if iszero(coeff(G, 0))
            println("  x = 0 divides the gcd (f_1 = k x z = 0 there)")
            G2 = divexact(G, X)
            while iszero(coeff(G2, 0)) && degree(G2) > 0
                G2 = divexact(G2, X)
            end
            degree(G2) == 1 && push!(rx, -coeff(G2, 0) * inv(coeff(G2, 1)))
            degree(G2) >= 2 && println("  WARNING: remaining gcd of degree ", degree(G2))
        else
            println("  WARNING: gcd of degree ", degree(G))
        end
    end
    exact = []
    xzero = iszero(evaluate(Ex, zero(K)))
    println("  x = 0 is a root of E(kappa, x): ", xzero, xzero ? string(" (simple: ", !iszero(evaluate(derivative(Ex), zero(K))), ")") : "")
    for x0 in rx
        T3z = evalpoly(T3, [Kz(kap), Kz(x0), Z], Kz)
        fz = [evalpoly(P, [Kz(kap), Kz(x0), Z], Kz) for P in fsym]
        Mz = [evalpoly(P, [Kz(kap), Kz(x0), Z], Kz) for P in Msym]
        Gz = reduce(gcd, vcat([T3z], Mz))
        println("  x0 in K (x0 = 0: ", iszero(x0), "): E(kappa, x0) = 0: ", iszero(evaluate(Ex, x0)), "; deg T3 = ", degree(T3z), ", deg gcd(T3, M_1..M_7) = ", degree(Gz))
        if degree(Gz) == 1
            z0 = -coeff(Gz, 0) * inv(coeff(Gz, 1))
            fv = [evaluate(c, z0) for c in fz]
            ok = all(iszero, signedM(fv)) && iszero(evaluate(T3z, z0)) && !all(iszero, fv)
            mult = 0; Tq = T3z
            while iszero(evaluate(Tq, z0))
                mult += 1; Tq = divexact(Tq, Z - z0)
            end
            println("    exact rank-loss point: all M_j = 0, T3 = 0, f != 0: ", ok, "; f_1 f_5 != 0: ", !iszero(fv[1] * fv[5]),
                    "; multiplicity of z0 in T3(kappa, x0, z): ", mult)
            ok && push!(exact, (x0, z0))
        elseif degree(Gz) > 1
            println("    WARNING: gcd of degree ", degree(Gz))
        end
    end
    println("  exact rank-loss points over kappa with x0, z0 in K: ", length(exact))
    nset = 0
    for (p, k0) in places(L, 100000, 8)
        F = GF(p); Fx, Xb = polynomial_ring(F, "Xb")
        Eb = evalpoly_red(E, [Fx(k0), Xb, zero(Fx)], Fx, F)
        degree(Eb) == 3 || (println("  p = ", p, ": E drops degree, skipped"); continue)
        redpts = [(redK(x0, F, k0), redK(z0, F, k0)) for (x0, z0) in exact if !(xzero && iszero(x0))]
        allok = true; rl = 0; matched = 0
        for (Px, mx) in factor(Eb)
            K1, x0b = degree(Px) == 1 ? (F, -coeff(Px, 0) * inv(coeff(Px, 1))) : finite_field(Px, "x")
            K1z, Zb = polynomial_ring(K1, "Zb")
            if xzero && degree(Px) == 1 && mx == 1 && iszero(x0b)
                println("  p = ", p, " k0 = ", k0, ": x-factor x (simple): the reduction of the exact simple root x = 0, every point over it has f_1 = k x z = 0: excluded")
                continue
            end
            Tb = evalpoly_red(T3, [K1z(K1(k0)), K1z(x0b), Zb], K1z, F)
            if degree(Tb) < 3
                println("  p = ", p, ": x-factor degree ", degree(Px), ": tail drops z-degree (degenerate)"); allok = false; continue
            end
            qv = [evalpoly_red(P, [K1(k0), x0b, zero(K1)], K1, F) for P in qs]
            for (Pz, mz) in factor(Tb)
                K2, z0b = degree(Pz) == 1 ? (K1, -coeff(Pz, 0) * inv(coeff(Pz, 1))) : finite_field(Pz, "z")
                qK = [K2(c) for c in qv]
                fb = [-z0b * qK[1], qK[1] - z0b * qK[2], qK[2] - z0b * qK[3], qK[3] - z0b * qK[4], qK[4]]
                st, res = test_point(K2, fb)
                note = ""
                if st == :rank_loss
                    rl += 1
                    simple = (mx == 1 && mz == 1 && degree(Px) == 1 && degree(Pz) == 1)
                    m = degree(Px) == 1 && degree(Pz) == 1 ? count(pt -> pt == (x0b, z0b), redpts) : 0
                    matched += (simple && m == 1) ? 1 : 0
                    note = string(" simple ", simple, ", exact rank-loss points reducing here ", m)
                    (simple && m == 1) || (allok = false)
                elseif !excluded_status(st)
                    allok = false
                end
                println("  p = ", p, " k0 = ", k0, ": x-factor degree ", degree(Px), " mult ", mx, ", z-factor degree ", degree(Pz),
                        " mult ", mz, ": ", st, summ(res), note)
            end
        end
        allok = allok && matched == length(redpts)
        println("  => ", allok ? "EXCLUDED at this place (every residue point: no repeated scale, all openings fail, or the reduction of an exact rank-loss point, simple)" : "not settled at this place")
        flush(stdout)
        allok && (nset += 1)
        nset >= 2 && break
    end
    println("  => places settling factor #", idx, ": ", nset)
end
