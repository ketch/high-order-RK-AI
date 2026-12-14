# Controls for the building blocks (symbolic minors, divisibility, Dbin, Int kernel vs symbolic).
# Usage: julia controls1.jl chart.txt
include("common.jl")
using Random

function main()
    Random.seed!(20261214)
    S, vs, Q, M = symbolic_minors()
    println("[X] symbolic minors: total degrees ", [total_degree(m) for m in M], ", terms ", [length(m) for m in M])
    # divisibility: v1-orders of m_0..m_6 at least 0,1,2,2,2,2,2; v5-order at least 1 for m_0..m_5
    v1, v5 = vs[1], vs[5]
    want1 = [0, 1, 2, 2, 2, 2, 2]
    for i in 0:6
        e1 = minimum(exponent_vector(M[i+1], t)[1] for t in 1:length(M[i+1]))
        e5 = minimum(exponent_vector(M[i+1], t)[5] for t in 1:length(M[i+1]))
        println("  m_$i: min v1-exponent $e1 (need >= $(want1[i+1])), min v5-exponent $e5 (need >= $(i < 6 ? 1 : 0))")
        @assert e1 >= want1[i+1]
        @assert i == 6 || e5 >= 1
    end
    A, as, Db = symbolic_dbin()
    println("[X] Dbin: total degree ", total_degree(Db), ", terms ", length(Db))
    @assert all(sum(exponent_vector(Db, t)) == 10 for t in 1:length(Db))
    @assert all(sum((i - 1) * e for (i, e) in enumerate(exponent_vector(Db, t))) == 30 for t in 1:length(Db))
    println("  every monomial has sum e_i = 10 and sum i e_i = 30 (isobaric)")
    # relation with the classical discriminant: a_6 * Dbin = const * Res(Phi, Phi') at random integer points
    Zc, c = polynomial_ring(ZZ, "c")
    ratios = Set{QQFieldElem}()
    for trial in 1:5
        avals = [ZZ(rand(-20:20)) for _ in 0:6]
        avals[7] == 0 && (avals[7] = ZZ(3))
        phi = sum(avals[i+1] * c^i for i in 0:6)
        r = resultant(phi, derivative(phi))
        d = evaluate(Db, avals)
        push!(ratios, QQ(avals[7] * d) // QQ(r))
    end
    println("  a_6 Dbin / Res(Phi, Phi') at 5 random points: ", ratios)
    @assert length(ratios) == 1
    # known answers: repeated root gives 0; distinct roots nonzero; also a_6 = 0 (binary root at infinity)
    phi1 = (c - 1)^2 * (c - 2) * (c - 3) * (c - 4) * (c - 5)
    phi2 = (c - 1) * (c - 2) * (c - 3) * (c - 4) * (c - 5) * (c - 6)
    phi3 = (c - 1) * (c - 2) * (c - 3) * (c - 4) * (c - 5)            # degree 5: root at infinity, simple
    phi4 = (c - 1)^2 * (c - 3) * (c - 4) * (c - 5)                    # degree 5 with a double root
    for (nm, ph, want0) in (("double root", phi1, true), ("distinct", phi2, false), ("deg 5 simple", phi3, false),
                            ("deg 5 double", phi4, true))
        av = [coeff(ph, i) for i in 0:6]
        d = evaluate(Db, av)
        println("  control $nm: Dbin = $d")
        @assert iszero(d) == want0
    end
    # Int kernel vs symbolic, mod p
    p = 65537
    kc = KernelConsts(p)
    F = Native.GF(p)
    Qw = zeros(Int, 7, 6); W = zeros(Int, 6, 6); Sy = zeros(Int, 10, 10); m = zeros(Int, 7)
    for trial in 1:200
        v = rand(0:p-1, 5)
        minors_int!(m, v, kc, Qw, W)
        ms = [evaluate(change_base_ring(F, M[i]), [F(x) for x in v]) for i in 1:7]
        @assert all(F(m[i]) == ms[i] for i in 1:7)
        a = [mod(kc.K[i] * m[i], p) for i in 1:7]
        d1 = dbin_int(a, p, Sy)
        d2 = evaluate(change_base_ring(F, Db), [F(x) for x in a])
        @assert F(d1) == d2
    end
    println("[M] Int kernel minors and Dbin agree with the symbolic polynomials at 200 random points mod $p")
    # chart: v1, v5 divisibility of nothing; check guard list against v
    chart = read_chart(ARGS[1])
    println("chart polynomials: ", sort(collect(keys(chart))))
    println("guard3 == v5: ", Set(chart["guard3"]) == Set(chart["v5"]), ", guard4 == v1: ", Set(chart["guard4"]) == Set(chart["v1"]),
            ", guard5 == v5: ", Set(chart["guard5"]) == Set(chart["v5"]))
    println("guard0..2: ", chart["guard0"], " ", chart["guard1"], " ", chart["guard2"])
end

main()
