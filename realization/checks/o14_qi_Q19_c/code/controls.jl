# Controls for ff.jl: julia --project=env controls.jl regular_polys.txt boundary-bases.json
#  1. homogeneous sextic discriminant: degree-drop (quintic) convention, double drop, planted repeated roots [X]
#  2. own universal minors against a direct rational 7x6 matrix at random points; the end polynomial K [X]
#  3. a place where W drops degree is rejected (base k = 1/2) [X]
#  4. the place test detects planted common roots: W times a removed v5 factor, and W times an irreducible
#     factor P of D_*(1/2, x) at which the scale sextic has a repeated nonzero root with rank six [X]
include("ff.jl")
using Random
Random.seed!(20261213)

function main()
    C, v = load_data(ARGS[1])
    bases = load_bases(ARGS[2])
    minorsU = universal_minors(); minorsT = terms_of.(minorsU)
    D6 = universal_disc6(); D5 = universal_disc5(); D6T = terms_of(D6)

    # ---- 1. discriminant conventions
    sub6 = evaluate(D6, [aa[1:6]; zero(RA)])
    r = divexact(sub6, aa[6]^2 * D5)
    println("[X] Disc_6(a_0..a_5, 0) = (", r, ") * a_5^2 * Disc_5(a_0..a_5): ", is_constant(r) && !iszero(r))
    sub66 = evaluate(D6, [aa[1:5]; zero(RA); zero(RA)])
    println("[X] Disc_6(a_0..a_4, 0, 0) = 0 identically: ", iszero(sub66))
    Rc, c = polynomial_ring(QQ, "c")
    coeffs_of(f, n) = [coeff(f, i) for i in 0:n]
    evD(a) = evaluate(D6, a)
    ok = true
    for trial in 1:20
        rr = QQ(rand(-50:50), rand(1:9)); rr == 0 && (rr = QQ(1))
        q4 = sum(QQ(rand(-9:9)) * c^i for i in 0:4) + c^4
        f = (c - rr)^2 * q4
        ok &= iszero(evD(coeffs_of(f, 6)))                        # planted double nonzero root
        q3 = sum(QQ(rand(-9:9)) * c^i for i in 0:3) + 5 * c^3
        ok &= iszero(evD(coeffs_of((c - rr)^2 * q3, 6)))          # quintic (degree drop 1) with double root
        g = sum(QQ(rand(-9:9)) * c^i for i in 0:6) + 7 * c^6
        ok &= (iszero(evD(coeffs_of(g, 6))) == (degree(gcd(g, derivative(g))) > 0))
        ok &= iszero(evD(coeffs_of(c^2 * q4, 6)))                 # double root at c = 0 is also detected
    end
    println("[X] planted repeated roots (nonzero, quintic case, at c = 0) give Disc_6 = 0, random sextics agree with gcd(f, f'): ", ok)

    # ---- 2. minors against a direct matrix computation, and K
    Bmon(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))
    okK = all(sum(Kend[i] * Bmon(i, j) for i in 1:7) == 0 for j in 1:6) && sum(Kend) == 1 && Kend[1] == 1
    println("[X] end polynomial K: B(K, t^j) = 0 for j = 1..6, K(1) = 1, K'(0) = 1: ", okK)
    okm = true
    for trial in 1:10
        vr = [QQ(rand(-20:20), rand(1:5)) for _ in 1:5]
        Rt, t = polynomial_ring(QQ, "t")
        f = sum(vr[i] * t^i for i in 1:5)
        Jt(p) = integral(p)
        cols = [f, t * f, t^2 * f, Jt(f), t * Jt(f), Jt(Jt(f))]
        M = matrix(QQ, 7, 6, [coeff(cols[cc], r) for r in 1:7 for cc in 1:6])
        mdir = [(-1)^(r - 1) * det(M[[s for s in 1:7 if s != r], :]) for r in 1:7]
        muni = [evaluate(m, vr) for m in minorsU]
        okm &= (mdir == muni)
        # sanity: the signed cofactor vector is a left null vector of M
        okm &= all(sum(mdir[r] * M[r, cc] for r in 1:7) == 0 for cc in 1:6)
    end
    println("[X] universal minors agree with direct 7x6 determinants at 10 random rational shapes (and annihilate the columns): ", okm)

    # ---- 3. degree drop of W at a place is rejected (base k = 1/2)
    L = bases[1]; @assert L == 2 * alpha - 1
    W = fibre(C, L)
    removed = Any[]
    while true
        g = exact_gcd(W, :v5, v, L, minorsT, io = devnull); g === nothing && break
        Q, Rm = divrem_K0(W, g, L); @assert isz(Rm); W = trim(Q); push!(removed, g)
    end
    lcW = coeff(W[end], 0)   # rational (degree-one field)
    fac = factor(numerator(lcW))
    ps = sort([Int(pp) for (pp, _) in fac if pp > 7 && pp < 2^62])
    println("  lc(W) at k = 1/2 has numerator primes > 7: ", ps)
    for p in ps
        k0 = Int(Nemo.data(inv(Nemo.Native.GF(p)(2))))
        r = place_test(W, removed, v, L, p, k0, minorsT, D6T, interp = false)
        println("[X] place (", p, ", ", k0, "): ", r.why, " -> rejected: ", !r.ok)
    end

    # ---- 4a. planted common root at a removed v5 factor (D = v1^10 v5^5 D_* vanishes there)
    for g in removed[1:1]
        Wp = trim(mul_K0(W, g, L))
        for (p, k0) in [(1009, 505), (1000003, 500002)]
            r = place_test(Wp, removed, v, L, p, k0, minorsT, D6T, interp = false)
            println("[X] planted W * (removed v5 factor) at (", p, ", ", k0, "): ", r.ok ? "PASS (control FAILED)" : "detected: $(r.why)")
        end
    end
    # ---- 4b. planted genuine repeated NONZERO scale with rank six and v1 v5 != 0 on the fibre k = 1/2:
    # P = an irreducible factor of D_*(1/2, x) over Q coprime to m_0, m_6, v1, v5; plant W * P.
    Qx, X = polynomial_ring(QQ, "X")
    k0q = QQ(1, 2)
    vx = [sum(evaluate(v[i][j+1], k0q) * X^j for j in 0:length(v[i])-1) for i in 1:5]
    mx = [evaluate(m, vx) for m in minorsU]
    ax = [Kend[i] * mx[i] for i in 1:7]
    Dx = evaluate(D6, ax)
    Dst = divexact(Dx, vx[1]^10 * vx[5]^5)
    println("  D(1/2, x): degree ", degree(Dx), "; D_* = D / (v1^10 v5^5): degree ", degree(Dst))
    t0 = time()
    fac = factor(Dst)
    cand = sort([(degree(f), f) for (f, e) in fac if degree(f) > 0], by = first)
    println("  factor degrees of D_*(1/2, x): ", [(degree(f), e) for (f, e) in fac if degree(f) > 0], " (", round(time() - t0, digits = 1), " s)")
    P = nothing
    for (d, f) in cand
        if all(degree(gcd(f, h)) == 0 for h in (mx[1], mx[7], vx[1], vx[5]))
            P = f; break
        end
    end
    @assert P !== nothing
    println("  planted factor P of degree ", degree(P), ": coprime to m_0, m_6, v_1, v_5 (so rank six, full scale degree six, ",
            "nonzero constant scale coefficient, and Disc_6 = 0: a repeated nonzero scale at every root)")
    Pk = [QA(coeff(P, j)) for j in 0:degree(P)]
    Wp = trim(mul_K0(W, Pk, L))
    for (p, k0) in [(1009, 505), (1013, 507), (1000003, 500002)]
        r = place_test(Wp, removed, v, L, p, k0, minorsT, D6T, interp = true)
        println("[X] planted W * P at (", p, ", ", k0, "): ", r.ok ? "PASS (control FAILED)" : "detected: $(r.why)",
                "; interpolated D gives gcd degree ", r.g_interp)
    end
end
main()
