# Q14: the five I-alpha node sections D = 2, D+T = 0, T = 2D, D = 2T, D+T = 1 (round3.md, "The six finite
# B-B pairs"), and the (D,c) model giving deg c = 18 on the source normalization (round4.md "Global sizes").
# usage: julia ia_sections.jl data/C_ia.txt PSTART
include(joinpath(@__DIR__, "src.jl"))
include(joinpath(@__DIR__, "places.jl"))
Cd = read_curve(ARGS[1]); pstart = parse(Int, ARGS[2])
S, (Dv, Tv) = polynomial_ring(QQ, ["D", "T"])
Cs = sum(QQ(v) * Dv^i * Tv^j for ((i, j), v) in Cd)
Fr = fraction_field(S)
s_, be_, n_ = ia_source(Fr(Dv), Fr(Tv))
P_, Q_ = scale_polys(Fr(Dv), Fr(Tv), s_, be_, n_)
lP = reduce(lcm, [denominator(x) for x in P_]); lQ = reduce(lcm, [denominator(x) for x in Q_])
Pc = [numerator(x * lP) for x in P_]; Qc = [numerator(x * lQ) for x in Q_]
println("clearing factors: ", factor(lP), " ; ", factor(lQ))
guard = Dv * Tv * (Dv - 1) * (Tv - 1) * (Dv - Tv)
Qx, X = polynomial_ring(QQ, "X")
Zx, Xz = polynomial_ring(ZZ, "X")
sections = [("D=2", QQ(2) + 0 * X, X), ("D+T=0", X, -X), ("T=2D", X, 2 * X), ("D=2T", 2 * X, X), ("D+T=1", X, 1 - X)]
subst(h, Dx, Tx) = evaluate(h, [Dx, Tx])
for (name, Dx, Tx) in sections
    eq = subst(Cs, Dx, Tx)
    gq = subst(guard, Dx, Tx)
    println("== section ", name, ": C restricted has degree ", degree(eq))
    for (L, m) in factor(eq)
        degree(L) == 0 && continue
        if iszero(mod(gq, L))
            println("  factor degree ", degree(L), " mult ", m, ": on the guard (boundary) ", L)
            continue
        end
        # exact c-power stripping on the orbit
        Pr = [subst(x, Dx, Tx) for x in Pc]; Qr = [subst(x, Dx, Tx) for x in Qc]
        sP = 0; while iszero(mod(Pr[sP + 1], L)); sP += 1; end
        sQ = 0; while iszero(mod(Qr[sQ + 1], L)); sQ += 1; end
        topP = iszero(mod(Pr[7], L)); topQ = iszero(mod(Qr[8], L))
        if degree(L) <= 2
            # exact computation over the number field K = Q[X]/L
            K, r = number_field(L, "r")
            Dk = evaluate(Dx, r); Tk = evaluate(Tx, r)
            s, be, n = ia_source(Dk, Tk)
            P, Q = scale_polys(Dk, Tk, s, be, n)
            Kc, cc = polynomial_ring(K, "c")
            Pk = Kc(P[(sP + 1):end]); Qk = Kc(Q[(sQ + 1):end])
            g = gcd(Pk, Qk)
            println("  factor degree ", degree(L), " mult ", m, " = ", L, ": exact over Q[X]/L: c-powers removed (", sP, ",", sQ,
                    "), remaining scale degrees (", degree(Pk), ",", degree(Qk), "), gcd degree ", degree(g),
                    degree(g) == 0 ? " -> no nonzero common scale" : " -> needs trace test")
            degree(g) == 0 && continue
        end
        # residue place with own primes
        p = pstart; done = false
        while !done
            p = Int(next_prime(ZZ(p) + 1))
            Lz = map_coefficients(x -> numerator(x * reduce(lcm, [denominator(y) for y in coefficients(L)])), L; parent = Zx)
            for r in simple_roots(Lz, p)
                F = Nemo.Native.GF(p)
                D0 = evaluate(map_coefficients(x -> F(numerator(x)) // F(denominator(x)), Dx), F(r))
                T0 = evaluate(map_coefficients(x -> F(numerator(x)) // F(denominator(x)), Tx), F(r))
                gok = !iszero(D0) && !iszero(T0) && !iszero(D0 - 1) && !iszero(T0 - 1) && !iszero(D0 - T0)
                gok || continue
                d0 = Int(lift(ZZ, D0)); t0 = Int(lift(ZZ, T0))
                src = Fl -> begin
                    Dq = Fl(d0); Tq = Fl(t0)
                    s, be, n = ia_source(Dq, Tq)
                    (Dq, Tq, s, be, n)
                end
                res = try
                    scale_trace_test(p, src; sP = sP, sQ = sQ)
                catch err
                    (ok = false, why = string(err))
                end
                if res.ok
                    println("  factor degree ", degree(L), " mult ", m, ": c-powers removed (", sP, ",", sQ, "); place (p,D,T) = (", p, ",", d0, ",", t0,
                            "): scale gcd degree ", res.gdeg, ", traces ", res.taus)
                    done = true; break
                end
            end
        end
    end
end
# ---- the (D, c) model: eliminate T from the scale rows ----
STc, (Dw, cw) = polynomial_ring(QQ, ["D", "c"])
RT, Tw = polynomial_ring(STc, "T")
toT(row) = sum(evaluate(row[k], [RT(Dw), Tw]) * RT(cw)^(k - 1) for k in 1:length(row))
PT = toT(Pc); QT = toT(Qc)
println("T-degrees of the scale rows: ", degree(PT), ", ", degree(QT))
t0 = time()
Rdc = resultant(PT, QT)
println("Res_T(P,Q) in (D,c): bidegree (", degree(Rdc, 1), ",", degree(Rdc, 2), "), ", round(time() - t0, digits = 1), " s")
facs = factor(Rdc)
mixed = [(g, e) for (g, e) in facs if degree(g, 1) > 0 && degree(g, 2) > 0]
println("factors: ", [((degree(g, 1), degree(g, 2)), e) for (g, e) in facs])
println("mixed factors: ", [((degree(g, 1), degree(g, 2)), e) for (g, e) in mixed])
# a point of the source at a residue place: D0 = 3 at p = 1000003, simple root T0, c0 = gcd root
p = 1000003; F = Nemo.Native.GF(p)
RF, TF = polynomial_ring(F, "T")
for D0 in 3:20
    Cb = sum(F(v) * F(D0)^i * TF^j for ((i, j), v) in Cd)
    rts = [r for r in roots(Cb) if !iszero(derivative(Cb)(r))]
    isempty(rts) && continue
    T0 = rts[1]
    s, be, n = ia_source(F(D0), T0)
    P, Q = scale_polys(F(D0), T0, s, be, n)
    Rc, cF = polynomial_ring(F, "c")
    g = gcd(Rc(P), Rc(Q))
    degree(g) == 1 || continue
    c0 = -coeff(g, 0) // coeff(g, 1)
    vals = [evaluate(map_coefficients(x -> F(numerator(x)) // F(denominator(x)), h), [F(D0), c0]) for (h, e) in facs]
    println("source point (p,D,T,c) = (", p, ",", D0, ",", T0, ",", c0, "): factor values ", [(degree(h, 1), degree(h, 2), iszero(v) ? "ZERO" : "unit") for ((h, e), v) in zip(facs, vals)])
    break
end
