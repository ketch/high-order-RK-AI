# Q17: classification of every irreducible factor of Res_D(C, C_D) for the I-beta / II-alpha source:
# opening/vertical guards; the factor of the leading coefficient of C in D (place: degree 53 and squarefree);
# small factors exactly over the number field K0 = Q[a]/A (critical nodes, guards D t u, zero-scale order and
# a unit resultant of the reduced scale rows); large factors at residue places with own primes (unique node,
# all common residue scales, unit trace).
# usage: julia bwd_crit.jl STATE CURVE FACTORS PSTART
include(joinpath(@__DIR__, "src.jl"))
include(joinpath(@__DIR__, "places.jl"))
state = Symbol(ARGS[1]); Cd = read_curve(ARGS[2]); facfile = ARGS[3]; pstart = parse(Int, ARGS[4])
S, (av, Dv) = polynomial_ring(QQ, ["a", "D"])
Cs = sum(QQ(v) * av^i * Dv^j for ((i, j), v) in Cd)
CDs = derivative(Cs, 2)
Fr = fraction_field(S)
T_, s_, be_, n_, v_ = bwd_source(state, Fr(av), Fr(Dv))
tnum = numerator(T_); unum = denominator(T_)
P_, Q_ = scale_polys(Fr(Dv), T_, s_, be_, n_)
lP = reduce(lcm, [denominator(x) for x in P_]); lQ = reduce(lcm, [denominator(x) for x in Q_])
Pc = [numerator(x * lP) for x in P_]; Qc = [numerator(x * lQ) for x in Q_]
println(state, ": T = t/u with t factors ", factor(tnum), "; u bidegree (", degree(unum, 1), ",", degree(unum, 2), ")")
println("clearing factors of the scale rows: ", factor(lP), " ; ", factor(lQ))
# the scale resultant is C (multiplicity one) times factors of the guards a (a-1) (opening quadratic) (vertical) D t u
Sc, cc = polynomial_ring(S, "c")
ResPQ = resultant(sum(Pc[k] * cc^(k - 1) for k in 1:7), sum(Qc[k] * cc^(k - 1) for k in 1:8))
guardS = av * (av - 1) * (state == :Ib ? (2av^2 - 6av + 5) * (2av - 5) : (6av^2 - 15av + 10) * (av - 2)) * Dv * tnum * unum
for (g, e) in factor(ResPQ)
    if g == Cs || g == -Cs || (degree(g, 1) == 90 && degree(g, 2) == 54)
        println("scale resultant: the curve C with multiplicity ", e, " (equal to the input curve up to a constant: ", iszero(g * coeff(Cs, [90, 54]) - Cs * coeff(g, [90, 54])), ")")
    else
        println("scale resultant: factor bidegree (", degree(g, 1), ",", degree(g, 2), ") multiplicity ", e, ", divides the guard a(a-1)(opening)(vertical) D t u: ", divides(guardS, g)[1])
    end
end
Qa, xa = polynomial_ring(QQ, "a")
Za, za = polynomial_ring(ZZ, "a")
opening = state == :Ib ? xa * (xa - 1) * (2xa^2 - 6xa + 5) * (2xa - 5) : xa * (xa - 1) * (6xa^2 - 15xa + 10) * (xa - 2)
lcD = Qa([coeff(Cs, [i, 54]) for i in 0:90])
lc53 = Qa([coeff(Cs, [i, 53]) for i in 0:90])
facs = []
for l in eachline(facfile)
    w = parse.(BigInt, split(l))
    push!(facs, (Int(w[1]), Int(w[2]), Za([ZZ(x) for x in w[3:end]])))
end
println("factor classes: ", length(facs), "; total degree ", sum(m * d for (m, d, h) in facs))

h_int_of(hq) = map_coefficients(x -> numerator(x * reduce(lcm, [denominator(y) for y in coefficients(hq)])), hq; parent = Za)
function strip_nodes(g, q)
    while true
        w = gcd(g, q)
        degree(w) == 0 && return g
        g = divexact(g, w)
    end
end

function place_lc(h)
    p = pstart
    while true
        p = Int(next_prime(ZZ(p) + 1))
        for r in simple_roots(h, p)
            F = Nemo.Native.GF(p)
            RD, Dt = polynomial_ring(F, "D")
            Cb = at_first(Cd, F(r), RD)
            degree(Cb) == 53 || continue
            degree(gcd(Cb, derivative(Cb))) == 0 || continue
            return (p, r)
        end
    end
end

openz = map_coefficients(x -> numerator(x), opening; parent = Za)
function place_large(h; want = 2)
    out = []
    nok = 0
    p = pstart
    while nok < want
        p = Int(next_prime(ZZ(p) + 1))
        for r in simple_roots(h, p)
            iszero(mod(openz(ZZ(r)), p)) && continue
            F = Nemo.Native.GF(p)
            RD, Dt = polynomial_ring(F, "D")
            Cb = at_first(Cd, F(r), RD)
            degree(Cb) == 54 || continue
            g = gcd(Cb, derivative(Cb))
            degree(g) == 1 || continue
            D0 = Int(lift(ZZ, -coeff(g, 0) // coeff(g, 1)))
            iszero(F(D0)) && continue
            src = Fl -> begin
                av0 = Fl(r); Dv0 = Fl(D0)
                T, s, be, n, v = bwd_source(state, av0, Dv0)
                iszero(T) && error("T = 0")
                (Dv0, T, s, be, n)
            end
            res = try
                scale_trace_test(p, src)
            catch err
                (ok = false, why = string(err))
            end
            push!(out, (p, r, D0, res))
            if res.ok
                nok += 1
                break      # next prime
            end
        end
    end
    return out
end

for (m, d, h) in facs
    hq = map_coefficients(QQ, h; parent = Qa)
    if iszero(mod(opening, hq))
        println("degree ", d, " x ", m, ": divides the opening/vertical guard ", hq, " [excluded by quoted arguments]"); flush(stdout)
        continue
    end
    if iszero(mod(lcD, hq))
        p, r = place_lc(h)
        println("degree ", d, " x ", m, ": divides the leading coefficient of C in D; place (p,a) = (", p, ",", r,
                "): C has degree 53 and is squarefree there -> no affine critical node"); flush(stdout)
        continue
    end
    get(ENV, "ONLY_SMALL", "0") == "1" && (iszero(mod(lcD, hq)) || d > 70) && continue
    if d > 70
        res = place_large(h; want = 2)
        for (p, r, D0, rr) in res
            println("degree ", d, " x ", m, ": place (p,a,D) = (", p, ",", r, ",", D0, "): unique residue node; ",
                    rr.ok ? "scale gcd degree $(rr.gdeg), traces $(rr.taus)" : "FAILED: $(rr.why)")
            flush(stdout)
        end
        continue
    end
    # small factor: exact computation over K0 = Q[a]/h
    if d == 1
        K0 = QQ; alpha = -coeff(hq, 0) // coeff(hq, 1)
    else
        K0, alpha = number_field(hq, "alpha")
    end
    KD, Dk = polynomial_ring(K0, "D")
    ev(f) = evaluate(f, [KD(alpha), Dk])
    Ca = ev(Cs)
    degree(Ca) == 54 || error("degree drop on a small factor")
    # candidate repeated nodes from small polynomials only (no large gcd over the number field):
    # D = 0, t = 0, u = 0 (guards) and common zeros of the constant scale coefficients P_0, Q_0 (zero scale)
    tq = ev(tnum); uq = ev(unum)
    P0 = ev(Pc[1]); Q0 = ev(Qc[1])
    cands = [("D=0", gcd(Ca, Dk)), ("t=0", gcd(Ca, tq)), ("u=0", gcd(Ca, uq)), ("zero scale", gcd(Ca, gcd(P0, Q0)))]
    # negative control: drop the zero-scale candidates (environment variable DROP_ZERO=1)
    get(ENV, "DROP_ZERO", "0") == "1" && (cands = cands[1:3])
    Gall = one(KD)
    for (nm, g) in cands
        degree(g) > 0 && (Gall = lcm(Gall, divexact(g, gcd(g, derivative(g)))))
    end
    # E = number of roots of Ca (with multiplicity) at roots of Gall, N = number of distinct ones
    E = 0; h = Ca
    while true
        w = gcd(h, Gall)
        degree(w) == 0 && break
        E += degree(w); h = divexact(h, w)
    end
    N = degree(gcd(Ca, Gall))
    # place: residue gcd degree of C and C_D
    pl = nothing
    p = pstart
    while pl === nothing
        p = Int(next_prime(ZZ(p) + 1))
        for r in simple_roots(h_int_of(hq), p)
            F = Nemo.Native.GF(p)
            RD, Dt = polynomial_ring(F, "D")
            Cb = at_first(Cd, F(r), RD)
            degree(Cb) == 54 || continue
            pl = (p, r, degree(gcd(Cb, derivative(Cb))))
            break
        end
    end
    covered = pl[3] == E - N
    print("degree ", d, " x ", m, ": candidates ", [(nm, degree(g)) for (nm, g) in cands], "; repeated-root count at candidates E - N = ",
          E - N, "; residue gcd(C, C_D) degree at (p,a) = (", pl[1], ",", pl[2], "): ", pl[3], covered ? " -> all repeated roots are candidates" : " -> NOT ALL COVERED")
    flush(stdout)
    # remaining candidates after the guards D t u
    G3 = strip_nodes(strip_nodes(strip_nodes(Gall, Dk), tq), uq)
    if degree(G3) == 0
        println("; every candidate violates D t u != 0")
        flush(stdout)
        continue
    end
    Gs = G3 * inv(leading_coefficient(G3))
    unitmod(x) = !iszero(mod(x, Gs)) && degree(gcd(mod(x, Gs), Gs)) == 0
    Pa = [mod(ev(x), Gs) for x in Pc]; Qa_ = [mod(ev(x), Gs) for x in Qc]
    k = 0
    while k < 6 && iszero(Pa[k + 1]) && iszero(Qa_[k + 1]); k += 1; end
    okden = unitmod(ev(lP)) && unitmod(ev(lQ)) && unitmod(uq) && unitmod(Dk) && unitmod(tq)
    lcunit = unitmod(Pa[7])
    Rq, proj = residue_ring(KD, Gs)
    pr = [proj(x) for x in Pa[(k + 1):7]]; qr = [proj(x) for x in Qa_[(k + 1):8]]
    dp = length(pr) - 1; dq = length(qr) - 1; NN = dp + dq
    Msyl = zero_matrix(Rq, NN, NN)
    for i in 1:dq, j in 0:dp
        Msyl[i, i + dp - j] = pr[j + 1]
    end
    for i in 1:dp, j in 0:dq
        Msyl[dq + i, i + dq - j] = qr[j + 1]
    end
    rs = det(Msyl)
    rsu = unitmod(lift(rs))
    mult = 0; hh = Ca
    while iszero(mod(hh, Gs)); hh = divexact(hh, Gs); mult += 1; end
    println("; remaining zero-scale candidate of degree ", degree(Gs), " over K0, multiplicity ", mult, " in C; zero-scale order ", k,
            " in both rows; guards and clearing factors units: ", okden, "; leading coefficient of the reduced P a unit: ", lcunit,
            "; resultant of the reduced rows (degrees ", dp, ", ", dq, ") a unit: ", rsu, (okden && lcunit && rsu) ? " -> only the zero scale" : " -> NOT EXCLUDED HERE")
    flush(stdout)
end
println("done"); flush(stdout)
