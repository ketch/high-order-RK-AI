# Checker B (o14_bb_inputs_b), item 2: degrees of the coordinate functions on the source curve, by counting the
# points of the guarded source on generic level sets modulo a prime.  Own source equations (src_own.jl).
#
# usage: julia degrees.jl STATE p nsamples seed [TABLE]
#   STATE Ib | IIa: coordinates (a, D, c); Ia: coordinates (D, T, c).  TABLE (optional): the round-5 source table,
#   whose first form C is compared with the curve components found here (Ib, IIa only).
#
# For a coordinate function x in {first, second, c} and a random value x0 in F_p we compute every geometric point
# of the guarded source with x = x0: solutions of P = Q = 0 (the two cleared scale polynomials, in the two plane
# coordinates and c) at which no guard vanishes and c != 0.  The plane coordinate not fixed is eliminated by a
# resultant, every irreducible factor of the resultant is examined over its residue field, and the points are
# counted with the degree of their residue field.
include(joinpath(@__DIR__, "src_own.jl"))
using Random

st = ARGS[1]; p = parse(Int, ARGS[2]); nsamp = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
tablef = length(ARGS) >= 5 ? ARGS[5] : ""
F = Nemo.Native.GF(p)
S, (X1, X2) = polynomial_ring(F, st == "Ia" ? ["D", "T"] : ["a", "D"])
Fr = fraction_field(S)
tf(q) = F(numerator(q)) * inv(F(denominator(q)))

# ---------- symbolic sources ----------
function high_symbolic(st, a)
    if st == "IIa"
        A = a^3 * (6a^2 - 15a + 10)
        return [j * (a^(j - 1) - A) for j in 2:6]
    else
        P = [one(a)]; W = [zero(a)]
        for j in 2:5
            push!(P, a * P[end]); push!(W, a * W[end] + j)
        end
        L(v) = 2v[5] - 6v[4] + 5v[3]
        return [P[k] * L(W) - W[k] * L(P) for k in 1:5]
    end
end

# I-alpha: n_j = j(j-1) for j = 3..6; rows 5, 6 give s, beta; rows 4, 3, 2 give n_2, n_1, n_0 (bb/README I-alpha)
function source_ia(Dv, Tv)
    n = Dict{Int,Any}(3 => Dv^0 * 6, 4 => Dv^0 * 12, 5 => Dv^0 * 20, 6 => Dv^0 * 30)
    acoef(j) = j * Dv * n[j-1] - (j + 1) * n[j]                 # coefficient of s
    bcoef(j) = -n[j]                                            # coefficient of beta
    rcoef(j) = -(j * (j - 1) * Dv * Tv * n[j-2] - j * (j + 1) * (Dv + Tv) * n[j-1] + (j + 1) * (j + 2) * n[j])
    del = acoef(5) * bcoef(6) - acoef(6) * bcoef(5)
    s = (rcoef(5) * bcoef(6) - rcoef(6) * bcoef(5)) // del
    be = (acoef(5) * rcoef(6) - acoef(6) * rcoef(5)) // del
    for j in 4:-1:2
        rest = j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        n[j-2] = -rest // (j * (j - 1) * Dv * Tv)
    end
    for j in 2:6
        res = j * (j - 1) * Dv * Tv * n[j-2] + j * (Dv * s - (j + 1) * (Dv + Tv)) * n[j-1] + ((j + 1) * (j + 2 - s) - be) * n[j]
        iszero(res) || error("I-alpha row $j")
    end
    return s, be, n, del
end

function scale_polys_frac(Dv, Tv, s, be, n)
    _, _, w0, wJ, wf1 = moment_data()
    Pc = [zero(Dv) for _ in 0:6]; Qc = [zero(Dv) for _ in 0:7]
    Pc[1] = -n[0]
    for j in 1:6
        Pc[j+1] += cq(Dv, w0[j]) * n[j]
    end
    kap = cq(Dv, QQ(1, 56))
    for j in 1:6
        Jj = cq(Dv, wJ[j]) * n[j]; Fj = cq(Dv, wf1[j]) * n[j]
        Qc[j+2] += Dv * Tv * Jj
        Qc[j+1] += Dv * kap * Fj
        Qc[j+2] -= Dv * Tv * kap * Fj
    end
    Qc[1] += Dv * (s - 2) * n[0] - 2 * Tv * n[0] - (2 * (s - 3) + be) * n[1]
    Pc, Qc
end
function clearv(v)
    l = reduce(lcm, [denominator(x) for x in v])
    [numerator(x * l) for x in v], l
end

t0 = time()
if st == "Ia"
    Dv, Tv = Fr(X1), Fr(X2)
    s, be, n, del = source_ia(Dv, Tv)
    Pf, Qf = scale_polys_frac(Dv, Tv, s, be, n)
    guards = [X1, X2, X1 - 1, X2 - 1, X1 - X2, numerator(del), denominator(del)]
else
    # check the symbolic high moments against the kernel derivation at random rationals
    rng0 = MersenneTwister(seed)
    Rq, aq = polynomial_ring(QQ, "a")
    hs = high_symbolic(st, aq)
    for _ in 1:5
        a0 = QQ(rand(rng0, -50:50), rand(rng0, 1:50))
        hk = high_moments(st, a0); hsv = [evaluate(h, a0) for h in hs]
        all(hk[j] * hsv[1] == hsv[j] * hk[1] for j in 1:5) || error("symbolic high moments disagree with the kernel")
    end
    println("symbolic high moments agree with the kernel derivation at 5 random rationals")
    hcont = reduce(gcd, hs)
    println("content of the high moments over Q[a]: ", factor(hcont))
    hv = [Fr(evaluate(map_coefficients(c -> tf(c), h; parent = polynomial_ring(F, "a")[1]), X1)) for h in hs]
    src = source_ratfun(st, nothing, Fr, X2; hv = hv)
    Pf = src.P; Qf = src.Q   # cleared: entries in S
    Tv = src.T
    quad = st == "Ib" ? 2X1^2 - 6X1 + 5 : 6X1^2 - 15X1 + 10
    vert = st == "Ib" ? 2X1 - 5 : X1 - 2
    hc = evaluate(map_coefficients(c -> tf(c), hcont; parent = polynomial_ring(F, "a")[1]), X1)
    guards = [X1, X1 - 1, quad, vert, hc, X2, numerator(src.T), denominator(src.T), denominator(src.s), denominator(src.be)]
    append!(guards, [denominator(src.n[j]) for j in 0:1])
    append!(guards, [src.lP, src.lQ])
end
if st == "Ia"
    P, lP = clearv(Pf); Q, lQ = clearv(Qf)
    append!(guards, [lP, lQ])
else
    P = Pf; Q = Qf
end
guards = [g for g in guards if !is_constant(g)]
gprod = prod(guards)
println("source built in ", round(time() - t0, digits = 1), " s; deg_c P = ", length(P) - 1, ", deg_c Q = ", length(Q) - 1,
        "; bidegrees of P coefficients ", [(degree(x, 1), degree(x, 2)) for x in P])
println("guard factors: ", length(guards), "; bidegree of their product ", (degree(gprod, 1), degree(gprod, 2)))

function read_tableC(path)
    io = open(path); cnt = parse(Int, strip(readline(io)))
    C = zero(S)
    for _ in 1:cnt
        i, j, nu, de = split(readline(io))
        C += tf(QQ(parse(BigInt, nu), parse(BigInt, de))) * X1^parse(Int, i) * X2^parse(Int, j)
    end
    close(io)
    C
end
const Cx = isempty(tablef) ? nothing : read_tableC(tablef)
Cx === nothing || println("table C mod p: bidegree ", (degree(Cx, 1), degree(Cx, 2)))

# specialize a bivariate polynomial: fix variable k to value v, the other becomes the variable of U
function spec(g, k, v, U)
    y = gen(U)
    k == 1 ? evaluate(g, [base_ring(U)(v), y]) : evaluate(g, [y, base_ring(U)(v)])
end

# count the points with coordinate k (1 or 2) equal to v0
function count_plane(k, v0)
    U, y = polynomial_ring(F, "y")
    Pk = [spec(x, k, v0, U) for x in P]; Qk = [spec(x, k, v0, U) for x in Q]
    Uc, cc = polynomial_ring(U, "c")
    r = resultant(Uc(Pk), Uc(Qk))
    iszero(r) && return (count = -1, note = "resultant identically zero")
    gk = spec(gprod, k, v0, U)
    total = 0; curvefac = Tuple{Int,Int}[]; guardfac = 0; prodcurve = one(U)
    for (phi, e) in factor(r)
        if iszero(rem(gk, phi))
            guardfac += degree(phi) * e
            continue
        end
        push!(curvefac, (degree(phi), e)); prodcurve *= phi^e
        E, al = Native.finite_field(phi, "al")
        Ec, ce = polynomial_ring(E, "c")
        toE(z) = evaluate(z, al)
        h = gcd(Ec([toE(z) for z in Pk]), Ec([toE(z) for z in Qk]))
        h = divexact(h, gcd(h, ce^(degree(h) + 1)))    # remove c = 0 (excluded scale)
        # distinct geometric roots of h
        for (psi, f) in factor(h)
            total += degree(phi) * degree(psi)
        end
    end
    cmpC = ""
    if Cx !== nothing
        Ck = spec(Cx, k, v0, U)
        cmpC = string("; product of curve factors / table C(...) constant: ", is_constant(divrem(prodcurve, Ck)[1]) && iszero(divrem(prodcurve, Ck)[2]),
                      ", deg table C = ", degree(Ck))
    end
    return (count = total, curvefac = curvefac, guarddeg = guardfac, note = cmpC, sqf = all(e == 1 for (_, e) in curvefac))
end

# count the points with c = c0
function count_c(c0)
    Ua, a = polynomial_ring(F, "u")
    Pc = sum(x * F(c0)^(i - 1) for (i, x) in enumerate(P)); Qc = sum(x * F(c0)^(i - 1) for (i, x) in enumerate(Q))
    # as polynomials in the second variable over F[first]
    Ub, b = polynomial_ring(Ua, "w")
    conv(g) = evaluate(g, [Ub(a), b])
    r = resultant(conv(Pc), conv(Qc))
    iszero(r) && return (count = -1, note = "resultant identically zero")
    total = 0; nfac = Tuple{Int,Int}[]
    for (phi, e) in factor(r)
        E, al = Native.finite_field(phi, "al")
        Ew, w = polynomial_ring(E, "w")
        SE, _ = polynomial_ring(E, ["x1", "x2"])
        toEw(g) = evaluate(map_coefficients(z -> E(ZZ(z.data)), g; parent = SE), [Ew(al), w])
        h = gcd(toEw(Pc), toEw(Qc))
        degree(h) <= 0 && continue
        gE = toEw(gprod)
        for (psi, f) in factor(h)
            iszero(rem(gE, psi)) && continue              # a guard vanishes at this point
            total += degree(phi) * degree(psi)
            push!(nfac, (degree(phi), degree(psi)))
            if Cx !== nothing
                iszero(rem(toEw(Cx), psi)) || println("   note: a counted point is not on the table curve C")
            end
        end
    end
    return (count = total, residue_degrees = nfac)
end

rng = MersenneTwister(seed + 1)
names = st == "Ia" ? ("D", "T") : ("a", "D")
for k in 1:2, _ in 1:nsamp
    v0 = rand(rng, 2:p-1)
    t1 = time(); r = count_plane(k, v0)
    println("fix $(names[k]) = $v0: points ", r.count, "; non-guard factors (degree, multiplicity) ", r.curvefac,
            "; guard part degree ", r.guarddeg, r.note, "  [", round(time() - t1, digits = 1), " s]")
    flush(stdout)
end
for _ in 1:nsamp
    c0 = rand(rng, 2:p-1)
    t1 = time(); r = count_c(c0)
    println("fix c = $c0: points ", r.count, " (residue degrees (base, fibre) of the points: ",
            sort(unique(r.residue_degrees)), ")  [", round(time() - t1, digits = 1), " s]")
    flush(stdout)
end
println("total time ", round(time() - t0, digits = 1), " s")
