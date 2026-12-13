# Checker B (o14_bb_inputs_b), item 3: own exact verifier of the identity  tau * U = H * C_D  on rational fibres.
#
# usage: julia --project=ENV verify_fibre.jl STATE TABLE IDENTITY INDICES [corrupt]
#   STATE     Ib | IIa
#   TABLE     round-5 integer source table (only its first form, C(a,D), is read: the curve of the identity)
#   IDENTITY  uncompressed identity file (line 1: H ascending in a; lines 2..55: U_j ascending in a, j = D-power)
#   INDICES   comma-separated fibre indices or ranges lo:hi (inclusive) in the enumeration of reduced fractions
#   corrupt   optional: "U" adds 1 to the constant coefficient of U_0, "H" adds 1 to the constant coefficient of H
#             (negative controls; the verifier must then report a nonzero residual)
#
# Independent of round5/exact.cpp: own source equations (src_own.jl), own division-free trace, exact arithmetic
# in QQ[D]/C(a0,D) (Nemo/Antic number-field arithmetic with check=false; only ring operations are used, no
# inversions in the algebra).  Unit tests: an element x of QQ[D]/C is a unit iff gcd(x, C) = 1 over QQ; we
# certify this by gcd 1 modulo a prime p at which C keeps degree 54 and x has p-integral coefficients
# (then Res(C, x) is nonzero mod p, hence nonzero).
include(joinpath(@__DIR__, "src_own.jl"))
using Printf

st = ARGS[1]; tablef = ARGS[2]; idf = ARGS[3]; idxspec = ARGS[4]
corrupt = length(ARGS) >= 5 ? ARGS[5] : ""

# ---------- fibre enumeration (reduced fractions; m = 1, 2, ...; v = 1..m, gcd 1, m != v; m/v, -m/v, v/m, -v/m)
function enumerate_fibres(n)
    out = Tuple{Int,Int}[]; m = 0
    while length(out) < n
        m += 1
        for v in 1:m
            (gcd(m, v) != 1 || m == v) && continue
            for (x, y) in ((m, v), (v, m)), sg in (1, -1)
                push!(out, (sg * x, y))
            end
        end
    end
    out[1:n]
end
idx = Int[]
for part in split(idxspec, ",")
    if occursin(":", part)
        lo, hi = parse.(Int, split(part, ":")); append!(idx, lo:hi)
    else
        push!(idx, parse(Int, part))
    end
end
fibs = enumerate_fibres(maximum(idx) + 1)

# ---------- read C (first form of the table) ----------
function read_C(path)
    io = open(path); cnt = parse(Int, strip(readline(io)))
    terms = Tuple{Int,Int,ZZRingElem,ZZRingElem}[]
    for _ in 1:cnt
        i, j, nu, de = split(readline(io))
        push!(terms, (parse(Int, i), parse(Int, j), ZZ(parse(BigInt, nu)), ZZ(parse(BigInt, de))))
    end
    close(io); terms
end
Cterms = read_C(tablef)
@printf("C: %d terms, a-degree %d, D-degree %d\n", length(Cterms), maximum(t[1] for t in Cterms), maximum(t[2] for t in Cterms))

# ---------- read the identity ----------
Za, za = polynomial_ring(ZZ, "a")
t0 = time()
lines = readlines(idf)
length(lines) == 55 || error("identity: expected 55 lines")
Hpol = Za([ZZ(parse(BigInt, s)) for s in split(lines[1])])
Upol = [Za([ZZ(parse(BigInt, s)) for s in split(lines[j+2])]) for j in 0:53]
lines = nothing; GC.gc()
corrupt == "U" && (Upol[1] += 1)
corrupt == "H" && (Hpol += 1)
@printf("identity read (%.1f s): deg H = %d, max deg U_j = %d, corrupt = '%s'\n", time() - t0, degree(Hpol),
        maximum(degree.(Upol)), corrupt)

R, Dx = polynomial_ring(QQ, "D")
md = moment_data(); Mi = md[2]
const PR = ZZ(4611686018427388039)   # prime 2^62 - 57 used for the unit certificates
Fp = GF(PR); Rp, _ = polynomial_ring(Fp, "x")
function modp(q::QQPolyRingElem)
    cs = [coeff(q, i) for i in 0:degree(q)]
    any(c -> iszero(Fp(denominator(c))), cs) && return nothing
    Rp([Fp(numerator(c)) * inv(Fp(denominator(c))) for c in cs])
end
# x (polynomial representative of an algebra element) is a unit mod C ?
function unit_cert(xq::QQPolyRingElem, Cp)
    xp = modp(xq); xp === nothing && return false
    degree(gcd(xp, Cp)) == 0
end
tolift(K, x) = R([coeff(x, i) for i in 0:degree(K)-1])

const PROF = haskey(ENV, "PROFILE")
lap(tag, t) = (PROF && println("   [time] ", tag, ": ", round(time() - t, digits = 2), " s"); time())
function run_fibre(a0::QQFieldElem)
    tt = time()
    C0 = zero(R)
    for (i, j, nu, de) in Cterms
        C0 += (QQ(nu, de) * a0^i) * Dx^j
    end
    degree(C0) == 54 || return (false, "deg C = $(degree(C0))")
    Cp = modp(C0)
    (Cp === nothing || degree(Cp) != 54) && return (false, "C not p-integral or degree drop mod p")
    degree(gcd(Cp, derivative(Cp))) == 0 || return (false, "C(a0,.) not squarefree mod p (unchecked over Q)")
    src = try
        source_ratfun(st, a0, R, Dx)
    catch err
        return (false, "source: " * sprint(showerror, err))
    end
    tt = lap("C0 and source", tt)
    S10, S11 = first_subresultant(src.P, src.Q, R)
    tt = lap("subresultant (degrees $(degree(S10)), $(degree(S11)))", tt)
    K, Dg = number_field(C0, "D"; check = false, cached = false)
    toK(p) = K(p)
    # units required at every point of the fibre
    Tn, Td = numerator(src.T), denominator(src.T)
    sn, sd = numerator(src.s), denominator(src.s)
    bn, bd = numerator(src.be), denominator(src.be)
    ell = reduce(lcm, [denominator(src.n[j]) for j in 0:6])
    need = Dict("D" => Dx, "T numerator" => Tn, "T denominator" => Td, "s denominator" => sd, "beta denominator" => bd,
                "moment denominators (incl. n0, n1: rows 3, 2 divide by DT)" => ell,
                "P clearing factor" => src.lP, "Q clearing factor" => src.lQ, "first subresultant S11" => S11)
    for (nm, x) in need
        unit_cert(rem(x, C0), Cp) || return (false, "not a unit: $nm")
    end
    tt = lap("unit certificates", tt)
    cn = toK(-S10); cd = toK(S11)
    # the common scale: P(c) = Q(c) = 0 exactly (homogeneous), so c = -S10/S11 is the unique common root
    cnp = [one(K)]; cdp = [one(K)]
    for k in 1:7
        push!(cnp, cnp[end] * cn); push!(cdp, cdp[end] * cd)
    end
    hom(Pv, deg) = sum(toK(Pv[k+1]) * cnp[k+1] * cdp[deg-k+1] for k in 0:deg)
    (iszero(hom(src.P, 6)) && iszero(hom(src.Q, 7))) || return (false, "scale: P(c) or Q(c) nonzero")
    nt = Dict(j => toK(numerator(src.n[j] * ell)) for j in 0:6)
    # scaled physical f: f = cd^6 * ell * M^{-1} (c^j n_j)
    mom = [cnp[j+1] * cdp[6-j+1] * nt[j] for j in 1:6]        # cd^6 * ell * c^j n_j
    f = zpoly(K)
    for i in 1:6
        f[i+1] = sum(cq(cn, Mi[i, j]) * mom[j] for j in 1:6)
    end
    tt = lap("scale check and f", tt)
    # remove the rational content of the vector f (a rational rescaling of f does not change the plane or tau)
    function ratcontent(vs)
        g = QQ(0)
        for x in vs, i in 0:degree(K)-1
            ci = coeff(x, i)
            iszero(ci) || (g = iszero(g) ? abs(ci) : QQ(gcd(numerator(g) * denominator(ci), numerator(ci) * denominator(g)), denominator(g) * denominator(ci)))
        end
        g
    end
    cf = ratcontent(f[2:7]); f = [x * inv(cf) for x in f]
    zn = cd * toK(Td) - cn * toK(Tn); zd = cd * toK(Td)          # z = 1 - c T
    v = Dop_h(zn, zd, f)                                           # zd * D_z f
    cv = ratcontent(v[2:8]); v = [x * inv(cv) for x in v]          # rational rescaling of the second basis vector
    PROF && println("   [size] content removed: f ", nbits(numerator(cf)) - nbits(denominator(cf)), " bits, v ", nbits(numerator(cv)) - nbits(denominator(cv)), " bits")
    # local scalar identity (control on the source equations): (D_y + 1)(D_z f + s f) = beta f
    yn = cd - cn * Dg; yd = cd                                     # y = 1 - c D
    ut = padd(pscal(toK(sd) * cv, v), pscal(zd * toK(sn), f))     # zd sd (D_z f + s f)   (v was divided by cv)
    E = psub(pscal(toK(bd), padd(Dop_h(yn, yd, ut), pscal(yd, ut))), pscal(yd * zd * toK(sd) * toK(bn), f))
    all(iszero, E) || return (false, "local scalar identity fails")
    tt = lap("v and local identity", tt)
    tr = trace_h(f, v, [1, 2, 3, 4], (5, 6))
    tt = lap("trace", tt)
    unit_cert(tolift(K, tr.Delta), Cp) || return (false, "pivot minor Delta (columns 1-4) not a unit")
    unit_cert(tolift(K, tr.d), Cp) || return (false, "det H not a unit")
    all(iszero, tr.memb) || return (false, "membership S g in W' fails")
    H0 = evaluate(Hpol, a0)
    U0 = sum(evaluate(Upol[j+1], a0) * Dx^j for j in 0:53)
    lhs = tr.taun * toK(U0)
    rhs = tr.taud * H0 * toK(derivative(C0))
    ok = lhs == rhs
    tt = lap("identity", tt)
    PROF && println("   [size] max bits of numerators: taun ", maximum(nbits(numerator(coeff(tr.taun, i))) for i in 0:53),
                    ", denominator ", nbits(denominator(tr.taun)), "; f[2] ", maximum(nbits(numerator(coeff(f[2], i))) for i in 0:53))
    if haskey(ENV, "DEBUGP")
        q = parse(Int, ENV["DEBUGP"]); Fq = GF(q); Rq, xq = polynomial_ring(Fq, "D")
        red(z) = Rq([Fq(numerator(coeff(z, i))) * inv(Fq(denominator(coeff(z, i)))) for i in 0:53])
        redp(z) = Rq([Fq(numerator(coeff(z, i))) * inv(Fq(denominator(coeff(z, i)))) for i in 0:degree(z)])
        Cq = redp(C0); Aq, prq = residue_ring(Rq, Cq)
        tq = prq(red(tr.taun)) * inv(prq(red(tr.taud)))
        println("DEBUG tau mod q = ", lift(tq))
        println("DEBUG lhs==rhs mod q: ", prq(red(lhs)) == prq(red(rhs)), "; H0 mod q ", Fq(numerator(H0)) * inv(Fq(denominator(H0))))
        println("DEBUG U0 mod q (first coeffs) ", [coeff(redp(U0), i) for i in 0:3])
    end
    taunz = unit_cert(tolift(K, tr.taun), Cp)
    return (ok, ok ? "identity holds" : "IDENTITY RESIDUAL NONZERO", taunz)
end

let good = 0, bad = 0, skipped = String[]
    for i in idx
        m, q = fibs[i+1]; a0 = QQ(m, q)
        t1 = time()
        r = run_fibre(a0)
        dt = time() - t1
        if r[1] == true
            good += 1
            @printf("index %d a0 %d/%d: ACCEPTED, identity holds exactly (tau unit on the whole fibre: %s) %.1f s\n",
                    i, m, q, r[3], dt)
        elseif length(r) == 3
            bad += 1
            @printf("index %d a0 %d/%d: FAIL %s %.1f s\n", i, m, q, r[2], dt)
        else
            push!(skipped, "$m/$q")
            @printf("index %d a0 %d/%d: not accepted (%s) %.1f s\n", i, m, q, r[2], dt)
        end
        flush(stdout)
    end
    @printf("SUMMARY state %s corrupt '%s': fibres %d, identity verified %d, residual nonzero %d, not accepted %d (%s)\n",
            st, corrupt, length(idx), good, bad, length(skipped), join(skipped, ", "))
end
