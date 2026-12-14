# Newton groups: own Puiseux branches of C at a centre, own recovery of D, c (and T, s, beta) on each branch from
# our equations, and the orders of X, E3, n6, D, u, T, c, s, beta, Delta, h and tau (all exact over number fields).
# Usage: julia newton.jl C.txt LAYOUT KEY KPOLY XSPEC   (environment: TRUNCN = series precision, TPREC = t-precision,
#        DELTA = extra y-degree)
#   KPOLY: comma-separated ascending rational coefficients of the minimal polynomial of k*, or "inf"
#   XSPEC: comma-separated ascending rational coefficients of X* as a polynomial in k*, or "inf"
include("base.jl")
include("series.jl")
include("trace.jl")
include("nfext.jl")
include("puiseux_own.jl")
include("loadC.jl")

parseq(s) = (p = split(s, "/"); length(p) == 1 ? QQ(parse(BigInt, p[1])) : QQ(parse(BigInt, p[1]), parse(BigInt, p[2])))

# evaluate a polynomial in QR (variables k X D T s b c) at series values (missing ones unused)
function evser(K, p, vals)
    maxe = zeros(Int, 7)
    for ex in exponent_vectors(p), i in 1:7
        maxe[i] = max(maxe[i], ex[i])
    end
    pw = Vector{Vector{Any}}(undef, 7)
    for i in 1:7
        v = Any[constLS(K, one(K))]
        for e in 1:maxe[i]
            push!(v, v[end] * vals[i])
        end
        pw[i] = v
    end
    acc = zeroLS(K)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        t = nothing
        for i in 1:7
            ex[i] == 0 && continue
            t = t === nothing ? pw[i][ex[i]+1] : t * pw[i][ex[i]+1]
        end
        t = t === nothing ? constLS(K, K(cf)) : K(cf) * t
        acc = acc + t
    end
    acc
end

# exact t-order of p_0(t) = C(k* + t, X*) (or the reversed versions at infinity)
function p0_order(K, Cm, kstar, Xstar)
    Kt, t = polynomial_ring(K, "t")
    col = [Xstar === :inf ? K(Cm[i+1, 325]) : sum(K(Cm[i+1, j+1]) * Xstar^j for j in 0:324) for i in 0:420]
    p = kstar === :inf ? Kt(reverse(col)) : sum(col[i+1] * (kstar + t)^i for i in 0:420)
    v = 0
    while iszero(coeff(p, v)); v += 1; end
    v
end

function local_poly(K, Cm, kstar, Xstar, A, DELTA)
    # q_j(t) for j = 0..324, as coefficient vectors mod t^A
    qs = Vector{Vector{Any}}(undef, 325)
    for j in 0:324
        if kstar === :inf
            v = [zero(K) for _ in 1:A]
            for i in 0:420
                d = 420 - i
                d < A && (v[d+1] += K(Cm[i+1, j+1]))
            end
            qs[j+1] = v
        else
            v = [zero(K) for _ in 1:A]          # Horner: v = v*(k*+t) + C_ij
            for i in 420:-1:0
                # v*(k* + t)
                nv = [kstar * v[a] for a in 1:A]
                for a in 2:A
                    nv[a] += v[a-1]
                end
                nv[1] += K(Cm[i+1, j+1])
                v = nv
            end
            qs[j+1] = v
        end
    end
    # P(y) = sum_j q_j(t) (X* + y)^j  or  sum_j q_j(t) y^(324-j)
    tail0 = Xstar === :inf ? 10^6 : 0
    if Xstar === :inf
        coeffs = [qs[324-b+1] for b in 0:324]
        mu0 = 0
        while iszero(coeffs[mu0+1][1]); mu0 += 1; end
        println("fibre multiplicity of X* = inf at k*: ", mu0)
        # [o14_iib_newton19] INFTRUNC=1: keep y-degrees < mu0 + DELTA as in the finite case; the omitted coefficients
        # are power series in t (known mod t^A), so the tail bound is their least t-order (A if all known ones vanish)
        if get(ENV, "INFTRUNC", "0") == "1" && mu0 + DELTA < 325
            Bk = mu0 + DELTA
            tl = A
            for b in Bk:324
                cb = coeffs[b+1]
                i = findfirst(!iszero, cb)
                i === nothing || (tl = min(tl, i - 1))
            end
            coeffs = coeffs[1:Bk]
            tail0 = tl
            println("INFTRUNC: y-degree kept $Bk, tail $tl")
        end
    else
        # first the fibre multiplicity mu0 from P(0, y)
        Ky, yy = polynomial_ring(K, "y")
        P0 = sum(qs[j+1][1] * (Xstar + yy)^j for j in 0:324)
        mu0 = 0
        while iszero(coeff(P0, mu0)); mu0 += 1; end
        println("fibre multiplicity of X* at k*: ", mu0)
        Bc = min(325, mu0 + DELTA)
        coeffs = [[zero(K) for _ in 1:A] for _ in 1:Bc]
        # Horner in y over (X* + y)
        cur = [[zero(K) for _ in 1:A] for _ in 1:Bc]
        for j in 324:-1:0
            nxt = [[Xstar * cur[b][a] for a in 1:A] for b in 1:Bc]
            for b in 2:Bc, a in 1:A
                nxt[b][a] += cur[b-1][a]
            end
            for a in 1:A
                nxt[1][a] += qs[j+1][a]
            end
            cur = nxt
        end
        coeffs = cur
    end
    Bc = length(coeffs)
    c = [LS(0, coeffs[b], A, zero(K)) for b in 1:Bc]
    PP(c, tail0), Bc
end

function main()
    Cfile, layout, key, kspec, Xspec = ARGS[1:5]
    TRUNC[] = parse(Int, get(ENV, "TRUNCN", "60"))
    A = parse(Int, get(ENV, "TPREC", "60"))
    DELTA = parse(Int, get(ENV, "DELTA", "60"))
    Cm = Cmat(readC(Cfile), Symbol(layout))
    pureX = startswith(kspec, "X:")
    if pureX
        # pure centre: K = Q(X*), k* = K(X*) = (4X^3 - 9X^2 + 5X)/(6X^2 - 15X + 10)
        xp = QQx([parseq(x) for x in split(kspec[3:end], ",")])
        K, a = number_field(xp, "a")
        kstar = (4a^3 - 9a^2 + 5a) // (6a^2 - 15a + 10)
    elseif kspec == "inf"
        K = QQ; kstar = :inf
    else
        kp = QQx([parseq(x) for x in split(kspec, ",")])
        if degree(kp) == 1
            K = QQ; kstar = -coeff(kp, 0) // coeff(kp, 1)
        else
            K, a = number_field(kp, "a"); kstar = a
        end
    end
    if pureX
        Xstar = gen(K)
    elseif Xspec == "inf"
        Xstar = :inf
    else
        xs = [parseq(x) for x in split(Xspec, ",")]
        Xstar = kstar === :inf ? K(xs[1]) : sum(K(xs[i]) * (K === QQ ? kstar : kstar)^(i - 1) for i in 1:length(xs))
    end
    t0 = time(); T0[] = t0
    v0 = p0_order(K, Cm, kstar, Xstar)
    A = v0 + A
    TRUNC[] = max(TRUNC[], A + 10)
    println("v_t(p_0) = $v0; t-precision $A; TRUNC $(TRUNC[])"); flush(stdout)
    P, Bc = local_poly(K, Cm, kstar, Xstar, A, DELTA)
    println("$key: local polynomial built, y-degree kept $Bc, ", round(time() - t0, digits = 1), " s"); flush(stdout)
    out = Branch[]
    branches(K, P, zeroLS(K), constLS(K, one(K)), one(K), 1, "", out)
    println("$key: $(length(out)) branches (over their fields), ", round(time() - t0, digits = 1), " s"); flush(stdout)
    for (pth, dg, sh) in SKIPPED
        println("SKIPPED $key path$pth field degree $dg sheets $sh (not followed)")
    end
    println("$key: skipped sheets $(sum((x[3] for x in SKIPPED); init = 0))")
    # [o14_iib_newton19] BRTRUNC applies to the branch search only, not to the roots D, c of the analysis
    haskey(ENV, "BRTRUNC") && (println("branch precision BRTRUNC = ", ENV["BRTRUNC"]); delete!(ENV, "BRTRUNC"))
    at = parse(Int, get(ENV, "ATRUNC", "0"))
    at > 0 && (TRUNC[] = at; println("analysis precision TRUNC = $at"))
    total_sheets = 0
    for (ib, br) in enumerate(out)
        L = br.K
        dL = L === QQ ? 1 : degree(L)
        total_sheets += dL * br.e
        pis = monoLS(L, 1)
        tser = monoLS(L, br.e, br.tc)
        # k and X as series over L (k* and X* mapped into L via the series A of the branch: they are constants of K)
        kS = kstar === :inf ? inv(tser) : constLS(L, br.emb(kstar)) + tser
        XS = Xstar === :inf ? inv(br.y) : constLS(L, br.emb(Xstar)) + br.y
        maxdeg = parse(Int, get(ENV, "MAXDEG", "64"))
        if dL > maxdeg
            println("BRANCH $key $ib places $(dL) e $(br.e) path$(br.path) :: not analysed (field degree)"); flush(stdout)
            continue
        end
        tb = time()
        res = try
            analyse_branch(L, kS, XS)
        catch err
            bt = sprint(Base.show_backtrace, catch_backtrace())
            "ERROR " * sprint(showerror, err)[1:min(end, 200)] * " AT " * join(split(bt, "\n")[1:min(end, 12)], " | ")
        end
        res = res * " ($(round(time() - tb, digits = 1)) s)"
        println("BRANCH $key $ib places $(dL) e $(br.e) path$(br.path) :: ", res)
        flush(stdout)
    end
    println("$key: sheets accounted $(total_sheets); time ", round(time() - t0, digits = 1), " s")
end

# polynomials in c with series coefficients: Vector of LS (index i+1 <-> c^i)
function cpoly_add(a, b)
    n = max(length(a), length(b))
    [i > length(a) ? b[i] : (i > length(b) ? a[i] : a[i] + b[i]) for i in 1:n]
end
cpoly_scale(a, s) = [s * x for x in a]
cpoly_shift(a, Z) = vcat([Z], a)        # times c

# rows 1 and 2 as polynomials in c (rows 3..6 do not involve c), and rows 3..6 values, from series
function rows_cpoly(L, nser, DS, TS, sS, bS)
    Z = zeroLS(L)
    n0 = vcat([Z], [L(theta[i]) * nser[i] for i in 1:6])
    J1 = vcat([Z], [L(w_J1[i]) * nser[i] for i in 1:6])
    f1 = vcat([Z], [L(w_f1[i]) * nser[i] for i in 1:6])
    one_ = constLS(L, one(L))
    # row 1: D (c T J1 + (s-2) n0 + (1 - c T) f1/56) - 2 T n0 - (2(s-3) + b) n1
    inner = cpoly_add(cpoly_add(cpoly_shift(cpoly_scale(J1, TS), Z), cpoly_scale(n0, sS - L(2) * one_)),
                      cpoly_add(cpoly_scale(f1, L(QQ(1, 56)) * one_), cpoly_shift(cpoly_scale(f1, -(L(QQ(1, 56)) * TS)), Z)))
    r1 = cpoly_add(cpoly_scale(inner, DS), cpoly_scale(n0, -(L(2) * TS)))
    r1[1] = r1[1] - (L(2) * (sS - L(3) * one_) + bS) * nser[1]
    # row 2: 2 D T n0 + 2 (D s - 3 (D + T)) n1 + (12 - 3 s - b) n2
    r2 = cpoly_scale(n0, L(2) * DS * TS)
    r2[1] = r2[1] + L(2) * (DS * sS - L(3) * (DS + TS)) * nser[1] + (L(12) * one_ - L(3) * sS - bS) * nser[2]
    hi = Any[]
    for j in 3:6
        push!(hi, L(j * (j - 1)) * (DS * TS * nser[j-2]) + L(j) * ((DS * sS - L(j + 1) * (DS + TS)) * nser[j-1]) +
                  (L((j + 1) * (j + 2)) * one_ - L(j + 1) * sS - bS) * nser[j])
    end
    r1, r2, hi
end
evalc(p, cS) = begin
    acc = p[end]
    for i in length(p)-1:-1:1
        acc = acc * cS + p[i]
    end
    acc
end

function analyse_branch(L, kS, XS)
    vK = [kS, XS, kS, kS, kS, kS, kS]
    Ecoef = [evser(L, coeff(CC.E, [VD], [i]), vK) for i in 0:3]
    Droots = lroots(L, Ecoef)
    nser = [evser(L, NU[j], vK) for j in 1:6]
    found = []
    for DS in Droots
        vals = [kS, XS, DS, kS, kS, kS, kS]
        uS = evser(L, CC.u, vals)
        iszeroLS(uS) && continue
        TS = evser(L, CC.tn, vals) / uS
        sS = evser(L, CC.sn, vals) / uS
        bS = evser(L, CC.bn, vals) / uS
        r1, r2, hi = rows_cpoly(L, nser, DS, TS, sS, bS)
        @assert all(iszeroLS, hi) "rows 3..6 do not vanish for a root of E"
        all(iszeroLS, r2) && continue
        for cS in lroots(L, r2)
            iszeroLS(evalc(r1, cS)) && push!(found, (DS, cS, uS, TS, sS, bS))
        end
    end
    length(found) == 1 || return "no unique (D, c): $(length(found)) candidates among $(length(Droots)) D-roots"
    DS, cS, uS, TS, sS, bS = found[1]
    E3S = evser(L, E3, vK)
    dS = evser(L, Delta, vK)
    r1, r2, hi = rows_cpoly(L, nser, DS, TS, sS, bS)
    rowsok = iszeroLS(evalc(r1, cS)) && iszeroLS(evalc(r2, cS)) && all(iszeroLS, hi)
    hv = hdet(L, nser, cS, TS)
    tr = tauLS(L, nser, cS, TS, sS)
    o(x) = valLS(x) === nothing ? "?>=$(x.prec)" : string(valLS(x))
    "vals $(o(XS)) $(o(E3S)) $(o(nser[6])) $(o(DS)) $(o(uS)) $(o(TS)) $(o(cS)) $(o(sS)) $(o(bS)) $(o(dS)) h $(o(hv)) tau $(o(tr.tau)) detH $(o(tr.detH)) rows $(rowsok)"
end
main()
