# Copy of realization/checks/o14_round5_b/code/roots.jl (check B of round 5), extended by the opposite
# I-alpha, I-beta and II-alpha opening tests (opentests.jl), their planted controls, and the source
# self-control (the source functional B(Jf, .) must pass the I-alpha test).
# At every root (over F_{p^k}) of a given eliminant factor: locate the source point (gcd of C and tau in the
# fibre algebra), reconstruct the opposite plane, apply both eigenline assignments, the opposite scalar rows,
# the twelve joint moments and the four opening tests.
# usage: julia roots.jl p curvefile eliminantfile(ascending integer coefficients, one per line)
include(joinpath(@__DIR__, "iacore.jl"))
include(joinpath(@__DIR__, "iibtest.jl"))
include(joinpath(@__DIR__, "opentests.jl"))
using Random

p = parse(Int, ARGS[1]); curvef = ARGS[2]; elimf = ARGS[3]
F = GF(p)
UD, Dg = polynomial_ring(F, "D")
Cj = [zero(UD) for _ in 0:18]
for ln in eachline(curvef)
    i, j, cf = split(ln)
    Cj[parse(Int, j)+1] += F(parse(BigInt, cf)) * Dg^parse(Int, i)
end
md = moment_data()
coefs = [parse(BigInt, strip(l)) for l in eachline(elimf) if !isempty(strip(l))]
Fm = sum(F(coefs[i]) * Dg^(i - 1) for i in 1:length(coefs))
println("eliminant: integer degree ", length(coefs) - 1, ", degree mod p ", degree(Fm),
        ", squarefree mod p: ", degree(gcd(Fm, derivative(Fm))) == 0)
fac = factor(Fm)
degs = sort([degree(g) for (g, e) in fac for _ in 1:e])
println("factor degrees mod p: ", degs, " multiplicities ", [e for (g, e) in fac])
flush(stdout)

# positive control of the II-beta test
let
    rng = MersenneTwister(7)
    ok = true
    for trial in 1:5
        X, c, Y, lam = [F(rand(rng, 1:p-1)) for _ in 1:4]
        m = iib_control(F, X, c, Y, lam)
        r = iib_test(m)
        ok &= r.survives
        println("II-beta positive control ", trial, ": ", r, "  r,q: ", iib_rq(m))
    end
    # random moments (no opening): expected to fail
    for trial in 1:3
        m = [F(rand(rng, 1:p-1)) for _ in 1:6]
        println("II-beta random-moment control ", trial, ": ", iib_test(m), "  r,q: ", iib_rq(m))
    end
    println("II-beta test finds all planted openings: ", ok)
    for st in (:Ia, :Ib, :IIa)
        okst = true
        for trial in 1:5
            m = planted_open(F, st, rng, p)
            r = open_tests(m)
            okst &= !getfield(r, Symbol(string(st) * "_fails"))
            println("planted ", st, " control ", trial, ": ", r)
        end
        println(st, " test accepts all planted openings: ", okst)
    end
    for trial in 1:3
        m = [F(rand(rng, 1:p-1)) for _ in 1:6]
        println("random-moment control for Ia, Ib, IIa: ", open_tests(m))
    end
end

# all common scales at a node pair; returns a vector of result dicts (one per scale root in K)
function analyze_point(D0, T0, K)
    s, be, n = ia_source(D0, T0)
    P, Q = scale_polys(D0, T0, s, be, n, md)
    Kc, cv = polynomial_ring(K, "c")
    Pp = sum(P[k] * cv^(k - 1) for k in 1:7); Qp = sum(Q[k] * cv^(k - 1) for k in 1:8)
    gq = gcd(Pp, Qp)
    outs = []
    for (gc, ec) in factor(gq)
        if degree(gc) == 1
            o = analyze_scale(D0, T0, K, -coeff(gc, 0) // coeff(gc, 1), s, be, n)
            o["scale gcd degree"] = degree(gq)
            push!(outs, o)
        else
            # scale in an extension: work in the field K[c]/(gc) as a residue ring (gc irreducible)
            A2, pr2 = residue_ring(Kc, gc)
            s2, be2, n2 = ia_source(A2(D0), A2(T0))
            o = analyze_scale(A2(D0), A2(T0), A2, pr2(cv), s2, be2, n2)
            o["scale field relative degree"] = degree(gc)
            o["scale gcd degree"] = degree(gq)
            push!(outs, o)
        end
    end
    outs
end

function analyze_scale(D0, T0, K, c, s, be, n)
    out = Dict{String,Any}()
    out["c"] = c
    out["guards nonzero (c, D, T, D-1, T-1, D-T, d=n2/2-1)"] = [!iszero(x) for x in (c, D0, T0, D0 - 1, T0 - 1, D0 - T0, n[2] * inv(parent(n[2])(2)) - 1)]
    f = f_from(c, n, md)
    y = 1 - c * D0; z = 1 - c * T0
    u, E = local_identity_residual(f, s, be, y, z)
    out["local identity"] = all(iszero, E)
    msrc = [Bmono(pJ(f), j) for j in 1:6]
    out["source self-control: I-alpha minors of B(Jf,.) all zero"] = all(iszero, ia_minors(msrc))
    out["f1, u1 nonzero"] = (!iszero(f[2]), !iszero(u[2]))
    op = try
        opposite(f, u)
    catch err
        msg = sprint(showerror, err)
        out["opposite construction"] = occursin("rank", msg) ? "four-row rank < 4 (excluded, Section 9)" :
                                       occursin("H singular", msg) ? "H singular (excluded, Section 9)" : "FAILED: " * first(msg, 60)
        return out
    end
    out["membership"] = op.memb
    out["tau zero"] = iszero(op.tau)
    out["tr(S+I) nonzero"] = !iszero(op.tt)
    iszero(op.tau) || return out
    if iszero(op.tt)
        out["NOTE"] = "tr(S+I) = 0: assignments not handled"
        return out
    end
    L = op.L; g = op.g
    w = op.bb * inv(op.tt)
    Yd = L[1, 1] + L[2, 2] - w
    out["eigenvalues distinct"] = w != Yd
    res = []
    for (mus, mud) in ((w, Yd), (Yd, w))
        M = L - [mus zero(K); zero(K) mus]
        es = iszero(M[2, 1]) && iszero(M[1, 1]) ? [M[2, 2], -M[1, 2]] : [M[2, 1], -M[1, 1]]
        Md = L - [mud zero(K); zero(K) mud]
        ed = iszero(Md[2, 1]) && iszero(Md[1, 1]) ? [Md[2, 2], -Md[1, 2]] : [Md[2, 1], -Md[1, 1]]
        evs_ok = iszero(es[1] * M[1, 1] + es[2] * M[2, 1]) && iszero(es[1] * M[1, 2] + es[2] * M[2, 2]) && !all(iszero, es)
        gs = padd(pscal(es[1], g[1]), pscal(es[2], g[2]))
        w1 = Dop(mus, gs)
        x = [w1[op.fr[1]+1], w1[op.fr[2]+1]]
        memb1 = all(iszero, psub(w1, padd(pscal(x[1], g[1]), pscal(x[2], g[2]))))
        # x + s' es = alpha ed
        dd = es[1] * (-ed[2]) - (-ed[1]) * es[2]
        sp_ = (-x[1] * (-ed[2]) - (-ed[1]) * (-x[2])) // dd
        vp = padd(w1, pscal(sp_, gs))
        rhs = padd(Dop(mud, vp), vp)
        bp = rhs[2] // gs[2]
        scal = all(iszero, psub(rhs, pscal(bp, gs)))
        joint = all(iszero, [Bpair(op_(a), d) for a in (f, u) for d in (gs, vp) for op_ in (identity, tmul, pJ)])
        mopp = [Bmono(pJ(gs), j) for j in 1:6]
        iib = iib_test(mopp)
        rq = iib_rq(mopp)
        ot = open_tests(mopp)
        push!(res, (simple_node = mus == w ? "w=b/t" : "other", eigvec_ok = evs_ok, D_mu_g_in_plane = memb1,
                    opposite_scalar_rows = scal, twelve_joint_moments = joint, IIbeta = iib, IIbeta_rq = rq, open = ot))
    end
    out["assignments"] = res
    return out
end

function printres(r)
    for kk in sort(collect(keys(r)))
        kk in ("assignments", "c") && continue
        println("  ", kk, ": ", r[kk])
    end
    for a in get(r, "assignments", [])
        println("  assignment ", a)
    end
end

mode = length(ARGS) >= 4 ? ARGS[4] : "elim"
UDT, Tdt = polynomial_ring(UD, "T")
Cpoly = sum(Cj[j+1] * Tdt^j for j in 0:18)
CT = derivative(Cpoly)
CD = map_coefficients(derivative, Cpoly)

function process_factor(gD, e, mode)
    k = degree(gD)
    t0 = time()
    if k == 1 && (iszero(coeff(gD, 0)) || iszero(coeff(gD, 0) + coeff(gD, 1)))
        println("\n=== factor ", gD, " (multiplicity ", e, "): excluded by the guard D(D-1) != 0; skipped")
        return
    end
    K, D0 = finite_field(gD, "w")
    KT, Tg = polynomial_ring(K, "T")
    ev(h) = sum(map_coefficients(x -> K(x), coeff(h, j))(D0) * Tg^j for j in 0:degree(h))
    C0 = ev(Cpoly)
    sqf = degree(gcd(C0, derivative(C0))) == 0
    println("\n=== factor of degree ", k, " (multiplicity ", e, "): C(D0,T) degree ", degree(C0), ", squarefree ", sqf)
    if mode == "sing"
        GT = gcd(gcd(C0, ev(CT)), ev(CD))
        println("common zeros of C, C_T, C_D in the fibre: degree ", degree(GT))
    else
        GT = C0
        try
            A, pr = residue_ring(KT, C0)
            Tv = pr(Tg); Dv = A(D0)
            s, be, n = ia_source(Dv, Tv)
            P, Q = scale_polys(Dv, Tv, s, be, n, md)
            c = common_root(P, Q)
            f = f_from(c, n, md)
            u, E = local_identity_residual(f, s, be, 1 - c * Dv, 1 - c * Tv)
            op = opposite(f, u)
            GT = gcd(C0, lift(op.tau))
            println("fibre algebra: local identity ", all(iszero, E), ", membership ", op.memb, ", deg gcd(C, tau) = ", degree(GT))
        catch err
            println("fibre algebra failed (", first(sprint(showerror, err), 60), "); analysing every point of the fibre")
        end
    end
    degree(GT) <= 0 && println("  no points")
    for (gt, et) in factor(GT)
        if degree(gt) == 1
            T0 = -coeff(gt, 0) // coeff(gt, 1)
            println("  -- point with T in the base field (multiplicity ", et, ")")
            if iszero(T0) || isone(T0) || T0 == D0
                println("  T in {0, 1, D}: excluded by the guard T(T-1)(D-T) != 0")
                continue
            end
            try
                for r in analyze_point(D0, T0, K)
                    printres(r)
                end
            catch err
                println("  analysis failed: ", first(sprint(showerror, err), 80))
            end
        else
            L, T0 = finite_field(gt, "v")
            println("  -- point with T of relative degree ", degree(gt), " (multiplicity ", et, ")")
            if iszero(T0) || isone(T0) || T0 == L(D0)
                println("  T in {0, 1, D}: excluded by the guard"); continue
            end
            try
                for r in analyze_point(L(D0), T0, L)
                    printres(r)
                end
            catch err
                println("  analysis over the extension failed: ", first(sprint(showerror, err), 80))
            end
        end
    end
    println("time ", round(time() - t0, digits = 1), " s")
    flush(stdout)
end

tstart = time()
if mode == "sing"
    R1 = resultant(Cpoly, CT); R2 = resultant(Cpoly, CD)
    G = gcd(R1, R2)
    println("Res_T(C,C_T) degree ", degree(R1), ", Res_T(C,C_D) degree ", degree(R2), ", gcd degree ", degree(G))
    for (h, e) in factor(R1)
        println("  Res(C,C_T) factor degree ", degree(h), " multiplicity ", e, degree(h) <= 2 ? "  $(h)" : "")
    end
    for (h, e) in factor(R2)
        println("  Res(C,C_D) factor degree ", degree(h), " multiplicity ", e, degree(h) <= 2 ? "  $(h)" : "")
    end
    for (h, e) in factor(G)
        process_factor(h, e, "sing")
    end
else
    for (gD, e) in fac
        process_factor(gD, e, "elim")
    end
end
println("total ", round(time() - tstart, digits = 1), " s")
