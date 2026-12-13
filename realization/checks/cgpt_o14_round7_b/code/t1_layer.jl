# Checker B, round 7, task 1: the proposed simple layer (h, X, D, c) in F_p[k]/h, own code.
# usage: julia t1_layer.jl POINTS.txt [nroots]
#   POINTS.txt from json2txt.py (p; h; X; D; c, ascending coefficients)
# Checks on the whole algebra A = F_p[k]/h (a product of fields when h is squarefree):
#   source equations (local identity E = 0 with T, s, beta from rows 4-6), tau = 0, unit guards,
#   the 7x7 Jacobian of (E_1..E_6, tau) in (k, X, D, T, s, beta, c) by dual numbers (unit determinant),
#   both eigenline assignments: II-beta generators r, q (unit lc, unit norm of q mod r), plus the
#   deletion control (twelve joint moments, opposite scalar rows); negative controls; and at the
#   F_p-rational roots of h our full II-beta opening test.
include(joinpath(@__DIR__, "iib7.jl"))
using Random

lines = readlines(ARGS[1])
nroots_max = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 10
p = parse(Int, lines[1])
cf = [parse.(Int, split(l)) for l in lines[2:5]]
F = GF(p)
Rk, kk = polynomial_ring(F, "k")
topoly(v) = sum(F(v[i]) * kk^(i - 1) for i in eachindex(v))
h = topoly(cf[1])
if get(ENV, "SUBALG", "") == "1"   # quick test: restrict to the factors of degree <= 2
    h = gcd(h, powermod(kk, p^2, h) - kk)
end
println("p = ", p, ", deg h = ", degree(h), ", monic ", isone(leading_coefficient(h)))
t0 = time()
println("[X] h squarefree (gcd(h, h') = 1): ", degree(gcd(h, derivative(h))) == 0)
A, pr = residue_ring(Rk, h)
k = pr(kk)
X0 = pr(topoly(cf[2])); D0 = pr(topoly(cf[3])); c0 = pr(topoly(cf[4]))
md = moment_data()

function status(x)
    iszero(x) && return "zero"
    is_unit(x) && return "unit"
    return "MIXED (deg gcd with h = $(degree(gcd(lift(x), h))))"
end

function check_point(k, X, D, c; label = "", deep = true)
    println("--- ", label)
    n, La, Lb = iib_moments(k, X)
    T, s, be, piv = solve_Tsb(D, n)
    sp = source_point(k, X, D, T, s, be, c, md)
    Ez = [status(e) for e in sp.E]
    println("  local identity E coefficients t^0..t^7: ", Ez)
    srcok = all(iszero, sp.E)
    println("  [X] source equations hold: ", srcok)
    srcok || return false
    op = sp.op
    println("  tau: ", status(op.tau), "; reflected plane membership: ", op.memb, "; pivot columns ", op.fr)
    delta = 6 * k * X^2 - 15 * k * X + 10 * k - 4 * X^3 + 9 * X^2 - 5 * X
    Mrow = op.rows
    pc = [j for j in 1:6 if !(j in op.fr)]
    kmin = det_unitpivots(Mrow[:, pc])
    dH = op.H[1, 1] * op.H[2, 2] - op.H[1, 2] * op.H[2, 1]
    guards = [("k", k), ("k-1", k - 1), ("X", X), ("delta", delta), ("D", D), ("T", T), ("c", c),
              ("D-T", D - T), ("D-X", D - X), ("T-X", T - X), ("n_6", n[6]), ("L a (lam)", La), ("L b (n_1 scale)", Lb),
              ("affine pivot rows 4-6", piv), ("f_1", sp.f[2]), ("u_1", sp.u[2]), ("kernel pivot minor", kmin),
              ("det H (derivative pairing)", dH), ("tr S", op.tt)]
    for (nm, g) in guards
        println("  guard ", rpad(nm, 28), status(g))
    end
    deep || return true
    # Jacobian of (E_1..E_6, tau) in (k, X, D, T, s, beta, c)
    t1 = time()
    J = jacobian7([k, X, D, T, s, be, c], md)
    dJ = try
        det_unitpivots(J)
    catch err
        println("  Jacobian: ", sprint(showerror, err)); nothing
    end
    dJ === nothing || println("  [X] 7x7 Jacobian determinant: ", status(dJ), "  (", round(time() - t1, digits = 1), " s)")
    # eigenline assignments
    L = op.L; g = op.g
    w = op.bb * inv(op.tt)
    Yd = L[1, 1] + L[2, 2] - w
    println("  eigenvalue w = tr(LS)/tr(S) is a root of the characteristic polynomial of L: ",
            iszero(w^2 - (L[1, 1] + L[2, 2]) * w + (L[1, 1] * L[2, 2] - L[1, 2] * L[2, 1])))
    println("  distinct eigenvalues (w - other): ", status(w - Yd))
    R = parent(k)
    for (mus, mud, nm) in ((w, Yd, "w = tr(LS)/tr(S)"), (Yd, w, "other eigenvalue"))
        M = L - [mus zero(R); zero(R) mus]
        es = [M[2, 1], -M[1, 1]]
        Md = L - [mud zero(R); zero(R) mud]
        ed = [Md[2, 1], -Md[1, 1]]
        g_es = R isa typeof(A) ? degree(gcd(gcd(lift(M[2, 1]), lift(M[1, 1])), h)) : (iszero(M[2, 1]) && iszero(M[1, 1]) ? 1 : 0)
        evs_ok = iszero(es[1] * M[1, 1] + es[2] * M[2, 1]) && iszero(es[1] * M[1, 2] + es[2] * M[2, 2])
        gs = padd(pscal(es[1], g[1]), pscal(es[2], g[2]))
        mopp = [Bmono(pJ(gs), j) for j in 1:6]
        rq = rq_over_ring(mopp)
        println("  assignment ", nm, ": eigenvector equations ", evs_ok, ", eigenvector (M21, -M11) vanishes on ",
                g_es == 0 ? "no factor" : "SOME FACTOR (deg $g_es)", "; normalizer M21 ", status(M[2, 1]))
        println("     II-beta generators: r cubic with X^3 coefficient ", status(rq.r[4]), "; norm of q mod r ",
                rq.normq === nothing ? "n/a" : status(rq.normq),
                rq.normq !== nothing && is_unit(rq.normq) && is_unit(rq.r[4]) ? "  => [X] no common root on any factor: II-beta opening excluded" : "  => NOT excluded")
        # deletion control: other conditions of the opposite end (as in our round-6 check)
        try
            w1 = Dop(mus, gs)
            xx = [w1[op.fr[1]+1], w1[op.fr[2]+1]]
            memb1 = all(iszero, psub(w1, padd(pscal(xx[1], g[1]), pscal(xx[2], g[2]))))
            dd = es[1] * (-ed[2]) - (-ed[1]) * es[2]
            sp_ = (-xx[1] * (-ed[2]) - (-ed[1]) * (-xx[2])) * inv(dd)
            vp = padd(w1, pscal(sp_, gs))
            rhs = padd(Dop(mud, vp), vp)
            bp = rhs[2] * inv(gs[2])
            scal = all(iszero, psub(rhs, pscal(bp, gs)))
            joint = [status(Bpair(op_(a), d)) for a in (sp.f, sp.u) for d in (gs, vp) for op_ in (identity, tmul, pJ)]
            println("     deletion control: D_mu g in plane ", memb1, "; twelve joint moments ", all(==("zero"), joint) ? "all zero" : joint,
                    "; opposite scalar rows hold ", scal)
        catch err
            println("     deletion control not evaluated: ", first(sprint(showerror, err), 100))
        end
    end
    return true
end

ok = check_point(k, X0, D0, c0; label = "the whole algebra F_p[k]/h, deg $(degree(h))")
println("whole-algebra check finished, ", round(time() - t0, digits = 1), " s")
flush(stdout)

# negative controls: perturbed coordinates must fail the source equations
for (nm, Xp, Dp, cp) in (("X + 1", X0 + 1, D0, c0), ("D + 1", X0, D0 + 1, c0), ("c + 1", X0, D0, c0 + 1))
    n, _, _ = iib_moments(k, Xp)
    T, s, be, _ = solve_Tsb(Dp, n)
    sp = source_point(k, Xp, Dp, T, s, be, cp, md; want_op = false)
    bad = count(e -> !iszero(e), sp.E)
    println("negative control (", nm, "): nonzero E coefficients ", bad, " -> ", bad > 0 ? "rejected" : "NOT REJECTED")
end
flush(stdout)

# F_p-rational roots of h: field-level check, including our full II-beta opening test
g1 = gcd(h, powermod(kk, p, h) - kk)
rts = [-coeff(fct, 0) for (fct, e) in factor(g1)]
println("\nF_p-rational roots of h: ", length(rts))
for k0 in rts[1:min(end, nroots_max)]
    Xv = evaluate(topoly(cf[2]), k0); Dv = evaluate(topoly(cf[3]), k0); cv = evaluate(topoly(cf[4]), k0)
    n, La, Lb = iib_moments(k0, Xv)
    T, s, be, piv = solve_Tsb(Dv, n)
    sp = source_point(k0, Xv, Dv, T, s, be, cv, md)
    op = sp.op
    println("root k = ", k0, ": X = ", Xv, ", D = ", Dv, ", c = ", cv, "; E = 0 ", all(iszero, sp.E), ", tau = ", op.tau)
    L = op.L; g = op.g
    w = op.bb * inv(op.tt); Yd = L[1, 1] + L[2, 2] - w
    for (mus, nm) in ((w, "w"), (Yd, "other"))
        M = L - [mus zero(F); zero(F) mus]
        es = iszero(M[2, 1]) && iszero(M[1, 1]) ? [M[2, 2], -M[1, 2]] : [M[2, 1], -M[1, 1]]
        gs = padd(pscal(es[1], g[1]), pscal(es[2], g[2]))
        mopp = [Bmono(pJ(gs), j) for j in 1:6]
        println("   assignment ", nm, ": own II-beta test ", iib_test(mopp), "; r,q: ", iib_rq(mopp))
    end
end

# positive control for the r, q test over a field: planted II-beta openings have a common root
let rng = MersenneTwister(7), okc = true
    for t in 1:5
        m = iib_control(F, F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 2:p-1)), F(rand(rng, 1:p-1)))
        rq = rq_over_ring(m)
        okc &= rq.lc_unit && iszero(rq.normq) && iib_test(m).survives
    end
    println("positive control: 5 planted II-beta openings have norm(q mod r) = 0 and survive our full test: ", okc)
end
# dual-number unit test: d/dx (x^3 / (x + 1)) at x = 5 equals (2x^3 + 3x^2)/(x+1)^2
let DR = DualRing(F), x = Dual(F(5), one(F), DualRing(F))
    y = x^3 * inv(x + 1)
    println("dual-number unit test: ", y.b == F(2 * 125 + 3 * 25) * inv(F(36)))
end
println("total ", round(time() - t0, digits = 1), " s")
