# Task B2, Q11 (second, independent route; no use of the curve C): the 32 branches of the round-8 origin group,
# computed exactly from the original six scalar rows (b2common.jl rows6) with our own scaling.
#
# Parameter z with k = kappa z^3, c = 1/(kappa z^2) (so c k = z), X = k Y, D = k d, T = k t; unknown power series
# kappa, Y, d, t, s, beta. With k = z'^3 and c = g z'^-2 (origin_init.jl) the six rows have exact orders
# (6, 9, 12, 15, 15, 15) and leading coefficients I_1..I_6 that depend on g only through G = g^6 = 1/kappa^2.
#  1. initial system: I_5, I_6 give s = 14, beta = -42; I_3 is linear in t, I_1 linear in G; the resultant in d of
#     the remaining two equations is factored over Q; on each factor, d is recovered from the gcd over Q(Y0);
#  2. guards and simplicity: the 6x6 Jacobian of the scaled rows in (kappa, Y, d, t, s, beta) at z = 0 is invertible
#     (computed exactly by dual numbers), so each initial solution lifts to a unique power-series arc;
#  3. the arc is computed by the iteration x <- x - J0^(-1) F(x) over the field Q(Y0, kappa0), the local identity
#     residual (source_point) is checked to vanish, and the orders of tau (tau_ps) and h (hdet) are read off.
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
include(joinpath(@__DIR__, "b2common.jl"))
Nemo.is_unit(x::Dual) = is_unit(x.a)
(R::DualRing)(x::QQFieldElem) = Dual(R.base(x), zero(R.base), R)
check(c, msg) = (c || error("CHECK FAILED: " * msg); println("  ok: ", msg); flush(stdout))
t00 = time()
const EORD = [6, 9, 12, 15, 15, 15]
const NLIST = length(ARGS) >= 1 ? [parse(Int, x) for x in split(ARGS[1], ",")] : [40, 60, 90]

# ---- 1. initial system (exact, symbolic) ----
R6, (Yv, dv, tv, sv, bv, Gv) = polynomial_ring(QQ, ["Y", "d", "t", "s", "b", "G"])
function initial_system()
    # leading coefficients with k = z^3, c = g z^-2; then g^6 -> G (checked: only g^0 and g^6 occur)
    R7, (Y7, d7, t7, s7, b7, g7) = polynomial_ring(QQ, ["Y", "d", "t", "s", "b", "g"])
    R = PSRing(R7, 8)
    z = psgen(R); zi = inv(z); cs(x) = psconst(R, x)
    k = z^3; X = k * cs(Y7)
    n = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
    rows = rows6(n, k * cs(d7), k * cs(t7), cs(s7), cs(b7), cs(g7) * zi^2)
    I = typeof(Yv)[]
    for j in 1:6
        rows[j].v == EORD[j] || error("row $j order $(rows[j].v)")
        p = rows[j].c[1]
        q = zero(R6)
        for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
            ex[6] % 6 == 0 || error("g occurs with an exponent not divisible by 6")
            q += cf * Yv^ex[1] * dv^ex[2] * tv^ex[3] * sv^ex[4] * bv^ex[5] * Gv^(ex[6] ÷ 6)
        end
        push!(I, q)
    end
    I
end
I = initial_system()
println("initial system (rows 1..6, leading coefficients):")
for j in 1:6; println("  I_$j = ", factor(I[j])); end; flush(stdout)
Q1 = [evaluate(I[j], [Yv, dv, tv, R6(14), R6(-42), Gv]) for j in 1:6]
check(iszero(Q1[5]) && iszero(Q1[6]), "s = 14, beta = -42 solve I_5 = I_6 = 0 (the other factors Y, Y - 2 are excluded below)")
# the 2x2 system (6s + b - 42, 7s + b - 56) has the unique solution (14, -42): determinant 6 - 7 != 0
check(degree(Q1[3], tv) == 1 && degree(Q1[1], Gv) == 1, "I_3 linear in t, I_1 linear in G")
# eliminate t (from I_3 = A1 t + A0) and G (from I_1 = B1 G + B0) by clearing denominators (no fraction fields):
# for p of degree m in t, p|_(t = -A0/A1) * A1^m; likewise for G.
function subst_clear(p, var, num, den, m = degree(p, var))
    sum(coeff(p, [var], [i]) * num^i * den^(m - i) for i in 0:m)
end
A1 = coeff(Q1[3], [3], [1]); A0 = coeff(Q1[3], [3], [0])
check(!iszero(A1), "I_3 has a nonzero t-coefficient")
mt1 = degree(Q1[1], 3)    # common clearing degree for both G-coefficients of I_1
B1 = subst_clear(coeff(Q1[1], [6], [1]), 3, -A0, A1, mt1); B0 = subst_clear(coeff(Q1[1], [6], [0]), 3, -A0, A1, mt1)
elimTG(p) = (q = subst_clear(p, 3, -A0, A1); subst_clear(q, 6, -B0, B1))
P2 = elimTG(Q1[2]); P4 = elimTG(Q1[4])
println("cleared I_2, I_4: degrees in d ", degree(P2, 2), ", ", degree(P4, 2), "; in Y ", degree(P2, 1), ", ", degree(P4, 1)); flush(stdout)
Rd = resultant(P2, P4, 2)
println("resultant computed"); flush(stdout)
Qy, yq = polynomial_ring(QQ, "Y")
all(ex -> ex[2] == 0 && all(iszero, ex[3:6]), exponent_vectors(Rd)) || error("variables left in the resultant")
resY = sum(cf * yq^ex[1] for (cf, ex) in zip(coefficients(Rd), exponent_vectors(Rd)); init = zero(Qy))
println("resultant in d: degree ", degree(resY), ", factors ", [(degree(f), m) for (f, m) in factor(resY)])
phi16 = nothing
for (f, m) in factor(resY)
    degree(f) == 16 && (global phi16 = f)
end
phi16 === nothing && error("no degree-16 factor")
println("phi16 = ", phi16); flush(stdout)
check(degree(gcd(phi16, derivative(phi16))) == 0, "phi16 squarefree (irreducible over Q)")

# ---- over K16 = Q(Y0): d, t, G ----
K16, Y0 = number_field(phi16, "Y0")
K16d, dd = polynomial_ring(K16, "d")
toK(p) = sum(cf * Y0^ex[1] * dd^ex[2] for (cf, ex) in zip(coefficients(p), exponent_vectors(p)); init = zero(K16d))
gd = gcd(toK(P2), toK(P4))
check(degree(gd) == 1, "gcd over Q(Y0) of the two cleared equations is linear in d (one d per Y0)")
d0 = -coeff(gd, 0) * inv(coeff(gd, 1))
ev6(p) = evaluate(p, [Y0, d0, K16(0), K16(14), K16(-42), K16(0)])
check(!iszero(ev6(A1)), "t-coefficient of I_3 nonzero at the centre")
t0 = -ev6(A0) * inv(ev6(A1))
ev6t(p) = evaluate(p, [Y0, d0, t0, K16(14), K16(-42), K16(0)])
G1c = ev6t(coeff(Q1[1], [6], [1])); G0c = ev6t(coeff(Q1[1], [6], [0]))
check(!iszero(G1c), "G-coefficient of I_1 nonzero at the centre")
G0 = -G0c * inv(G1c)
check(all(iszero(evaluate(I[j], [Y0, d0, t0, K16(14), K16(-42), G0])) for j in 1:6), "the initial system vanishes at (Y0, d0, t0, 14, -42, G0)")
# guards: Y0 != 0, 2, 1; d0, t0, d0 - t0, d0 - Y0, t0 - Y0, G0 nonzero
for (nm, v) in [("Y", Y0), ("Y - 2", Y0 - 2), ("Y - 1", Y0 - 1), ("d", d0), ("t", t0), ("d - t", d0 - t0), ("d - Y", d0 - Y0), ("t - Y", t0 - Y0), ("G", G0)]
    check(!iszero(v), "$nm != 0 at the centre")
end
# kappa^2 = 1/G0: field L = K16(kappa0)
Kk, kk_ = polynomial_ring(K16, "kap")
ext = extend(K16, kk_^2 - inv(G0))
println("kappa^2 = 1/G0: ", length(ext), " field(s) of absolute degree ", [degree(e[1]) for e in ext]); flush(stdout)

# ---- 2./3. Jacobian, arc, tau, h ----
# scaled rows F_j = rows_j / z^EORD[j] in the parametrization k = kappa z^3, c = 1/(kappa z^2)
function scaled_rows(R, x)
    kap, Y, d, t, s, be = x
    z = psgen(R)
    k = kap * z^3
    c = inv(kap) * inv(z)^2
    X = k * Y
    n = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
    rows = rows6(n, k * d, k * t, s, be, c)
    [shiftc(rows[j], -EORD[j]) for j in 1:6], (k = k, X = X, D = k * d, T = k * t, s = s, be = be, c = c, n = n)
end
total = 0
for (L, emb, kap0, mu) in ext
    mu == 1 || error("multiple root")
    x0 = [kap0, emb(Y0), emb(d0), emb(t0), L(14), L(-42)]
    DR = DualRing(L)
    J0 = zero_matrix(L, 6, 6)
    RD = PSRing(DR, 4)
    for i in 1:6
        xd = [psconst(RD, Dual(x0[m], m == i ? one(L) : zero(L), DR)) for m in 1:6]
        F, _ = scaled_rows(RD, xd)
        for q in 1:6
            c0 = coef(F[q], 0)
            iszero(c0.a) || error("centre does not solve the scaled rows")
            J0[q, i] = c0.b
        end
        for q in 1:6
            F[q].v >= 0 || error("scaled row $q has a negative order")
        end
    end
    dJ = det(J0)
    check(!iszero(dJ), "field degree $(degree(L)): 6x6 Jacobian of the scaled rows at z = 0 invertible")
    J0i = inv(J0)
    for N in NLIST
        t1 = time()
        R = PSRing(L, N)
        x = [psconst(R, v) for v in x0]
        ok = false
        for it in 1:N+2
            F, _ = scaled_rows(R, x)
            println("    N=$N iteration $it: min order of the residual ", minimum(f -> absprec(f) >= N && isempty(f.c) ? N : vv(f), F), " (", round(time() - t1, digits = 1), " s)"); flush(stdout)
            if all(f -> isempty(f.c) && absprec(f) >= N, F)
                ok = true; break
            end
            for i in 1:6
                x[i] = x[i] - sum(psconst(R, J0i[i, q]) * F[q] for q in 1:6)
            end
        end
        ok || (println("  N=$N: iteration did not reach the precision"); continue)
        _, pt = scaled_rows(R, x)
        sp = source_point(pt.k, pt.X, pt.D, pt.T, pt.s, pt.be, pt.c, MD; want_op = false)
        Eok = all(e -> isempty(e.c), sp.E)
        try
            tau, dH = tau_ps(sp.f, sp.u)
            nprim = [evalp(npoly[j], pt.k, pt.X, one(R)) for j in 1:6]
            h = hdet(nprim, pt.c, pt.T)
            E3v = evalp(E3poly, pt.k, pt.X, one(R)); uv = evalp(upoly, pt.k, pt.X, pt.D); dl = evalp(deltapoly, pt.k, pt.X, one(R))
            println("RESULT [origin-local] field degree $(degree(L)) | N $N | identity ok $Eok | orders k ", lv(pt.k), " X ", lv(pt.X),
                    " D ", lv(pt.D), " T ", lv(pt.T), " c ", lv(pt.c), " s-14 ", lv(pt.s - 14), " | E3 ", lv(E3v), " n6 ", lv(nprim[6]),
                    " u ", lv(uv), " delta ", lv(dl), " | v(h) ", lv(h), " | v(tau) ", lv(tau), " | v(detH) ", lv(dH), " | ",
                    round(time() - t1, digits = 1), " s"); flush(stdout)
            if Eok && lead_ok(h) && lead_ok(tau)
                println("  places $(degree(L)) (each embedding of L is one place: k has order 3 and c k = z, so the",
                        " parametrization is primitive), contribution $(degree(L) * tau.v)")
                global total += degree(L) * tau.v
                break
            end
        catch err
            println("  N=$N: evaluation failed: ", sprint(showerror, err))
        end
    end
end
println("TOTAL contribution of the origin group: $total (round 8: 64); time ", round(time() - t00, digits = 1), " s")
