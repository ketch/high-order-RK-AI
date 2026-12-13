# Task B2, item Q12 (part): the 12-branch part of the 122-branch scale-zero group of round 7 (k a root of
# 360k^6-918k^5+585k^4+66k^3-9k^2-6k+1, s = 0 at the centre, two choices of the node D), exactly.
#
# Method (own code): at c = 0 the six scalar rows rho_1..rho_6 (b2common.jl) are regular. Candidate centre over
# K = Q(k*): X = 1 - k*, s = 0, beta = 6, T = 1 - D (read off the shape of round 7's residue data; here only a
# candidate, verified exactly); D is found exactly as a common root over K of the rows at c = 0 (gcd). Then:
#  1. the 6x6 Jacobian of the rows in (k, X, D, T, s, beta) at the centre (c = 0) is computed exactly (dual numbers)
#     and checked invertible over the leaf field;
#  2. the arc with parameter c is computed by the (linearly convergent) Newton iteration x <- x - J0^(-1) rows(x)
#     in L[[c]]; the formal implicit function theorem gives existence and uniqueness;
#  3. along the arc: the local identity residual E (source_point, from the functional equation itself) vanishes to
#     the precision, the orders of k - k*, X, D, T, E3, n6, u, delta, the order of the raw round-10 determinant h
#     (U_j = c^(j-1) n_j) and of tau (our tau_ps) with visible nonzero leading coefficients.
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
include(joinpath(@__DIR__, "b2common.jl"))

t0 = time()
sext = Qx([1, -6, -9, 66, 585, -918, 360])
println("sextic factors over Q: ", [(degree(f), m) for (f, m) in factor(sext)])
K, a = number_field(sext, "a")
KDT, (Dg, Tg) = polynomial_ring(K, ["D", "T"])
n0, _, _ = iib_moments(KDT(a), KDT(1 - a))
rho = rows6(n0, Dg, Tg, KDT(0), KDT(6), KDT(0))
println("rows at c = 0 (s = 0, beta = 6, X = 1 - k): rho_1 == 0 identically: ", iszero(rho[1]))
KD, Dv = polynomial_ring(K, "D")
sub1(p) = evaluate(p, [Dv, 1 - Dv])
g = zero(KD)
for j in 1:6
    global g = gcd(g, sub1(rho[j]))
end
println("gcd over K of the six rows with T = 1 - D: degree ", degree(g), ": ", g)
degree(g) == 2 || error("expected a quadratic in D")
function arc_run(L, x0, label)
    kq = x0[1]; Dq = x0[3]
    # exact check of the centre
    nL, _, _ = iib_moments(x0[1], x0[2])
    res = rows6(nL, x0[3], x0[4], x0[5], x0[6], L(0))
    println("  centre rows vanish exactly: ", all(iszero, res))
    all(iszero, res) || error("centre")
    # guards at the centre
    nprim0 = [evaluate(npoly[j], [x0[1], x0[2], Dq, L(0)]) for j in 1:6]
    println("  at the centre: n1 != 0 ", !iszero(nprim0[1]), ", n6 != 0 ", !iszero(nprim0[6]), ", D != 0 ", !iszero(Dq),
            ", T != 0 ", !iszero(x0[4]), ", D != T ", !iszero(Dq - x0[4]), ", D != X ", !iszero(Dq - x0[2]),
            ", T != X ", !iszero(x0[4] - x0[2]), ", k != 0, 1 ", !iszero(kq) && !iszero(kq - 1), ", X != 0 ", !iszero(x0[2]))
    # Jacobian at c = 0 by dual numbers
    DR = DualRing(L)
    J0 = zero_matrix(L, 6, 6)
    for i in 1:6
        dv = [Dual(x0[m], m == i ? one(L) : zero(L), DR) for m in 1:6]
        nD, _, _ = iib_moments(dv[1], dv[2])
        r = rows6(nD, dv[3], dv[4], dv[5], dv[6], DR(0))
        for q in 1:6; J0[q, i] = r[q].b; end
    end
    dJ = det(J0)
    println("  det of the 6x6 Jacobian in (k, X, D, T, s, beta) at c = 0: nonzero ", !iszero(dJ))
    iszero(dJ) && error("singular Jacobian")
    J0i = inv(J0)
    for N in (24, 40, 64)
        t1 = time()
        R = PSRing(L, N)
        c = psgen(R)
        x = [psconst(R, v) for v in x0]
        ok = false
        for it in 1:N+2
            nS, _, _ = iib_moments(x[1], x[2])
            F = rows6(nS, x[3], x[4], x[5], x[6], c)
            if all(f -> isempty(f.c) && absprec(f) >= N, F)
                ok = true; break
            end
            for i in 1:6
                x[i] = x[i] - sum(psconst(R, J0i[i, q]) * F[q] for q in 1:6)
            end
        end
        ok || (println("  N=$N: Newton did not reach the precision"); continue)
        k, X, Ds, Ts, s, be = x
        sp = source_point(k, X, Ds, Ts, s, be, c, MD; want_op = false)
        Eok = all(e -> isempty(e.c), sp.E)
        local tau, dH, h
        try
            tau, dH = tau_ps(sp.f, sp.u)
            nprim = [evalp(npoly[j], k, X, one(R)) for j in 1:6]
            h = hdet(nprim, c, Ts)
            E3v = evalp(E3poly, k, X, one(R)); uv = evalp(upoly, k, X, Ds); dl = evalp(deltapoly, k, X, one(R))
            println("RESULT [$label] field degree $(degree(L)) | N $N | identity ok $Eok | ord k-k* ", lv(k - psconst(R, kq)),
                    " X ", lv(X), " D ", lv(Ds), " T ", lv(Ts), " s ", lv(s), " beta ", lv(be),
                    " | E3 ", lv(E3v), " n6 ", lv(nprim[6]), " n1 ", lv(nprim[1]), " u ", lv(uv), " delta ", lv(dl), " D-T ", lv(Ds - Ts),
                    " | v(h) ", lv(h), " | v(tau) ", lv(tau), " | v(detH) ", lv(dH), " | ", round(time() - t1, digits = 1), " s")
            if Eok && lead_ok(h) && lead_ok(tau)
                println("  places $(degree(L)), contribution to the zero divisor of tau: $(degree(L) * tau.v); raw h order $(h.v)")
                break
            end
        catch err
            println("  N=$N: evaluation failed: ", sprint(showerror, err))
        end
    end
end

mode = length(ARGS) >= 1 ? ARGS[1] : "s0"
if mode == "s0"
    for (L, emb, z, mu) in extend(K, g)
        println("leaf field degree ", degree(L), " (places over all conjugates: ", degree(L), "), multiplicity ", mu)
        mu == 1 || error("multiple root")
        kq = emb(a)
        arc_run(L, [kq, 1 - kq, z, 1 - z, L(0), L(6)], "scale0-12")
    end
else
    # positive controls: the two rational-cubic groups of round 7 (X = 1 - k, D = T = 1/2, beta = 6 - 2s),
    # expected orders of tau 2 (s = 7) and 3 (s = 9) [round 7, checked twice]
    cub, sv = mode == "cubic7" ? (Qx([-1, 7, -7, 10]), 7) : (Qx([1, -3, -9, 6]), 9)
    L, b = number_field(cub, "b")
    arc_run(L, [b, 1 - b, L(1//2), L(1//2), L(sv), L(6 - 2 * sv)], mode)
end
println("done ", round(time() - t0, digits = 1), " s")
