# Q18: branch-2 test on a pencil base (a point of a chart over a number field at which all flag minors vanish):
# shapes f(lambda) = h + lambda q, exactly over K = Q(beta), beta a root of m1(b) (spec order "ba", a linear in b).
#   julia pencil2.jl spec.json setindex
# [P, X] Exact: f_1 f_5, the seven minors M_j(lambda), D(lambda) = Res_c(Phi, Phi')/(K_7 M_7) (homogeneous
# discriminant of the scale sextic), and, if the tail T(lambda) = det[Q(f), J^2 q] is not identically zero, T.
# A branch-2 solution at this base has a finite lambda (lambda = oo is the shape q, q_5 = 0), f_1 f_5 != 0, rank six,
# T(lambda) = 0 and D(lambda) = 0. Dgood = D (and T) with every root of X = f_1 f_5 gcd(M_j) removed (all powers),
# exactly over K. Place: p with a simple root b0 of m1 mod p, all data integral, lc(Dgood) a unit; every root of
# Dgood over the p-adic completion reduces to a residue root lambda0 of Dgood mod p; br2_test on h0 + lambda0 q0.
# Conjugation: if a solution existed over some conjugate of the base point, one would exist over every conjugate.
using Nemo
include("br2.jl"); include("util.jl")

function load_chart(dir, i, F)
    d = JSON.parsefile(joinpath(dir, "chart$(i)_$(F).json"))
    (h=[QP(x) for x in d["h"]], q=[QP(x) for x in d["q"]], A=[QP(x) for x in d["A"]], B=[QP(x) for x in d["B"]])
end
function minorsR(f)
    R = parent(f[1])
    Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1)
        Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
end
function strip_all(D, X)
    while true
        g = gcd(D, X)
        degree(g) == 0 && return D
        D = divexact(D, g)
    end
end
redK(x, b0, K0) = sum(K0(numerator(coeff(x, i))) * inv(K0(denominator(coeff(x, i)))) * b0^i for i in 0:degree(parent(x))-1)

function main()
    spec = JSON.parsefile(ARGS[1]); si = parse(Int, ARGS[2])
    ch = load_chart(get(spec, "datadir_local", "team_b/data"), spec["chart"], spec["flag"])
    st = spec["sets"][si]; @assert st["order"] == "ba"
    m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2])
    Qb, bx = polynomial_ring(QQ, "b")
    m1p = sum((QQ(n, d) * bx^j for (i, j, n, d) in m1.t); init=zero(Qb))
    @assert is_irreducible(m1p)
    K, be = number_field(m1p, "be")
    ca = sum((QQ(n, d) for (i, j, n, d) in m2.t if i == 1); init=QQ(0)); @assert all(i <= 1 for (i, j, n, d) in m2.t)
    rest = sum((K(QQ(n, d)) * be^j for (i, j, n, d) in m2.t if i == 0); init=zero(K))
    al = -rest * inv(K(ca))
    hv = [qeval(x, al, be) for x in ch.h]; qv = [qeval(x, al, be) for x in ch.q]
    fl = [qeval(x, al, be) for x in ch.A]; fl2 = [qeval(x, al, be) for x in ch.B]
    println("set $si ($(st["label"])): base degree $(degree(m1p)); all flag minors vanish: ", all(iszero, fl) && all(iszero, fl2))
    Kl, lam = polynomial_ring(K, "lam")
    f = [hv[j] + lam * qv[j] for j in 1:5]
    M = minorsR(f)
    Qm = zero_matrix(Kl, 7, 7)
    for j in 1:5
        Qm[j, 1] = f[j]; Qm[j+1, 2] = f[j]; Qm[j+2, 3] = f[j]
        Qm[j+1, 4] = f[j] * QQ(1, j + 1); Qm[j+2, 5] = f[j] * QQ(1, j + 1)
        Qm[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2)); Qm[j+2, 7] = Kl(qv[j]) * QQ(1, (j + 1) * (j + 2))
    end
    T = det(Qm)
    Kc, c = polynomial_ring(Kl, "c")
    Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
    @assert degree(Phi) == 6
    D = divexact(resultant(Phi, derivative(Phi)), KC[7] * M[7])
    gM = reduce(gcd, M)
    X = f[1] * f[5] * gM
    println("  tail T: ", iszero(T) ? "identically zero (free pencil)" : "degree $(degree(T))",
            "; D degree $(degree(D)); gcd of the M_j degree $(degree(gM)); deg f_1 = $(degree(f[1])), deg f_5 = $(degree(f[5]))")
    Dg = iszero(T) ? D : gcd(D, T)
    Dg = strip_all(Dg, X)
    println("  after removing exact degenerate roots (f_1 f_5 = 0 or rank < 6): degree $(degree(Dg))")
    degree(Dg) == 0 && (println("RESULT set $si: EXCLUDED exactly (no admissible lambda with a repeated scale)"); return)
    # place test
    ntry = 0
    for p in [p for p in 1000000007:2:1000100000 if is_prime(ZZ(p))]
        K0 = GF(p); Kx, _ = polynomial_ring(K0, "x")
        any(iszero(K0(denominator(coeff(m1p, i)))) for i in 0:degree(m1p)) && continue
        mp = Kx([K0(numerator(coeff(m1p, i))) * inv(K0(denominator(coeff(m1p, i)))) for i in 0:degree(m1p)])
        degree(mp) == degree(m1p) || continue
        rts = [r for (L, r, m) in roots_closure(mp) if L === K0 && !iszero(derivative(mp)(r))]
        isempty(rts) && continue
        b0 = rts[1]
        ntry += 1; ntry > 6 && break
        ok = true
        try
            Dp = Kx([redK(coeff(Dg, i), b0, K0) for i in 0:degree(Dg)])
            degree(Dp) == degree(Dg) || (ok = false)
            if ok
                h0 = [redK(x, b0, K0) for x in hv]; q0 = [redK(x, b0, K0) for x in qv]
                res = []
                for (L, l0, m) in roots_closure(Dp)
                    fv = [L(h0[j]) + l0 * L(q0[j]) for j in 1:5]
                    push!(res, (degree(L), m, br2_test(fv)[1]))
                end
                println("  place p = $p, b0 = $b0: residue roots of Dgood (field degree, multiplicity, result): ", res)
                if all(r[3] == :excluded for r in res)
                    println("RESULT set $si: EXCLUDED at the place (p, b0) = ($p, $b0)"); return
                end
            end
        catch err
            println("  place p = $p skipped: ", err)
        end
    end
    println("RESULT set $si: NOT EXCLUDED at the places tried")
end
main()
