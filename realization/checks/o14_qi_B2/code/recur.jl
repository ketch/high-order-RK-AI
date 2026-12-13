# Task B2, item Q12 (part): exact recomputation (over Q and number fields, no primes) of the initial systems of
# cgpt/order14-24/bb/round10/recurrence.md that give the multiplicities of the groups with positive entries:
#   Aq 40, Cq 20 (q: 6k^2-15k+10 = 0, X = k), Aj 72, Bj 36, Cj 18 (j: 18k^3-39k^2+25k-3 = 0, X = 1/2),
#   Bpure 90, Cpure 48 (pure: k = K(X), delta = 0).
# Own code; the formulas are those of recurrence.md (audited [P] in checks A and B of round 10). In addition, the A
# and B determinants for j (and the pure B conditions) are recomputed DIRECTLY from the Jacobian of the original six
# scalar rows (b2common.jl rows6) at the centre, without the recurrence.md formulas, and compared.
#
# Notation (recurrence.md): r reference node, S reference value of s - 2, N_j = n_j/(n_1 r^(j-1)) = L_j at the centre,
# L_1 = 1, j L_(j-1) = (j-S) L_j, L_0 = 1-S; P(y) = sum_j A_j L_j y^j - L_0; G* = sum_j A_j y^j (j-S) L_j;
# m = first-order perturbation of N (k-direction m^k; X-direction m^X; for q the xi^2 coefficient after r -> k*(1+rho xi));
# U_j = j m_(j-1) - (j-S) m_j; J_j = (j-S)(j-1-S); V_j(a,z) = (j(1+z)U_(j-1) + (a-j-1)U_j)/L_j.
include(joinpath(@__DIR__, "puiseux.jl"))
include(joinpath(@__DIR__, "branchseries.jl"))
include(joinpath(@__DIR__, "setup10.jl"))
include(joinpath(@__DIR__, "b2common.jl"))
const AJ = [54, -675, 3300, -7425, 7722, -3003]
check(c, msg) = (c || error("CHECK FAILED: " * msg); println("  ok: ", msg))

# N_j series along a curve (k(t), X(t)) with r(t): returns vector of PS
function Nser(k, X, r)
    n = [evalp(npoly[j], k, X, one(parent(k))) for j in 1:6]
    [n[j] * inv(n[1] * r^(j - 1)) for j in 1:6]
end
coefPS(x, i) = coef(x, i)

# profile: K field, kq, Xq, r, S in K; dirs = list of m-vectors (each Vector of 7 entries m_0..m_6 in K)
function profile(tag, K, kq, Xq, r, S)
    println("== profile $tag over ", K isa AbsSimpleNumField ? "a number field of degree $(degree(K))" : "Q(X)")
    R = PSRing(K, 4)
    t = psgen(R)
    c(x) = psconst(R, x)
    N0 = Nser(c(kq), c(Xq), c(r))
    L = [coefPS(N0[j], 0) for j in 1:6]
    check(L[1] == 1, "L_1 = 1")
    check(all(j * L[j-1] == (j - S) * L[j] for j in 2:6), "recurrence j L_(j-1) = (j-S) L_j, j = 2..6")
    L0 = 1 - S
    dirs = Vector{Vector{typeof(kq)}}()
    rhoq = zero(K)
    # k-direction, r fixed
    Nk = Nser(c(kq) + t, c(Xq), c(r))
    push!(dirs, [zero(K); [coefPS(Nk[j], 1) for j in 1:6]])
    if tag == "j"
        NX = Nser(c(kq), c(Xq) + t, c(r))
        push!(dirs, [zero(K); [coefPS(NX[j], 1) for j in 1:6]])
    elseif tag == "q"
        n12 = [evalp(npoly[j], c(kq), c(Xq) + t, one(R)) for j in 1:2]
        q21 = n12[2] * inv(n12[1])
        rho = coefPS(q21, 1) * inv(coefPS(q21, 0)); rhoq = rho
        NX = Nser(c(kq), c(Xq) + t, c(r) * (1 + c(rho) * t))
        check(all(iszero(coefPS(NX[j], 1)) for j in 1:6), "q: first-order xi-variation of N vanishes after r -> k*(1 + rho xi)")
        push!(dirs, [zero(K); [coefPS(NX[j], 2) for j in 1:6]])
    end
    for m in dirs; check(iszero(m[2]), "m_1 = 0"); end
    U = [[zero(K); [j * m[j] - (j - S) * m[j+1] for j in 1:6]] for m in dirs]    # U[d][j+1] = U_j, U_0 = 0
    Ky, y = polynomial_ring(K, "y")
    P = sum(AJ[j] * L[j] * y^j for j in 1:6) - L0
    Py = iszero(L0) ? divexact(P, y) : P
    check(degree(P) == 6, "deg P = 6")
    check(degree(gcd(Py, derivative(Py))) == 0, "P squarefree")
    check(!iszero(coeff(Py, 0)), "the roots of P used are nonzero (y = 0 removed when L_0 = 0)")
    return (K = K, kq = kq, Xq = Xq, r = r, S = S, L = L, L0 = L0, dirs = dirs, U = U, P = P, Py = Py, Ky = Ky, rho = rhoq)
end

Jj(j, S) = (j - S) * (j - 1 - S)

# ---------- A ----------
# Row 1 of A: recurrence.md gives the Delta correction ((1+z)a - 2(1+w)) Delta, i.e. coefficient -2 of H at a = 0.
# Our derivation from R_0 = sum_i A_i y^i R_i, whose i = 1 term contains (1+w) N_0 = (1+w)(L_0 + Delta), gives
# ((1+z)(a + A_1 y (1+w)) - 2(1+w)) Delta, i.e. coefficient (1+z) A_1 y - 2 of H. Both are evaluated; the direct
# Jacobian of the original rows decides which one is the first-order system of the actual equations.
function amatrix(Lz, z, Lf, yv, Se, Le, Ue, h1)
    G = sum(AJ[j] * yv^j * (j - Se) * Le[j] for j in 1:6)
    V(j, u) = (j * (1 + z) * u[j] - (j + 1) * u[j+1]) * inv(Le[j])     # V_j(0, z), u[i+1] = U_i
    rows = Vector{Vector{typeof(z)}}()
    push!(rows, [(1 + z) * G - 2 * (1 - Se), z * (1 - Se), Lz(-1), h1,
                 (1 + z) * sum(AJ[i] * yv^i * Ue[end][i+1] for i in 1:6), (1 + z) * sum(AJ[i] * yv^i * Ue[1][i+1] for i in 1:6)])
    for j in 2:6
        push!(rows, [Jj(j, Se) * z - (Se + 2) * (j - Se), z * (j - Se), Lz(-1), j == 2 ? 2 * (1 + z) * inv(Le[2]) : zero(Lz),
                     V(j, Ue[end]), V(j, Ue[1])])
    end
    rows
end
function systemA(pr)
    S = pr.S; L = pr.L; U = pr.U
    total = 0
    for (Lf, emb, yv, mu) in extend(pr.K, pr.Py)
        mu == 1 || error("multiple y root")
        Lz, z = polynomial_ring(Lf, "z")
        Se = emb(S); Le = [emb(x) for x in L]; Ue = [[emb(x) for x in u] for u in U]
        G = sum(AJ[j] * yv^j * (j - Se) * Le[j] for j in 1:6)
        Pp = sum(j * AJ[j] * Le[j] * yv^(j - 1) for j in 1:6)          # P'(y)
        check(G + Se * (1 - Se) == yv * Pp, "G* + S(1-S) = y P'(y)")
        gdir = pr.tag == "j" ? directA(pr, Lf, emb, yv, Lz, z) : directA_q(pr, Lf, emb, yv, Lz, z)
        for (variant, h1) in [("recurrence.md row 1", Lz(-2)), ("corrected row 1", (1 + z) * AJ[1] * yv - 2)]
            println("  [$variant] y-root field degree $(degree(Lf))")
            rows = amatrix(Lz, z, Lf, yv, Se, Le, Ue, h1)
            g = det(matrix(Lz, 6, 6, [rows[i][q] for i in 1:6 for q in 1:6]))
            qq = divrem(gdir, g)
            prop = iszero(qq[2]) && degree(qq[1]) == 0
            println("  [$variant] det A(z) has degree $(degree(g)); proportional to the direct determinant of the original rows: $prop")
            check(degree(g) == 5, "deg det A = 5")
            check(iszero(coeff(g, 0)), "z = 0 is a root")
            g1 = divexact(g, z)
            check(!iszero(coeff(g1, 0)), "z = 0 is a simple root (discarded)")
            check(degree(gcd(g1, derivative(g1))) == 0, "the other 4 roots are simple")
            check(!iszero(evaluate(g1, Lf(-1))), "no root z = -1")
            minor(col) = det(matrix(Lz, 5, 5, [rows[i][q] for i in 2:6 for q in 1:6 if q != col]))
            check(degree(gcd(g1, minor(6))) == 0, "five-row minor omitting lambda is a unit at the 4 roots")
            if pr.tag == "q"
                check(degree(gcd(g1, minor(5))) == 0, "q: five-row minor omitting mu is a unit at the 4 roots")
            end
            if variant == "corrected row 1"
                check(prop, "the corrected system is the first-order system of the original rows (direct Jacobian)")
                total += 4 * degree(Lf)
            end
        end
    end
    println("RESULT A$(pr.tag): branches (all conjugates) = $total")
    total
end
# direct A determinant for q from the original rows, without recurrence.md: with mu = 1 and t = xi^2,
#   k = k* + xi^2 lambda, X = k* + xi, r = k*(1 + rho xi), D = r(1+z), T = r(1 + xi^2 W), s = 2 + S + xi^2 F,
#   beta = -(1+S) xi^2 F + xi^2 B, c = (y + xi^2 Y)/r;
# the xi^0 and xi^1 coefficients of the six rows vanish identically in z, and the xi^2 coefficient is affine in
# (W, F, B, Y, lambda); its 6x6 matrix [W, F, B, Y, (constant = mu column), lambda] is a constant column transform of
# the A matrix (H = P'(y) Y r + sum_j A_j y^j m_j), so its determinant must be proportional.
function directA_q(pr, Lf, emb, yv, Lz, z)
    kq, r0, S, rho = emb(pr.kq), emb(pr.r), emb(pr.S), emb(pr.rho)
    R = PSRing(Lz, 5)
    xi = psgen(R)
    cst(x) = psconst(R, Lz(x))
    function coef2(dW, dF, dB, dY, dl)
        k = cst(kq) + xi^2 * cst(dl)
        X = cst(kq) + xi
        r = cst(r0) * (1 + cst(rho) * xi)
        D = r * (1 + psconst(R, z))
        T = r * (1 + xi^2 * cst(dW))
        s = cst(2 + S) + xi^2 * cst(dF)
        be = -(1 + cst(S)) * xi^2 * cst(dF) + xi^2 * cst(dB)
        c = (cst(yv) + xi^2 * cst(dY)) * inv(r)
        n, _, _ = iib_moments(k, X)
        rr = rows6(n, D, T, s, be, c)
        for q in 1:6
            (absprec(rr[q]) >= 3 && (isempty(rr[q].c) || rr[q].v >= 2)) || error("q direct: xi^0 or xi^1 coefficient nonzero, or precision")
        end
        [coef(rr[q], 2) for q in 1:6]
    end
    b0 = coef2(0, 0, 0, 0, 0)
    cols = [coef2(1, 0, 0, 0, 0) .- b0, coef2(0, 1, 0, 0, 0) .- b0, coef2(0, 0, 1, 0, 0) .- b0, coef2(0, 0, 0, 1, 0) .- b0, b0,
            coef2(0, 0, 0, 0, 1) .- b0]
    det(matrix(Lz, 6, 6, [cols[q][i] for i in 1:6 for q in 1:6]))
end
# direct A determinant from the original rows: centre (k*, X*, D = r(1+z), T = r, s = 2+S, beta = 0, c = y/r)
function directA(pr, Lf, emb, yv, Lz, z)
    kq, Xq, r, S = emb(pr.kq), emb(pr.Xq), emb(pr.r), emb(pr.S)
    DR = DualRing(Lz)
    base = [Lz(kq), Lz(Xq), r * (1 + z), Lz(r), Lz(2 + S), zero(Lz), Lz(yv * inv(r))]   # k, X, D, T, s, beta, c
    cols = [4, 5, 6, 7, 1, 2]
    Jm = Matrix{typeof(z)}(undef, 6, 6)
    for (ci, v) in enumerate(cols)
        x = [Dual(base[m], m == v ? one(Lz) : zero(Lz), DR) for m in 1:7]
        n, _, _ = iib_moments(x[1], x[2])
        rr = rows6(n, x[3], x[4], x[5], x[6], x[7])
        for q in 1:6
            iszero(rr[q].a) || error("centre is not a solution of the original rows")
            Jm[q, ci] = rr[q].b
        end
    end
    det(matrix(Lz, Jm))
end

# ---------- B (j) ----------
function systemB_j(pr)
    S = pr.S; L = pr.L; U = pr.U; K = pr.K
    Ka, a = polynomial_ring(K, "a")
    Vb(j, u) = (j * u[j] + (a - j - 1) * u[j+1]) * inv(L[j])               # V_j(a, 0)
    H(j) = [Ka(j - S), Ka(-1), Vb(j, U[1]), Vb(j, U[2])]                     # columns l, B, lambda, mu
    f = det(matrix(Ka, 4, 4, [H(j)[q] for j in 3:6 for q in 1:4]))
    println("  B: det(a) = ", f)
    check(degree(f) == 2, "deg det B = 2")
    check(degree(gcd(f, derivative(f))) == 0, "squarefree")
    check(!iszero(coeff(f, 0)), "nonzero constant term (a != 0)")
    fd = directB(pr, Ka, a, 2)
    qq = divrem(fd, f)
    check(iszero(qq[2]) && degree(qq[1]) == 0, "direct Jacobian determinant of the original rows 3..6 = const * det B(a)")
    total = 0
    for (La, emb, av, mu) in extend(K, f)
        # rows 3..5 solve for l, B, mu with lambda = 1: 3x3 matrix (columns l, B, mu)
        Vbe(j) = (j * emb(U[2][j]) + (av - j - 1) * emb(U[2][j+1])) * inv(emb(L[j]))
        M3 = matrix(La, 3, 3, [q == 1 ? La(j) - emb(S) : (q == 2 ? La(-1) : Vbe(j)) for j in 3:5 for q in 1:3])
        check(!iszero(det(M3)), "rows 3..5 solve for (l, B, mu) at the root a")
        # row 1: coefficient of W is y P'(y), a unit at the (simple, nonzero) roots of P
        total += degree(La) * degree(pr.Py)
    end
    check(degree(gcd(pr.Py, derivative(pr.Py))) == 0, "y P'(y) is a unit at the roots of P")
    println("RESULT Bj: branches (all conjugates) = $total")
    total
end
# direct B determinant: Jacobian of the original rows 3..6 in (T, beta, X, k) [or (T, beta, k) for pure] at
# (k*, X*, D = r, T = r, s = 2+S+a, beta = -(1+S) a), as a polynomial in a
function directB(pr, Ka, a, ndir)
    K = pr.K
    DR = DualRing(Ka)
    base = [Ka(pr.kq), Ka(pr.Xq), Ka(pr.r), Ka(pr.r), 2 + pr.S + a, -(1 + pr.S) * a, zero(Ka)]
    cols = ndir == 2 ? [4, 6, 2, 1] : [4, 6, 1]
    Jm = Matrix{typeof(a)}(undef, 4, length(cols))
    for (ci, v) in enumerate(cols)
        x = [Dual(base[m], m == v ? one(Ka) : zero(Ka), DR) for m in 1:7]
        n, _, _ = iib_moments(x[1], x[2])
        rr = rows6(n, x[3], x[4], x[5], x[6], x[7])
        for (qi, q) in enumerate(3:6)
            iszero(rr[q].a) || error("centre is not a solution of the original rows 3..6")
            Jm[qi, ci] = rr[q].b
        end
    end
    ndir == 2 ? det(matrix(Ka, Jm)) : Jm
end

# ---------- C ----------
function systemC(pr)
    S = pr.S; L = pr.L; U = pr.U; K = pr.K
    nd = length(U)
    H(j) = [K(j - S), K(-1), [u[j+1] * inv(L[j]) for u in U]...]
    rhs(j) = -Jj(j, S) * (S + 2)
    ncol = 2 + nd
    A = matrix(K, ncol, ncol, [H(j)[q] for j in 3:(2+ncol) for q in 1:ncol])
    check(!iszero(det(A)), "C: rows 3..$(2+ncol) solve for (l, B, directions) / w^2")
    b = solve_init(A, matrix(K, ncol, 1, [rhs(j) for j in 3:(2+ncol)]))
    bv = [b[i, 1] for i in 1:ncol]
    for j in (3+ncol):6
        check(sum(H(j)[q] * bv[q] for q in 1:ncol) == rhs(j), "C: row $j consistent")
    end
    for q in 3:ncol; check(!iszero(bv[q]), "C: direction coefficient $(q-2) nonzero"); end
    Jst = -(Jj(2, S) * (S + 2) + sum(H(2)[q] * bv[q] for q in 1:ncol)) * L[2] * QQ(1, 2)
    check(!iszero(Jst), "C: J* != 0")
    check(!iszero(S + 2), "C: S + 2 != 0")
    Ky = pr.Ky; y = gen(Ky)
    dP = y * derivative(pr.P)
    check(degree(gcd(pr.Py, dP)) == 0, "C: y P'(y) unit at the roots")
    check(degree(gcd(pr.Py, dP + Jst)) == 0, "C: J* + y P'(y) unit at the roots (w finite, 1 + w unit)")
    total = degree(K) * degree(pr.Py) * (pr.tag == "q" ? 2 : 1)
    println("RESULT C$(pr.tag): branches (all conjugates) = $total")
    total
end
solve_init(A, b) = inv(A) * b

# ---------- pure (k = K(X), r = X, S = 0), X generic: over F = Q(X) ----------
function pure()
    F = fraction_field(Qx); Xg = F(xq)
    Kfun = (4 * Xg^3 - 9 * Xg^2 + 5 * Xg) * inv(6 * Xg^2 - 15 * Xg + 10)
    pr = profile("pure", F, Kfun, Xg, Xg, F(0))
    U = pr.U[1]; L = pr.L
    check(all(L[j] == 1 for j in 1:6), "pure: L_j = 1 (S = 0)")
    Fa, a = polynomial_ring(F, "a")
    V(j) = j * Fa(U[j]) + (a - j - 1) * Fa(U[j+1])                         # V_j(a, 0), L_j = 1
    d1 = V(3) - 2 * V(4) + V(5); d2 = V(4) - 2 * V(5) + V(6)
    check(degree(d1) <= 1 && degree(d2) <= 1, "pure B: second differences linear in a")
    res = coeff(d1, 0) * coeff(d2, 1) - coeff(d1, 1) * coeff(d2, 0)   # resultant of two linear forms in a
    num = numerator(res); den = denominator(res)
    println("  pure B: resultant numerator degree $(degree(num)); factors: ", [(degree(f), m) for (f, m) in factor(num)])
    B15 = Qx([5, -6, 2]) * Qx([50, -180, 225, -120, 24]) * Qx([-5000, 32550, -95250, 164075, -183240, 137623, -69552, 22824, -4416, 384])
    # direct cross-check: original rows 3..6, Jacobian in (T, beta, k) at (K(X), X, D = X, T = X, s = 2 + a, beta = -a)
    Jm = directB(merge(pr, (tag = "pure",)), Fa, a, 1)
    m1 = det(matrix(Fa, 3, 3, [Jm[i, q] for i in 1:3 for q in 1:3])); m2 = det(matrix(Fa, 3, 3, [Jm[i, q] for i in 2:4 for q in 1:3]))
    println("  direct minors: degrees in a ", degree(m1), ", ", degree(m2))
    rd = numerator(resultant(m1, m2))
    println("  direct: resultant numerator degree $(degree(rd)); factors: ", [(degree(f), m) for (f, m) in factor(rd)])
    totalB = 0
    for (f, m) in factor(num)
        degree(f) == 0 && continue
        KX, xr = number_field(f, "x")
        ev(z) = (nz = numerator(z); dz = denominator(z); vd = evaluate(dz, xr); iszero(vd) ? nothing : evaluate(nz, xr) * inv(vd))
        # guards: k = K(X) defined, k != 0, 1, X != 0
        kv = ev(Kfun)
        c1 = ev(coeff(d1, 1)); c0 = ev(coeff(d1, 0)); e1 = ev(coeff(d2, 1)); e0 = ev(coeff(d2, 0))
        ok = kv !== nothing && !iszero(kv) && !iszero(kv - 1) && !iszero(xr) && all(x -> x !== nothing, [c1, c0, e1, e0])
        av = nothing
        if ok
            if !iszero(c1); av = -c0 * inv(c1); elseif !iszero(e1); av = -e0 * inv(e1); end
            ok = av !== nothing && !iszero(av) && iszero(c1 * av + c0) && iszero(e1 * av + e0)
        end
        # (with lambda = 1, rows 3..6 then determine l, B uniquely: V_j is affine in j and the columns (j, -1) are
        # independent)
        println("  factor of degree $(degree(f)) (multiplicity $m): ", ok ? "valid (a != 0, guards units), simple root: $(m == 1)" : "excluded (guard or a = 0 / a undetermined): $f",
                ", divides B15: ", iszero(rem(B15, f)))
        if ok
            m == 1 || error("multiple root of the B resultant at a valid factor")
            totalB += degree(f) * 6
        end
    end
    check(degree(gcd(pr.Py, derivative(pr.Py))) == 0, "pure: P squarefree with nonzero roots; y P'(y) unit")
    println("RESULT Bpure: branches (all conjugates) = $totalB")
    # C pure: rows 3..6 in (l', B', lambda') with right side -2 J_j; augmented determinant
    Cm = matrix(F, 4, 4, [q == 1 ? F(j) : (q == 2 ? F(-1) : (q == 3 ? U[j+1] : F(2 * j * (j - 1)))) for j in 3:6 for q in 1:4])
    dC = det(Cm)
    numC = numerator(dC)
    println("  pure C: augmented determinant numerator degree $(degree(numC)); factors: ", [(degree(f), m) for (f, m) in factor(numC)])
    C8 = Qx([1000, -6050, 15900, -23730, 22050, -13093, 4860, -1032, 96])
    totalC = 0
    Ky, y = polynomial_ring(QQ, "y")
    P = sum(AJ[j] * y^j for j in 1:6) - 1
    for (f, m) in factor(numC)
        degree(f) == 0 && continue
        KX, xr = number_field(f, "x")
        evC(z) = (nz = numerator(z); dz = denominator(z); vd = evaluate(dz, xr); iszero(vd) ? nothing : evaluate(nz, xr) * inv(vd))
        kv = evC(Kfun)
        Ue = [evC(u) for u in U]
        ok = kv !== nothing && !iszero(kv) && !iszero(kv - 1) && !iszero(xr) && all(x -> x !== nothing, Ue)
        if ok
            A3 = matrix(KX, 3, 3, [q == 1 ? KX(j) : (q == 2 ? KX(-1) : Ue[j+1]) for j in 3:5 for q in 1:3])
            ok = !iszero(det(A3))
            if ok
                b = inv(A3) * matrix(KX, 3, 1, [KX(-2 * j * (j - 1)) for j in 3:5])
                lp, Bp, lam = b[1, 1], b[2, 1], b[3, 1]
                ok = ok && (6 * lp - Bp + lam * Ue[7] == -2 * 30)     # row 6 consistency
                Jst = -(2 * 2 + 2 * lp - Bp + lam * Ue[3]) * QQ(1, 2)
                KXy, yy = polynomial_ring(KX, "y")
                PK = KXy([KX(coeff(P, i)) for i in 0:6])
                dP = yy * derivative(PK)
                ok = ok && !iszero(lam) && !iszero(Jst) && degree(gcd(PK, dP + Jst)) == 0
            end
        end
        println("  factor of degree $(degree(f)) (multiplicity $m): ", ok ? "valid (lambda, J* units, J* + yP' unit)" : "excluded: $f", ", divides C8: ", iszero(rem(C8, f)))
        if ok
            m == 1 || error("multiple root of the C determinant at a valid factor")
            totalC += degree(f) * 6
        end
    end
    println("RESULT Cpure: branches (all conjugates) = $totalC")
    println("SUMMARY pure: Bpure $totalB (90), Cpure $totalC (48)")
end

mode = length(ARGS) >= 1 ? ARGS[1] : "qj"
if mode == "none"
elseif mode == "pure"
    pure()
else
Kq, aq = number_field(Qx([10, -15, 6]), "kq")
prq = profile("q", Kq, aq, aq, aq, Kq(1))
prq = merge(prq, (tag = "q",))
Aq = systemA(prq); Cq = systemC(prq)
Kj, aj = number_field(Qx([-3, 25, -39, 18]), "kj")
prj = profile("j", Kj, aj, Kj(1 // 2), (36 * aj^2 - 63 * aj + 45) * QQ(1, 17), (-252 * aj^2 + 492 * aj - 230) * QQ(1, 17))
prj = merge(prj, (tag = "j",))
Aj = systemA(prj); Bj = systemB_j(prj); Cj = systemC(prj)
println("SUMMARY q, j: Aq $Aq (40), Cq $Cq (20), Aj $Aj (72), Bj $Bj (36), Cj $Cj (18)")
end
