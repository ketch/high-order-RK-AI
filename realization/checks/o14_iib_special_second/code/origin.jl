# Origin group (k, X) -> (0, 0) with c -> infinity: own weighted scaling of our six rows.
# Substitution: k = r z^3, X = k Y, D = k d, T = k t, c = 1/(r z^2) (so c k = z), parameter z.
# Each row (cleared of c) is divided by its exact power of z; at z = 0 this gives the initial system in
# (Y, d, t, r, s, b). We (1) solve it: rows 5, 6 force s, b; the remaining four equations are eliminated exactly over
# Q to a polynomial in Y; (2) check, modulo p on the residue algebra of the relevant factor, that every solution has
# an invertible 6 x 6 Jacobian (so one smooth arc in z through each, Hensel + implicit function theorem);
# (3) compute exact weighted lower bounds for v(U_j), v(M_j) and the resulting permutation bound for v(h).
include("base.jl")
include("modalg.jl")

const OR, (z, r, Y, d, t, sv, bv) = polynomial_ring(QQ, ["z", "r", "Y", "d", "t", "s", "b"])
# substitute into a polynomial of QR; c = 1/(r z^2) handled by multiplying with (r z^2)^dc
function subst_origin(p)
    dc = degree(p, VC)
    acc = zero(OR)
    kk_ = r * z^3
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        a, bx, dd, tt, ss, bb, cc = ex
        acc += cf * kk_^a * (kk_ * Y)^bx * (kk_ * d)^dd * (kk_ * t)^tt * sv^ss * bv^bb * (r * z^2)^(dc - cc)
    end
    acc, dc
end
function zval(F)
    minimum(ex[1] for ex in exponent_vectors(F))
end
function lowpart(F)
    v = zval(F)
    acc = zero(OR)
    for (cf, ex) in zip(coefficients(F), exponent_vectors(F))
        if ex[1] == v
            e2 = copy(ex); e2[1] = 0
            acc += cf * prod(gens(OR)[i]^e2[i] for i in 1:7)
        end
    end
    acc, v
end
G0 = []
for j in 1:6
    F, dc = subst_origin(ROWS[j])
    L0, v = lowpart(F)
    # remove the content in r (a power of r) and constants
    push!(G0, L0)
    println("row $j: z-order of the cleared row $v (with (r z^2)^$dc cleared)")
end
println("initial rows 5, 6 factored:")
println("  ", factor(G0[5])); println("  ", factor(G0[6]))
# solve rows 5, 6 for s, b (linear)
M = [coeff(G0[i], [6], [1]) for i in 5:6]
println("rows 5,6 degrees in s, b: ", [(degree(G0[i], 6), degree(G0[i], 7)) for i in 5:6])

# ---- step 2: s = 14, b = -42; the four remaining initial rows ----
G1 = [evaluate(g, [6, 7], [OR(14), OR(-42)]) for g in G0[1:4]]
for (i, g) in enumerate(G1)
    println("row $i after s = 14, b = -42: degrees (r, Y, d, t) = ", [degree(g, v) for v in 2:5], ", terms ", length(g))
    fl = factor(g)
    println("   factors: ", join(["$(total_degree(f))^$e" for (f, e) in fl], " "), "   unit ", unit(fl))
    for (f, e) in fl
        total_degree(f) > 1 && println("      ", f)
    end
end

# ---- step 3: exact elimination over Q ----
nontriv(g) = begin
    fl = factor(g)
    fs = [f for (f, e) in fl if total_degree(f) > 1]
    @assert length(fs) == 1
    fs[1]
end
F = [nontriv(g) for g in G1]
# R = r^2 from F1 (linear in r^2): F1 = r^2 * A1 + B1
A1 = coeff(F[1], [2], [2]); B1 = coeff(F[1], [2], [0])
@assert F[1] == r^2 * A1 + B1
A2 = coeff(F[2], [2], [2]); B2 = coeff(F[2], [2], [0])
@assert F[2] == r^2 * A2 + B2
# eliminate r^2: E2 = A2*B1 - A1*B2 (in Y, d, t)
E2 = A2 * B1 - A1 * B2
E2 = nontriv(E2 == 0 ? one(OR) : E2) |> x -> x
println("E2 (r eliminated): degrees (Y,d,t) = ", [degree(E2, v) for v in 3:5])
R1 = resultant(F[3], F[4], 5)          # eliminate t
R2 = resultant(F[3], E2, 5)
println("R1, R2 degrees (Y, d): ", [degree(R1, 3), degree(R1, 4)], " ", [degree(R2, 3), degree(R2, 4)])
RY = resultant(R1, R2, 4)              # eliminate d
Qy, yy = polynomial_ring(QQ, "Y")
uY = Qy([coeff(RY, [3], [i]) |> c -> (iszero(c) ? QQ(0) : leading_coefficient(c)) for i in 0:degree(RY, 3)])
@assert all(total_degree(coeff(RY, [3], [i])) <= 0 for i in 0:degree(RY, 3))
println("eliminant in Y: degree ", degree(uY))
for (f, e) in factor(uY)
    println("   factor degree ", degree(f), " multiplicity ", e, degree(f) <= 3 ? "  $f" : "")
end

# ---- step 4: the solutions over each factor; Jacobian of the full initial system ----
vars6 = [3, 4, 5, 2, 6, 7]     # Y, d, t, r, s, b
Jsym = [derivative(G0[i], v) for i in 1:6, v in vars6]
for (f, e) in factor(uY)
    degree(f) <= 1 && continue
    K, a = number_field(f, "a")
    Kx, xx = polynomial_ring(K, "x")
    # d: gcd of R1(a, d) and R2(a, d)
    toK(p, v) = Kx([sum((coeff(p, [3, v], [i, j]) |> c -> iszero(c) ? zero(K) : K(leading_coefficient(c))) * a^i for i in 0:degree(p, 3); init = zero(K)) for j in 0:degree(p, v)])
    g = gcd(toK(R1, 4), toK(R2, 4))
    println("factor of degree $(degree(f)): gcd in d of degree ", degree(g))
    degree(g) == 1 || continue
    dv = -coeff(g, 0) // coeff(g, 1)
    # t from F4 (linear in t)
    evYd(p) = evaluate(p, [3, 4], [OR(0), OR(0)])  # placeholder (unused)
    cfT = [sum((coeff(F[4], [3, 4, 5], [i, j, l]) |> c -> iszero(c) ? zero(K) : K(leading_coefficient(c))) * a^i * dv^j for i in 0:3, j in 0:1; init = zero(K)) for l in 0:1]
    tv = -cfT[1] // cfT[2]
    # R from F1: r^2 A1 + B1 = 0
    evK(p) = begin
        acc = zero(K)
        for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
            @assert ex[1] == 0 && ex[2] == 0 && ex[6] == 0 && ex[7] == 0
            acc += K(cf) * a^ex[3] * dv^ex[4] * tv^ex[5]
        end
        acc
    end
    Rv = -evK(B1) // evK(A1)
    chk = [evK(F[3]), evK(F[4]), evK(A2) * Rv + evK(B2)]
    println("   d, t found; checks F3, F4, F2 vanish: ", all(iszero, chk), "; R = r^2 nonzero: ", !iszero(Rv),
            "; Y - 2, Y^2 - Y - 1 nonzero: ", !iszero(a - 2), " ", !iszero(a^2 - a - 1))
    # Jacobian determinant as a polynomial in r over K, reduced modulo r^2 - R
    Kr, rr = polynomial_ring(K, "rr")
    evKr(p) = begin
        acc = zero(Kr)
        for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
            ex[1] > 0 && continue          # z = 0
            acc += K(cf) * rr^ex[2] * a^ex[3] * dv^ex[4] * tv^ex[5] * K(14)^ex[6] * K(-42)^ex[7]
        end
        acc
    end
    JM = matrix(Kr, 6, 6, [evKr(Jsym[i, j]) for i in 1:6 for j in 1:6])
    dJ = det(JM)
    dred = rem(dJ, rr^2 - Rv)
    a0 = coeff(dred, 0); a1 = coeff(dred, 1)
    nrm = a0^2 - a1^2 * Rv
    println("   6x6 Jacobian at (Y, d, t, +-r, 14, -42): norm of det modulo r^2 - R nonzero: ", !iszero(nrm),
            "  -> $(2 * degree(f)) simple points")
end

# ---- step 5: exact formal z-orders of the entries of h and the permutation lower bound for v(h) ----
# Work with W = r z^2 (so c = 1/W, v(W) = 2): multiply every entry by W^5 (6 columns -> factor W^30 on h).
Wz = r * z^2
kk_ = r * z^3; XX_ = r * z^3 * Y; TT_ = r * z^3 * t
# convert from QR to OR: evaluate the QR polynomial NU[j](k, X) at OR elements
function qr2or(p)
    acc = zero(OR)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        acc += cf * kk_^ex[1] * XX_^ex[2]
    end
    acc
end
nO = [qr2or(NU[j]) for j in 1:6]
# scaled U_j * W^5 = W^(6-j) n_j  (since U_j = c^(j-1) n_j = n_j / W^(j-1))
Us = [Wz^(6 - j) * nO[j] for j in 1:6]
U0s = sum(theta[j] * Us[j] for j in 1:6)
cT = z * t                                   # c T = (1/(r z^2)) (r z^3 t)
Ms = [j * cT * (j == 1 ? U0s : Us[j-1]) - j * Us[j] for j in 1:6]
M0s = sum(theta[j] * Ms[j] for j in 1:6)
ellv(V, V0) = [j * (j == 1 ? V0 : V[j-1]) for j in 1:6]
Hv(V, V0) = vcat([sum((54 * theta[j] + (j < 6 ? (j + 1) * theta[j+1] : 0)) * V[j] for j in 1:6)],
                 [j * (j - 1) * (j == 2 ? V0 : V[j-2]) for j in 2:6])
cols = [Us, Ms, ellv(Us, U0s), ellv(Ms, M0s), Hv(Us, U0s), Hv(Ms, M0s)]
zord(p) = iszero(p) ? 10^6 : minimum(ex[1] for ex in exponent_vectors(p))
ordm = [zord(cols[cI][j]) for cI in 1:6, j in 1:6]
println("formal z-orders of the scaled entries (columns U, M, lU, lM, HU, HM; rows j = 1..6):")
for cI in 1:6
    println("   ", ordm[cI, :])
end
function allperms(n)
    n == 1 && return [[1]]
    out = Vector{Vector{Int}}()
    for p in allperms(n - 1), pos in 1:n
        q = copy(p); insert!(q, pos, n); push!(out, q)
    end
    out
end
best = minimum(sum(ordm[i, p[i]] for i in 1:6) for p in allperms(6))
println("permutation lower bound for the scaled determinant: $best; v(h) >= $best - 30*2 = $(best - 60)")
println("raw orders v(U_j) >= ", [zord(Us[j]) - 10 for j in 1:6], "   (U_j = scaled / W^5, v(W) = 2)")

# ---- step 6: orders of X, E3, n6, D, u, T, c, Delta (formal lower bounds; exactness of the Delta order) ----
DD_ = r * z^3 * d
function qr2or3(p)
    acc = zero(OR)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        @assert ex[4] == 0 && ex[5] == 0 && ex[6] == 0 && ex[7] == 0
        acc += cf * kk_^ex[1] * XX_^ex[2] * DD_^ex[3]
    end
    acc
end
oE3 = zord(qr2or3(E3)); on6 = zord(qr2or3(N6)); ou = zord(qr2or3(CC.u)); dl = qr2or3(Delta); oD = zord(dl)
# leading coefficient of Delta in z: must be nonzero at the solutions (Y != 2 there)
lcD = sum(cf * prod(gens(OR)[i]^ex[i] for i in 2:7) for (cf, ex) in zip(coefficients(dl), exponent_vectors(dl)) if ex[1] == oD)
println("formal orders: v(E3) >= $oE3, v(n6) >= $on6, v(u) >= $ou, v(Delta) >= $oD with leading coefficient ", factor(lcD))
println("ORIGIN places 32 b $(best - 60) orders 3 $oE3 $on6 3 $ou 3 -2 $oD")
