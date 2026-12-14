# Modular objects for the simple layer (claim 3). Own code.
include("common.jl")

# evaluate a QQ mpoly (universal, in n variables) at ring elements vals, caching powers
function eval_cached(p, vals, R)
    pw = Dict{Tuple{Int,Int},Any}()
    getpw(i, n) = get!(pw, (i, n)) do
        n == 1 ? vals[i] : getpw(i, n - 1) * vals[i]
    end
    res = zero(R)
    for (c, e) in zip(coefficients(p), exponent_vectors(p))
        t = nothing
        for (i, ei) in enumerate(e)
            ei == 0 && continue
            t = t === nothing ? getpw(i, ei) : t * getpw(i, ei)
        end
        F = coefficient_ring(R)
        cc = R(F(numerator(c)) // F(denominator(c)))
        res += t === nothing ? cc : cc * t
    end
    return res
end

# map a QQ mpoly in (k, x) to F_p; assert p-integrality
function modp(p, Fp, Rp)
    for c in coefficients(p)
        @assert !iszero(Fp(denominator(c))) "denominator divisible by p"
    end
    return map_coefficients(c -> Fp(numerator(c)) // Fp(denominator(c)), p; parent = Rp)
end

struct ModSetup
    p::Int
    Fp
    Rp      # F_p[k, x]
    C; v; nz; hank
    m       # seven raw cofactors m_j(v(k, x)) as mpolys mod p
    dsc     # universal sextic discriminant (QQ mpoly in a0..a6)
    mcof    # universal cofactors (QQ mpolys in w1..w5)
end

function mod_setup(path, p)
    C, v, nz = load_regular(path)
    Fp = GF(p)
    Rp, (k, x) = polynomial_ring(Fp, ["k", "x"])
    Cp = modp(C, Fp, Rp); vp = [modp(a, Fp, Rp) for a in v]; nzp = [modp(a, Fp, Rp) for a in nz]
    # stage-nine Hankel-face factors (end_checks README, "One univariate opposite-prefix test")
    hank = [6k^2 - 15k + 10, 6k^2 - 4k * x - 11k + 5x + 5, 6k * x^2 - 15k * x + 10k - 4x^3 + 9x^2 - 5x]
    mcof = cofactors(W)
    m = [eval_cached(mj, vp, Rp) for mj in mcof]
    _, _, dsc = sextic_disc()
    return ModSetup(p, Fp, Rp, Cp, vp, nzp, hank, m, dsc, mcof)
end

# univariate (in x) specializations at k = kappa in a field F
function spec_x(f, kappa, Fx)
    xx = gen(Fx)
    res = zero(Fx)
    for (c, e) in zip(coefficients(f), exponent_vectors(f))
        res += parent(kappa)(lift(ZZ, c)) * kappa^e[1] * xx^e[2]
    end
    return res
end

# D(kappa, x) = disc_c Phi as a polynomial in x
function disc_x(S::ModSetup, kappa, Fx)
    mx = [spec_x(mj, kappa, Fx) for mj in S.m]
    ax = [KVEC[j] * mx[j] for j in 1:7]
    return eval_cached(S.dsc, ax, Fx), mx
end

qf(F, r) = (r = QQ(r); F(numerator(r)) // F(denominator(r)))

# formal resultant Res_{m,n}(f, g) of polynomials with deg f <= m, deg g <= n (homogeneous convention)
function formal_res(f, g, m, n)
    df, dg = degree(f), degree(g)
    if df == m
        return leading_coefficient(f)^(n - dg) * resultant(f, g)
    elseif dg == n
        s = isodd(m * n + n * df) ? -1 : 1
        return s * leading_coefficient(g)^(m - df) * resultant(f, g)
    else
        return zero(base_ring(f))
    end
end

Bpair(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))

# opposite-prefix polynomials (end_checks README, "One univariate opposite-prefix test")
function prefix_polys(f, Fy)   # f: physical quintic coefficients f_1..f_5 in F; returns (P7, P12) in Fy = F[G]
    F = base_ring(Fy); G = gen(Fy)
    Sv = [sum(f[i] * qf(F, QQ(1, i + 1)) * qf(F, Bpair(i + 1, j)) for i in 1:5) for j in 1:7]   # S'_j = B(Jf, t'^j)
    return prefix_from_S(Sv, Fy)
end
function prefix_from_S(Sv, Fy)
    F = base_ring(Fy); G = gen(Fy)
    Hs = [Fy(Sv[j+1]) - G * Sv[j] for j in 1:6]
    M = matrix(Fy, 3, 4, [Hs[1+i+j] for i in 0:2 for j in 0:3])
    pc = [(-1)^j * det(M[:, [c for c in 1:4 if c != j + 1]]) for j in 0:3]
    @assert all(iszero, M * matrix(Fy, 4, 1, pc))
    Dd = 2 * sum(pc[j+1] * Sv[j+4] * qf(F, QQ(1, (j + 3) * (j + 4))) for j in 0:3)
    Ee = sum(pc[j+1] * Sv[j+3] * qf(F, QQ(1, (j + 2) * (j + 3))) for j in 0:3)
    Uu = 2 * sum(pc[j+1] * Hs[j+3] * qf(F, QQ(1, j + 3)) for j in 0:3)
    Vv = sum(pc[j+1] * Hs[j+2] * qf(F, QQ(1, j + 2)) for j in 0:3)
    P7 = Dd * Vv - Ee * Uu
    P12 = sum(pc[i+1] * Dd^i * Ee^(3 - i) for i in 0:3)
    return P7, P12
end

