# II-beta opening test (own formulation from README Section 3, opening II, beta).
# Normalized time (unit c' = c'_4): N((t - x) h) = lam * F(h) for h = t^i, i = 1..5, with
# F(h) = h(k) - a h(1), a = k^3 (6k^2 - 15k + 10), and N(J^2 q) = 0, q = t(t-1)(t-1/2)(t-k).
# Physical moments m_j = N(t^j) (opposite physical time), X = c x, Y = c k, lam' = lam / c^4:
#   (i)  m_{i+1} - X m_i - lam' [c^5 Y^i - c^i Y^3 (6Y^2 - 15 c Y + 10 c^2)] = 0,  i = 1..5
#   (ii) 4 m_6 - (9c + 6Y) m_5 + (5c^2 + 15 c Y) m_4 - 10 c^2 Y m_3 = 0
# (i) is linear in (X, lam', 1): necessary condition rank <= 2 of the 5x3 matrix
#   [ -m_i ,  -(c^5 Y^i - c^i Y^3 phi) ,  m_{i+1} ],  i.e. all ten 3x3 minors vanish.
# We look for common zeros (c, Y) with c != 0 and Y/c not in {0, 1} over the algebraic closure.
# (For k in {0,1} the row F vanishes on V_5 and condition (i) is empty; such k violate the
# opening-II guard k(k-1) != 0.)
using Nemo

function det3(M)
    M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
    M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
end

function iib_minors(m, Kc, cc, KcY, Yv)
    phi = 6 * Yv^2 - 15 * cc * Yv + 10 * cc^2
    col1 = [KcY(-m[i]) for i in 1:5]
    col2 = [-(cc^5 * Yv^i - cc^i * Yv^3 * phi) for i in 1:5]
    col3 = [KcY(m[i+1]) for i in 1:5]
    mins = typeof(Yv)[]
    for r in [(i, j, k) for i in 1:5 for j in i+1:5 for k in j+1:5]
        M = [col1[r[1]] col2[r[1]] col3[r[1]]; col1[r[2]] col2[r[2]] col3[r[2]]; col1[r[3]] col2[r[3]] col3[r[3]]]
        push!(mins, det3(M))
    end
    mins
end

# remove from G every irreducible factor it shares with h (saturation)
function sat_remove(G, h)
    iszero(G) && return G
    while true
        g = gcd(G, h)
        degree(g) == 0 && return G
        G = divexact(G, g)
    end
end

# returns a NamedTuple; survivors == false means no (c,Y) with c != 0 passes
function iib_test(m)
    K = parent(m[1])
    Kc, cc = polynomial_ring(K, "c")
    KcY, Yv = polynomial_ring(Kc, "Y")
    mins = iib_minors(m, Kc, cc, KcY, Yv)
    num = 4 * m[6] - 9 * cc * m[5] + 5 * cc^2 * m[4]
    den = 6 * m[5] - 15 * cc * m[4] + 10 * cc^2 * m[3]
    allzero = all(iszero, mins)
    # case a: den(c) != 0, Y = num/den
    G = zero(Kc)
    for Mi in mins
        dY = degree(Mi)
        dY < 0 && continue
        h = sum(coeff(Mi, k) * num^k * den^(5 - k) for k in 0:dY)
        G = gcd(G, h)
    end
    # remove c = 0, den = 0 (treated in case b) and the degenerate openings k = Y/c in {0, 1}
    # (Y = 0 <=> num = 0; Y = c <=> num - c den = 0), excluded by the opening guard k(k-1) != 0
    Ga = sat_remove(sat_remove(sat_remove(sat_remove(G, cc), den), num), num - cc * den)
    dega = iszero(Ga) ? -2 : degree(Ga)   # -2 marks identically zero
    # case b: num(c) = den(c) = 0, c != 0, Y free
    hb = sat_remove(gcd(num, den), cc)
    if iszero(num) && iszero(den)
        hb = zero(Kc)
    end
    caseb = false
    if iszero(hb)
        caseb = true
    elseif degree(hb) > 0
        for (fb, _) in factor(hb)
            Lb, wb = degree(fb) == 1 ? (K, -coeff(fb, 0) // coeff(fb, 1)) : begin
                Kx, xb = finite_field(fb, "xb"); (Kx, xb)
            end
            # minors at c = wb as polynomials in Y over Lb
            LY, Yl = polynomial_ring(Lb, "Yl")
            Gb = zero(LY)
            for Mi in mins
                hY = sum((evaluate(map_coefficients(x -> Lb(x), coeff(Mi, k)), wb)) * Yl^k for k in 0:max(degree(Mi), 0); init = zero(LY))
                Gb = gcd(Gb, hY)
            end
            Gb = sat_remove(sat_remove(Gb, Yl), Yl - wb)
            if iszero(Gb) || degree(Gb) > 0
                caseb = true
            end
        end
    end
    survives = allzero || dega != 0 || caseb
    return (survives = survives, deg_case_a = dega, deg_case_b = iszero(hb) ? -2 : degree(hb), caseb_survives = caseb, minors_all_zero = allzero)
end

# positive control: build moments of a genuine II-beta opening with random parameters over K
function iib_control(K, X, c, Y, lam)
    # m_{i+1} = X m_i + lam [c^5 Y^i - c^i Y^3 phi]; m_1 chosen so that (ii) holds
    phi = 6 * Y^2 - 15 * c * Y + 10 * c^2
    # m_j = alpha_j m_1 + beta_j
    al = [one(K)]; bt = [zero(K)]
    for i in 1:5
        push!(al, X * al[i]); push!(bt, X * bt[i] + lam * (c^5 * Y^i - c^i * Y^3 * phi))
    end
    co = [K(0), K(0), -10 * c^2 * Y, 5 * c^2 + 15 * c * Y, -(9 * c + 6 * Y), K(4)]
    A1 = sum(co[j] * al[j] for j in 1:6); B1 = sum(co[j] * bt[j] for j in 1:6)
    m1 = -B1 // A1
    return [al[j] * m1 + bt[j] for j in 1:6]
end

# ChatGPT's two II-beta generators (README Section 3), recomputed here as polynomials in the
# physical node X: h_j = m_{j+1} - X m_j, r = Dh h5 - S h4 + P h3, q = AE - BG.
# Their vanishing on every II-beta opening is checked symbolically in iib_rq_derive.py.
function iib_rq(m)
    K = parent(m[1])
    KX, Xv = polynomial_ring(K, "X")
    h = [m[j+1] - Xv * m[j] for j in 1:5]
    Dh = h[1] * h[3] - h[2]^2; S = h[1] * h[4] - h[2] * h[3]; P = h[2] * h[4] - h[3]^2
    r = Dh * h[5] - S * h[4] + P * h[3]
    A = 6 * Dh * h[5] - 10 * P * h[3]; B = -15 * Dh * h[4] + 10 * S * h[3]
    G = 4 * Dh * m[6] - 6 * S * m[5] + 10 * P * m[4]; E = -3 * Dh * m[5] + 5 * S * m[4] - 10 * P * m[3]
    q = A * E - B * G
    g = gcd(r, q)
    return (deg_r = degree(r), X3_coeff_nonzero = !iszero(coeff(r, 3)), deg_q = degree(q), deg_gcd_rq = degree(g))
end
