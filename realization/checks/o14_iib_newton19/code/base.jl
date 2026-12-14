# Own derivation of the IIbeta source equations from the write-up (sec6_bb.tex, sec7_iib.tex).
# Notation as in the write-up: kappa = k, chi = X, Omega_2 = D, Omega_1 = T, sigma = s, varphi = b, xi = c.
# Nothing here is taken from ChatGPT's code or from other checks' code.
using Nemo

const QR, (k, X, D, T, s, b, c) = polynomial_ring(QQ, ["k", "X", "D", "T", "s", "b", "c"])
const VK, VX, VD, VT, VS, VB, VC = 1, 2, 3, 4, 5, 6, 7

# ---------- moment matrix: m_j(f) = <Jf, t^j> = sum_i f_i i! j!/(i+j+2)!  (prop:bb-plane(c)) ----------
const Mmom = [QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 2))) for j in 1:6, i in 1:6]
const MS = matrix_space(QQ, 6, 6)
const Minv = inv(MS(Mmom))          # f = Minv * m
# m_0(f) = <Jf,1> = sum f_i/((i+1)(i+2));  f_1 = linear coefficient;  Jf(1) = sum f_i/(i+1)
const w_m0 = [sum(QQ(1, (i + 1) * (i + 2)) * Minv[i, j] for i in 1:6) for j in 1:6]
const w_f1 = [Minv[1, j] for j in 1:6]
const w_J1 = [sum(QQ(1, i + 1) * Minv[i, j] for i in 1:6) for j in 1:6]
const theta = [QQ(54), QQ(-675), QQ(3300), QQ(-7425), QQ(7722), QQ(-3003)]
@assert w_m0 == theta "eq. bb-theta"

# ---------- IIbeta moments (sec7_iib.tex) ----------
function moments_raw()
    ph = 6k^2 - 15k + 10
    psi(j) = divexact(k^(j - 1) - k^2 * ph, k - 1)
    al = [X^(j - 1) for j in 1:6]
    be = Vector{typeof(k)}(undef, 6); be[1] = zero(QR)
    for j in 1:5
        be[j+1] = X * be[j] + psi(j)
    end
    Lam(v) = 4v[6] - (9 + 6k) * v[5] + (5 + 15k) * v[4] - 10k * v[3]
    [al[j] * Lam(be) - be[j] * Lam(al) for j in 1:6]
end

function make_primitive(v)
    g = reduce(gcd, v)
    w = [divexact(x, g) for x in v]
    # rational content: make integer coefficients with gcd 1
    den = reduce(lcm, [denominator(cf) for x in w for cf in coefficients(x)])
    w = [x * den for x in w]
    num = reduce(gcd, [numerator(cf) for x in w for cf in coefficients(x)])
    [x * QQ(1, num) for x in w], g
end

const NU, NUcontent = make_primitive(moments_raw())
const Delta = k * (6X^2 - 15X + 10) - 4X^3 + 9X^2 - 5X

# ---------- rows (eq. bb-rows, bb-row1); m_j = c^j n_j ----------
nu0() = sum(theta[j] * c^j * NU[j] for j in 1:6)
function row(j, n0 = nu0())
    nn(i) = i == 0 ? n0 : NU[i]
    if j >= 2
        return j * (j - 1) * D * T * nn(j - 2) + j * (D * s - (j + 1) * (D + T)) * nn(j - 1) +
               ((j + 1) * (j + 2 - s) - b) * nn(j)
    else
        f1 = sum(w_f1[i] * c^i * NU[i] for i in 1:6)
        J1 = sum(w_J1[i] * c^i * NU[i] for i in 1:6)
        return D * (c * T * J1 + (s - 2) * n0 + (1 - c * T) * f1 * QQ(1, 56)) - 2T * n0 - (2 * (s - 3) + b) * NU[1]
    end
end
const ROWS = [row(j) for j in 1:6]

# coefficient of a variable that enters linearly
function lincoef(p, v)
    @assert degree(p, v) <= 1
    coeff(p, [v], [1])
end
const0(p, vs) = evaluate(p, vs, [zero(QR) for _ in vs])

# rows 3..6 are linear in (T, s, b, 1); E = det, then made primitive in D
function cubic_and_cofactors()
    rowsTsb(j) = (lincoef(ROWS[j], VT), lincoef(ROWS[j], VS), lincoef(ROWS[j], VB), const0(ROWS[j], [VT, VS, VB]))
    M4 = matrix(QR, 4, 4, vcat([collect(rowsTsb(j)) for j in 3:6]...))
    Eraw = det(M4)
    M3 = [collect(rowsTsb(j)) for j in 4:6]
    A3 = matrix(QR, 3, 3, vcat([r[1:3] for r in M3]...))
    rhs = [-r[4] for r in M3]
    ups = det(A3)
    cof = typeof(k)[]
    for col in 1:3
        Bm = deepcopy(A3)
        for r in 1:3
            Bm[r, col] = rhs[r]
        end
        push!(cof, det(Bm))
    end
    # contents
    Ecoef = [coeff(Eraw, [VD], [i]) for i in 0:3]
    gE = reduce(gcd, Ecoef)
    E = divexact(Eraw, gE)
    gU = gcd(gcd(cof[1], cof[2]), gcd(cof[3], ups))
    (E = E, Eraw = Eraw, gE = gE, u = divexact(ups, gU), tn = divexact(cof[1], gU), sn = divexact(cof[2], gU),
     bn = divexact(cof[3], gU), gU = gU, upsraw = ups)
end
const CC = cubic_and_cofactors()
const E3 = coeff(CC.E, [VD], [3])
const N6 = NU[6]

# scale polynomials: rows 2 and 1 times u, with T = tn/u, s = sn/u, b = bn/u
function scale_polys()
    out = typeof(k)[]
    for j in (2, 1)
        r = ROWS[j]
        p = lincoef(r, VT) * CC.tn + lincoef(r, VS) * CC.sn + lincoef(r, VB) * CC.bn + const0(r, [VT, VS, VB]) * CC.u
        # (row is linear in T, s, b with no products among them; check)
        @assert degree(r, VT) <= 1 && degree(r, VS) <= 1 && degree(r, VB) <= 1
        push!(out, p)
    end
    out
end
const P6raw, P7raw = scale_polys()

# ---------- generic evaluation over any ring ----------
struct Prep
    terms::Vector{Tuple{QQFieldElem,Vector{Int}}}
end
Prep(p::QQMPolyRingElem) = Prep([(cf, ex) for (cf, ex) in zip(coefficients(p), exponent_vectors(p))])
function ev(P::Prep, vals, cmap)
    # vals: values of the 7 variables in one ring; cmap: QQ -> that ring
    maxe = zeros(Int, 7)
    for (_, ex) in P.terms, i in 1:7
        maxe[i] = max(maxe[i], ex[i])
    end
    o = one(vals[1])
    pw = Vector{Vector{typeof(o)}}(undef, 7)
    for i in 1:7
        v = Vector{typeof(o)}(undef, maxe[i] + 1)
        v[1] = o
        for e in 1:maxe[i]
            v[e+1] = v[e] * vals[i]
        end
        pw[i] = v
    end
    acc = zero(o)
    for (cf, ex) in P.terms
        t = cmap(cf)
        for i in 1:7
            ex[i] > 0 && (t = t * pw[i][ex[i]+1])
        end
        acc += t
    end
    acc
end
