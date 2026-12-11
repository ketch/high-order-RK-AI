# Check A of round 5 (order 14, 24 stages, I-alpha source). Own derivation of the I-alpha source
# from the definitions in cgpt/order14-24/bb/README.md ("Moments of the scalar identity", "I-alpha")
# and README.md Sections 1, 3, 9. No code from cgpt/ is used.
using Nemo

const QQR, (Dv, Tv) = polynomial_ring(QQ, [:D, :T])
const FF = fraction_field(QQR)
fD = FF(Dv); fT = FF(Tv)

# ---------- pairing and polynomial operations (coefficient vectors, index k+1 <-> t^k) ----------
Bmon(a, b) = QQ(factorial(big(a)) * factorial(big(b)), factorial(big(a + b + 1)))   # int_0^1 t^a (1-t)^b dt
const BTAB = [Bmon(a, b) for a in 0:14, b in 0:14]
function pair(p::Vector, q::Vector)   # B(p,q) = int_0^1 p(t) q(1-t) dt
    s = zero(p[1])
    for a in 0:length(p)-1, b in 0:length(q)-1
        (iszero(p[a+1]) || iszero(q[b+1])) && continue
        s += p[a+1] * q[b+1] * BTAB[a+1, b+1]
    end
    s
end
padto(p, n, z) = [p; fill(z, max(0, n - length(p)))]
deriv(p) = [k * p[k+1] for k in 1:length(p)-1]
tmul(p) = [zero(p[1]); p]
Jint(p) = [zero(p[1]); [p[k+1] * QQ(1, k + 1) for k in 0:length(p)-1]]
vadd(p, q) = (n = max(length(p), length(q)); z = zero(isempty(p) ? q[1] : p[1]);
              padto(p, n, z) .+ padto(q, n, z))
scal(a, p) = [a * x for x in p]

# kernel polynomial K in span{t,...,t^7}: B(K,t^j)=0 for j=1..6, coefficient of t equal to 1
function kernelK()
    # unknowns k1..k7 ; equations: k1 = 1, sum_a k_a B(a,j) = 0
    M = zero_matrix(QQ, 7, 7); rhs = zero_matrix(QQ, 7, 1)
    M[1, 1] = 1; rhs[1, 1] = 1
    for j in 1:6, a in 1:7
        M[j+1, a] = Bmon(a, j)
    end
    k = solve(M, rhs; side = :right)
    [QQ(0); [k[a, 1] for a in 1:7]]
end
const Kpoly = kernelK()
const Kprime = deriv(Kpoly)                     # degrees 0..6
const kappa = pair(Kpoly, [QQ(1)])              # B(K,1)

# six-moment matrix  m_j = B(J f, t^j) = sum_i f_i i! j!/(i+j+2)!,  i,j = 1..6
const Mmom = matrix(QQ, [QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 2))) for i in 1:6, j in 1:6])
const Minv = inv(Mmom)

# ---------- I-alpha local system (bb/README.md, "Moments of the scalar identity" and "I-alpha") ----------
# row_j : j(j-1) D T n_{j-2} + j [D s - (j+1)(D+T)] n_{j-1} + [(j+1)(j+2-s) - beta] n_j = 0
function ialpha_source()
    n = Dict{Int,typeof(fD)}()
    for j in 3:6; n[j] = FF(j * (j - 1)); end
    # rows 5,6 linear in (s, beta): coeff_s = j D n_{j-1} - (j+1) n_j ; coeff_beta = -n_j ;
    # const = j(j-1) D T n_{j-2} - j(j+1)(D+T) n_{j-1} + (j+1)(j+2) n_j
    cs(j) = j * fD * n[j-1] - (j + 1) * n[j]
    cb(j) = -n[j]
    cc(j) = j * (j - 1) * fD * fT * n[j-2] - j * (j + 1) * (fD + fT) * n[j-1] + (j + 1) * (j + 2) * n[j]
    det2 = cs(5) * cb(6) - cs(6) * cb(5)
    s = (-cc(5) * cb(6) + cc(6) * cb(5)) // det2
    beta = (-cs(5) * cc(6) + cs(6) * cc(5)) // det2
    row(j, lo, mid, hi) = j * (j - 1) * fD * fT * lo + j * (fD * s - (j + 1) * (fD + fT)) * mid + ((j + 1) * (j + 2 - s) - beta) * hi
    @assert iszero(row(5, n[3], n[4], n[5])) && iszero(row(6, n[4], n[5], n[6]))
    for j in (4, 3, 2)     # solve row j for n_{j-2}
        n[j-2] = -row(j, FF(0), n[j-1], n[j]) // (j * (j - 1) * fD * fT)
        @assert iszero(row(j, n[j-2], n[j-1], n[j]))
    end
    return s, beta, n
end

# Scale polynomials in c (coefficients in FF): P = theta-reconstruction, Q = j=1 row.
function scale_polys(s, beta, n)
    Rc, c = polynomial_ring(FF, :c)
    m = [c^j * n[j] for j in 1:6]                         # physical moments
    f = [sum(Minv[i, j] * m[j] for j in 1:6) for i in 1:6]  # f_i, coefficient of t^i
    theta = n[0]
    P = sum(f[i] * QQ(1, (i + 1) * (i + 2)) for i in 1:6) - theta
    Jf1 = sum(f[i] * QQ(1, i + 1) for i in 1:6)
    Q = fD * (c * fT * Jf1 + (s - 2) * theta + (1 - c * fT) * kappa * f[1]) - 2 * fT * theta - (2 * (s - 3) + beta) * n[1]
    return Rc, c, P, Q
end

# clear denominators of a polynomial over FF -> polynomial over Z[D,T] (as QQR coefficients), primitive
function clear_poly(P)
    den = one(QQR)
    for k in 0:degree(P)
        den = lcm(den, denominator(coeff(P, k)))
    end
    co = [numerator(coeff(P, k) * FF(den)) for k in 0:degree(P)]
    co
end
