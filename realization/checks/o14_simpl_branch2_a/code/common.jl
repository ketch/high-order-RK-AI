# Common definitions for check A of the shortened branch-2 argument (order 14, 24 stages).
# Own code; definitions from cgpt/order14-24/interior/README.md ("Branch 2") and
# interior/end_checks/README.md ("One univariate opposite-prefix test"), data from remaining.json
# (exported to plain coefficient lists by export_regular.py).
#
# Notation: chart variables k (= a), x (= b).  C(k,x): regular curve.  v = (v_1..v_5): shape (normalized
# quintic sum v_i t^i).  Q_2(v) = [v, tv, t^2 v, Jv, tJv, J^2 v] (7 x 6, coefficient rows t^1..t^7).
# M_j = (-1)^(j-1) det(Q_2 with row j deleted), j = 1..7; m_i = M_{i+1}.  K = (1,-27,225,-825,1485,-1287,429).
# Phi(c) = sum_{i=0}^6 K_{i+1} m_i c^i.  Dbin = Res_{5,5}(dF/dc, dF/dd) for the binary sextic F(c,d)
# (a nonzero constant times the binary discriminant; verified in controls).

using Nemo

const KEND = [1, -27, 225, -825, 1485, -1287, 429]

"Read the exported chart: Dict name => Vector of (i, j, Rational{BigInt})."
function read_chart(fn)
    polys = Dict{String,Vector{Tuple{Int,Int,Rational{BigInt}}}}()
    cur = ""
    for line in eachline(fn)
        if startswith(line, "#")
            cur = split(line)[2]
            polys[cur] = Tuple{Int,Int,Rational{BigInt}}[]
        else
            s = split(line)
            push!(polys[cur], (parse(Int, s[1]), parse(Int, s[2]), parse(BigInt, s[3]) // parse(BigInt, s[4])))
        end
    end
    return polys
end

"Reduce a rational coefficient list mod p into a dense Int matrix M[i+1, j+1] (k^i x^j); fail if p | denominator."
function dense_modp(terms, p)
    dk = maximum(t[1] for t in terms); dx = maximum(t[2] for t in terms)
    M = zeros(Int, dk + 1, dx + 1)
    for (i, j, c) in terms
        d = mod(denominator(c), p)
        @assert d != 0 "denominator divisible by p"
        M[i+1, j+1] = mod(Int(mod(numerator(c), p)) * invmod(Int(d), p), p)
    end
    return M
end

"Bivariate polynomial over a ring/field (Nemo) from a rational coefficient list, as a polynomial in x over R
with k replaced by kval (an element of the field F)."
function specialize_k(terms, F, kval, Rx)
    dx = maximum(t[2] for t in terms)
    p = Int(characteristic(F))
    coeffs = [zero(F) for _ in 0:dx]
    # Horner in k per x-power
    dk = maximum(t[1] for t in terms)
    M = dense_modp(terms, p)
    for j in 0:dx
        acc = zero(F)
        for i in dk:-1:0
            acc = acc * kval + F(M[i+1, j+1])
        end
        coeffs[j+1] = acc
    end
    return Rx(coeffs)
end

"Symbolic signed maximal minors m_0..m_6 of Q_2(v) over QQ[v1..v5]."
function symbolic_minors()
    S, vs = polynomial_ring(QQ, ["v1", "v2", "v3", "v4", "v5"])
    Q = zero_matrix(S, 7, 6)
    for i in 1:5
        Q[i, 1] = vs[i]                                # v: t^i
        Q[i+1, 2] = vs[i]                              # t v
        Q[i+2, 3] = vs[i]                              # t^2 v
        Q[i+1, 4] = vs[i] * QQ(1, i + 1)               # J v
        Q[i+2, 5] = vs[i] * QQ(1, i + 1)               # t J v
        Q[i+2, 6] = vs[i] * QQ(1, (i + 1) * (i + 2))   # J^2 v
    end
    M = Vector{typeof(vs[1])}(undef, 7)
    for j in 1:7
        rows = [r for r in 1:7 if r != j]
        M[j] = (-1)^(j - 1) * det(Q[rows, :])
    end
    # left-kernel identity: sum_j M_j Q[j, col] = 0 for every column
    for col in 1:6
        @assert sum(M[j] * Q[j, col] for j in 1:7) == 0
    end
    return S, vs, Q, M   # M[i+1] = m_i
end

"Symbolic Dbin(a_0..a_6) = Res_{5,5}(F_c, F_d) over ZZ[a0..a6], with F = sum a_i c^i d^(6-i)."
function symbolic_dbin()
    A, as = polynomial_ring(ZZ, ["a$i" for i in 0:6])
    b = [(l + 1) * as[l+2] for l in 0:5]       # F_c coefficient of c^l d^(5-l)
    e = [(6 - l) * as[l+1] for l in 0:5]       # F_d coefficient of c^l d^(5-l)
    Syl = zero_matrix(A, 10, 10)
    for r in 0:4
        for l in 0:5
            Syl[r+1, r+l+1] = b[6-l]           # descending powers
            Syl[r+6, r+l+1] = e[6-l]
        end
    end
    return A, as, det(Syl)
end

# ---------------- Int arithmetic mod p (fast kernel) ----------------

@inline mulm(a::Int, b::Int, p::Int) = (a * b) % p

"Determinant mod p of an n x n Int matrix (destroys M)."
function detmod!(M::Matrix{Int}, n::Int, p::Int)
    d = 1
    for c in 1:n
        piv = 0
        for r in c:n
            if M[r, c] != 0
                piv = r; break
            end
        end
        piv == 0 && return 0
        if piv != c
            for cc in c:n
                M[c, cc], M[piv, cc] = M[piv, cc], M[c, cc]
            end
            d = p - d
        end
        d = mulm(d, M[c, c], p)
        inv = invmod(M[c, c], p)
        for r in c+1:n
            M[r, c] == 0 && continue
            f = mulm(M[r, c], inv, p)
            for cc in c+1:n
                M[r, cc] = mod(M[r, cc] - mulm(f, M[c, cc], p), p)
            end
        end
    end
    return d % p
end

"Precomputed constants for the Int kernel."
struct KernelConsts
    p::Int
    inv1::Vector{Int}    # inv(i+1)
    inv2::Vector{Int}    # inv((i+1)(i+2))
    K::Vector{Int}
end
KernelConsts(p) = KernelConsts(p, [invmod(i + 1, p) for i in 1:5], [invmod((i + 1) * (i + 2), p) for i in 1:5],
                               [mod(k, p) for k in KEND])

"Signed minors m_0..m_6 (mod p) of Q_2(v) for v in F_p^5 (Int kernel)."
function minors_int!(m::Vector{Int}, v::Vector{Int}, kc::KernelConsts, Q::Matrix{Int}, W::Matrix{Int})
    p = kc.p
    fill!(Q, 0)
    for i in 1:5
        Q[i, 1] = v[i]; Q[i+1, 2] = v[i]; Q[i+2, 3] = v[i]
        Q[i+1, 4] = mulm(v[i], kc.inv1[i], p); Q[i+2, 5] = Q[i+1, 4]
        Q[i+2, 6] = mulm(v[i], kc.inv2[i], p)
    end
    for j in 1:7
        r2 = 0
        for r in 1:7
            r == j && continue
            r2 += 1
            for c in 1:6
                W[r2, c] = Q[r, c]
            end
        end
        d = detmod!(W, 6, p)
        m[j] = isodd(j - 1) ? mod(-d, p) : d
    end
    return m
end

"Dbin (mod p) from the sextic coefficients a_0..a_6 (Int kernel, Sylvester 10 x 10)."
function dbin_int(a::Vector{Int}, p::Int, S::Matrix{Int})
    # b_l = (l+1) a_{l+1} (F_c), e_l = (6-l) a_l (F_d), columns in descending powers 5..0
    fill!(S, 0)
    for r in 0:4
        for l in 0:5
            deg = 5 - l   # column r+l+1 holds the coefficient of c^(5-l) (descending)
            S[r+1, r+l+1] = mulm(deg + 1, a[deg+2], p)      # b_deg = (deg+1) a_{deg+1}
            S[r+6, r+l+1] = mulm(6 - deg, a[deg+1], p)      # e_deg = (6-deg) a_deg
        end
    end
    return detmod!(S, 10, p)
end

"Moments i! j! / (i+j+2)! (rational) used in S'_j = B(Jf, t'^j) = sum_i f_i i! j!/(i+j+2)!."
mom(i, j) = factorial(big(i)) * factorial(big(j)) // factorial(big(i + j + 2))
