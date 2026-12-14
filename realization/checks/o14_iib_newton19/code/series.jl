# Truncated Laurent series in one local parameter with exact coefficients and absolute precision tracking.
# A series x = sum_{i >= val} c_i v^i is known modulo v^prec.  All arithmetic is exact over the coefficient field;
# a valuation is reported only when the leading coefficient is a known nonzero coefficient (index < prec).
mutable struct LS{F}
    val::Int                 # exponent of coeffs[1]
    c::Vector{F}             # coefficients of v^val, v^(val+1), ...  (c[1] may be zero only if all are zero)
    prec::Int                # absolute precision
    zr::F                    # the zero of the coefficient field
end
const TRUNC = Ref(60)        # never store coefficients of exponent >= TRUNC (prec capped accordingly)

function normalize!(x::LS{F}) where {F}
    # drop coefficients at or beyond prec and beyond TRUNC; strip leading zeros
    cap = min(x.prec, TRUNC[])
    x.prec = cap
    n = cap - x.val
    if n <= 0
        x.c = F[]; x.val = cap; return x
    end
    length(x.c) > n && (x.c = x.c[1:n])
    i = findfirst(!iszero, x.c)
    if i === nothing
        x.val = cap; x.c = F[]
    else
        x.val += i - 1; x.c = x.c[i:end]
    end
    x
end
LS(val::Int, c::Vector{F}, prec::Int, zr::F) where {F} = normalize!(LS{F}(val, copy(c), prec, zr))
exactLS(K, c::Vector, val::Int = 0) = LS(val, [K(x) for x in c], typemax(Int) ÷ 4, zero(K))
constLS(K, a) = exactLS(K, [a])
zeroLS(K) = LS(0, [zero(K)], typemax(Int) ÷ 4, zero(K))
monoLS(K, e::Int, a = one(K)) = LS(e, [K(a)], typemax(Int) ÷ 4, zero(K))
iszeroLS(x::LS) = isempty(x.c)                  # zero modulo v^prec
valLS(x::LS) = isempty(x.c) ? nothing : x.val     # exact valuation, or nothing if unknown
coefLS(x::LS{F}, e::Int) where {F} = (e < x.val ? x.zr : (e - x.val + 1 <= length(x.c) ? x.c[e-x.val+1] : (e < x.prec ? x.zr : error("coefficient beyond precision"))))

function Base.:+(x::LS{F}, y::LS{F}) where {F}
    p = min(x.prec, y.prec)
    isempty(x.c) && return LS(y.val, y.c, p, x.zr)
    isempty(y.c) && return LS(x.val, x.c, p, x.zr)
    v = min(x.val, y.val)
    top = min(p, max(x.val + length(x.c), y.val + length(y.c)))
    n = max(top - v, 0)
    z = fill(x.zr, n)
    for (i, a) in enumerate(x.c)
        j = x.val + i - 1 - v + 1
        j <= n && (z[j] += a)
    end
    for (i, a) in enumerate(y.c)
        j = y.val + i - 1 - v + 1
        j <= n && (z[j] += a)
    end
    LS(v, z, p, x.zr)
end
Base.:-(x::LS{F}) where {F} = LS{F}(x.val, [-a for a in x.c], x.prec, x.zr)
Base.:-(x::LS{F}, y::LS{F}) where {F} = x + (-y)
function Base.:*(x::LS{F}, y::LS{F}) where {F}
    if isempty(x.c) || isempty(y.c)
        lx = isempty(x.c) ? x.prec : x.val
        ly = isempty(y.c) ? y.prec : y.val
        return LS{F}(lx + ly, F[], lx + ly, x.zr)
    end
    v = x.val + y.val
    p = min(x.prec + y.val, y.prec + x.val)
    n = min(length(x.c) + length(y.c) - 1, max(min(p, TRUNC[]) - v, 0))
    z = fill(x.zr, n)
    for i in 1:length(x.c)
        a = x.c[i]
        iszero(a) && continue
        for j in 1:min(length(y.c), n - i + 1)
            z[i+j-1] += a * y.c[j]
        end
    end
    LS(v, z, p, x.zr)
end
Base.:*(a, x::LS{F}) where {F} = LS(x.val, [a * t for t in x.c], x.prec, x.zr)
function Base.inv(x::LS{F}) where {F}
    @assert !isempty(x.c) "inverse of a series with unknown leading term"
    r = x.prec - x.val                  # relative precision
    v = -x.val
    n = min(r, max(TRUNC[] - v, 1))
    a0i = inv(x.c[1])
    z = Vector{F}(undef, n)
    z[1] = a0i
    for i in 2:n
        acc = zero(a0i)
        for j in 2:min(i, length(x.c))
            acc += x.c[j] * z[i-j+1]
        end
        z[i] = -acc * a0i
    end
    LS(v, z, v + r, x.zr)
end
Base.:/(x::LS{F}, y::LS{F}) where {F} = x * inv(y)
Base.:^(x::LS{F}, e::Int) where {F} = e == 0 ? LS(0, [one(x.zr)], typemax(Int) ÷ 4, x.zr) : (e == 1 ? x : x * x^(e - 1))
shiftLS(x::LS{F}, e::Int) where {F} = LS{F}(x.val + e, x.c, x.prec + e, x.zr)

# determinant by elimination with pivots of least valuation
function detLS(M::Matrix{LS{F}}) where {F}
    n = size(M, 1)
    A = copy(M)
    K1 = nothing
    d = nothing
    sign = 1
    for j in 1:n
        best = 0; bv = typemax(Int)
        for i in j:n
            if !iszeroLS(A[i, j]) && A[i, j].val < bv
                bv = A[i, j].val; best = i
            end
        end
        @assert best > 0 "no pivot with known leading term"
        if best != j
            A[[j, best], :] = A[[best, j], :]; sign = -sign
        end
        piv = A[j, j]
        d = d === nothing ? piv : d * piv
        pinv = inv(piv)
        for i in j+1:n
            f = A[i, j] * pinv
            for l in j+1:n
                A[i, l] = A[i, l] - f * A[j, l]
            end
        end
    end
    sign == 1 ? d : -d
end

# solve the n x n system M x = r (Cramer-free elimination); returns vector of series
function solveLS(M::Matrix{LS{F}}, r::Vector{LS{F}}) where {F}
    n = size(M, 1)
    A = hcat(copy(M), reshape(copy(r), n, 1))
    for j in 1:n
        best = 0; bv = typemax(Int)
        for i in j:n
            if !iszeroLS(A[i, j]) && A[i, j].val < bv
                bv = A[i, j].val; best = i
            end
        end
        @assert best > 0 "singular or insufficient precision"
        best != j && (A[[j, best], :] = A[[best, j], :])
        pinv = inv(A[j, j])
        for l in j:n+1
            A[j, l] = A[j, l] * pinv
        end
        for i in 1:n
            i == j && continue
            f = A[i, j]
            for l in j:n+1
                A[i, l] = A[i, l] - f * A[j, l]
            end
        end
    end
    [A[i, n+1] for i in 1:n]
end
