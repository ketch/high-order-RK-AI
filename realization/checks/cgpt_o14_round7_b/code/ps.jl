# Checker B, round 7: truncated Laurent series in one variable c over a Nemo ring A (a residue algebra
# F_p[w]/h that is a product of fields, or a number field), with explicit precision tracking.
#   x = c^v * (x_0 + x_1 c + ... + x_{m-1} c^{m-1}) + O(c^{v+m})        (relative precision m)
# Leading exact zeros are stripped. An element with m = 0 is "zero to absolute precision v".
# Exact zero: v = EXACT, m = 0. Constants get relative precision R.prec.
# inv requires the leading coefficient x_0 to be a unit of A; a nonzero nonunit (zero on some factors of
# A only) raises an error ("mixed valuation"), so every reported valuation holds on every factor of A.
using Nemo

const EXACT = 1 << 40

mutable struct PSRing{P}
    base::P
    prec::Int
end
struct PS{E,P}
    v::Int
    c::Vector{E}
    par::PSRing{P}
end
Base.parent(x::PS) = x.par
absprec(x::PS) = x.v >= EXACT ? EXACT : x.v + length(x.c)

function psnorm(v::Int, c::Vector{E}, R::PSRing) where {E}
    i = 1
    while i <= length(c) && iszero(c[i])
        i += 1
    end
    if i > length(c)
        return PS(v >= EXACT ? EXACT : v + length(c), E[], R)
    end
    PS(v + i - 1, c[i:end], R)
end
function (R::PSRing)(x::Union{Integer,ZZRingElem})
    a = R.base(x)
    iszero(a) && return PS(EXACT, typeof(a)[], R)
    c = [zero(R.base) for _ in 1:R.prec]
    c[1] = a
    PS(0, c, R)
end
function psconst(R::PSRing, a)
    a = R.base(a)
    iszero(a) && return PS(EXACT, typeof(a)[], R)
    c = [zero(R.base) for _ in 1:R.prec]
    c[1] = a
    PS(0, c, R)
end
(R::PSRing)(x::PS) = x
psgen(R::PSRing) = PS(1, [i == 1 ? one(R.base) : zero(R.base) for i in 1:R.prec], R)
# series from a coefficient list (index 1 = c^0), relative precision = length
psfrom(R::PSRing, cs::Vector) = psnorm(0, [R.base(a) for a in cs], R)
Base.zero(R::PSRing) = R(0)
Base.one(R::PSRing) = R(1)
Base.zero(x::PS) = zero(x.par)
Base.one(x::PS) = one(x.par)
Base.copy(x::PS) = x
coef(x::PS, i::Int) = (i < x.v ? zero(x.par.base) : (i - x.v + 1 <= length(x.c) ? x.c[i-x.v+1] : error("coefficient beyond precision")))

function Base.:+(x::PS, y::PS)
    x.v >= EXACT && return y
    y.v >= EXACT && return x
    A = min(absprec(x), absprec(y))
    V = min(x.v, y.v)
    V >= A && return PS(A, eltype(x.c)[], x.par)
    c = [zero(x.par.base) for _ in V:A-1]
    for i in V:A-1
        if x.v <= i < x.v + length(x.c)
            c[i-V+1] += x.c[i-x.v+1]
        end
        if y.v <= i < y.v + length(y.c)
            c[i-V+1] += y.c[i-y.v+1]
        end
    end
    psnorm(V, c, x.par)
end
Base.:-(x::PS) = PS(x.v, [-a for a in x.c], x.par)
Base.:-(x::PS, y::PS) = x + (-y)
function Base.:*(x::PS, y::PS)
    (x.v >= EXACT || y.v >= EXACT) && return PS(EXACT, eltype(x.c)[], x.par)
    V = x.v + y.v
    m = min(length(x.c), length(y.c))
    m == 0 && return PS(V, eltype(x.c)[], x.par)
    c = [zero(x.par.base) for _ in 1:m]
    for i in 1:m, j in 1:(m-i+1)
        c[i+j-1] += x.c[i] * y.c[j]
    end
    psnorm(V, c, x.par)
end
for op in (:+, :-, :*)
    @eval Base.$op(x::PS, n::Union{Integer,ZZRingElem}) = $op(x, x.par(n))
    @eval Base.$op(n::Union{Integer,ZZRingElem}, x::PS) = $op(x.par(n), x)
end
function Base.inv(x::PS)
    isempty(x.c) && error("inverting a series that is zero to its precision")
    a0 = x.c[1]
    is_unit(a0) || error("mixed valuation: leading coefficient is a nonzero nonunit")
    ia = inv(a0)
    m = length(x.c)
    b = [zero(x.par.base) for _ in 1:m]
    b[1] = ia
    for i in 2:m
        t = zero(x.par.base)
        for j in 2:i
            t += x.c[j] * b[i-j+1]
        end
        b[i] = -ia * t
    end
    PS(-x.v, b, x.par)
end
Base.iszero(x::PS) = isempty(x.c)
Base.:^(x::PS, n::Integer) = n == 0 ? one(x) : (n < 0 ? inv(Base.power_by_squaring(x, -n)) : Base.power_by_squaring(x, n))
shiftc(x::PS, m::Int) = x.v >= EXACT ? x : PS(x.v + m, x.c, x.par)
# truncate to absolute precision A
function trunc_abs(x::PS, A::Int)
    x.v >= EXACT && return x
    x.v >= A && return PS(A, eltype(x.c)[], x.par)
    PS(x.v, x.c[1:min(length(x.c), A - x.v)], x.par)
end
# leading coefficient status: :unit, :mixed, or :unknown (zero to precision)
function lead_status(x::PS)
    isempty(x.c) && return :unknown
    is_unit(x.c[1]) ? :unit : :mixed
end
