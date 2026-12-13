# Checker B, round 7: dual numbers a + b eps (eps^2 = 0) over any Nemo ring (generic element type).
# Used for exact first derivatives (Jacobians) of the source system and the trace at a point given in a
# residue algebra. inv(a + b eps) = 1/a - b/a^2 eps requires a to be a unit (inv(a) throws otherwise).
using Nemo

struct DualRing{P}
    base::P
end
struct Dual{E,P}
    a::E
    b::E
    par::DualRing{P}
end
Base.parent(x::Dual) = x.par
(R::DualRing)(x::Union{Integer,ZZRingElem}) = Dual(R.base(x), zero(R.base), R)
(R::DualRing)(x::Dual) = x
dual(R::DualRing, a, b) = Dual(R.base(a), R.base(b), R)
Base.zero(R::DualRing) = R(0)
Base.one(R::DualRing) = R(1)
Base.zero(x::Dual) = zero(x.par)
Base.one(x::Dual) = one(x.par)
Base.copy(x::Dual) = x
Base.:+(x::Dual, y::Dual) = Dual(x.a + y.a, x.b + y.b, x.par)
Base.:-(x::Dual, y::Dual) = Dual(x.a - y.a, x.b - y.b, x.par)
Base.:-(x::Dual) = Dual(-x.a, -x.b, x.par)
Base.:*(x::Dual, y::Dual) = Dual(x.a * y.a, x.a * y.b + x.b * y.a, x.par)
for op in (:+, :-, :*)
    @eval Base.$op(x::Dual, n::Union{Integer,ZZRingElem}) = $op(x, x.par(n))
    @eval Base.$op(n::Union{Integer,ZZRingElem}, x::Dual) = $op(x.par(n), x)
end
function Base.inv(x::Dual)
    ia = inv(x.a)
    Dual(ia, -x.b * ia * ia, x.par)
end
Base.iszero(x::Dual) = iszero(x.a) && iszero(x.b)
Base.:(==)(x::Dual, y::Dual) = x.a == y.a && x.b == y.b
Base.:^(x::Dual, n::Integer) = n == 0 ? one(x) : (n < 0 ? inv(Base.power_by_squaring(x, -n)) : Base.power_by_squaring(x, n))
