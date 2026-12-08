# dd.jl : double-double numbers (about 31 digits) for the generic functions of this folder (base.jl, ForwardDiff).  Needs a processor with fused multiply-add.
struct DD <: AbstractFloat; h::Float64; l::Float64; end
@inline q2s(a,b) = (s = a+b; DD(s,b-(s-a)))
@inline function s2(a::Float64,b::Float64); s = a+b; v = s-a; s,(a-(s-v))+(b-v); end
@inline p2(a::Float64,b::Float64) = (p = a*b; (p,fma(a,b,-p)))
DD(x::DD) = x; DD(x::Float64) = DD(x,0.); DD(x::Union{Int,Int32,Bool}) = (h = Float64(x); DD(h,Float64(x-Int(h)))); DD(x::BigFloat) = (h = Float64(x); DD(h,Float64(x-h))); DD(x::Rational) = DD(numerator(x))/DD(denominator(x)); DD(x::Irrational) = DD(BigFloat(x))
DD(x::Float32) = DD(Float64(x)); DD(x::BigInt) = DD(BigFloat(x))
Base.Float64(x::DD) = x.h; Base.BigFloat(x::DD) = BigFloat(x.h)+BigFloat(x.l); Base.Float32(x::DD) = Float32(x.h)
Base.promote_rule(::Type{DD},::Type{Float64}) = DD; Base.promote_rule(::Type{DD},::Type{<:Integer}) = DD; Base.promote_rule(::Type{BigFloat},::Type{DD}) = BigFloat; Base.promote_rule(::Type{DD},::Type{<:Rational}) = DD; Base.promote_rule(::Type{DD},::Type{<:AbstractIrrational}) = DD
Base.zero(::Type{DD}) = DD(0.,0.); Base.one(::Type{DD}) = DD(1.,0.); Base.zero(::DD) = DD(0.,0.); Base.one(::DD) = DD(1.,0.); Base.eps(::Type{DD}) = DD(4.93e-32,0.); Base.eps(x::DD) = DD(abs(x.h)*4.93e-32,0.)
Base.floatmin(::Type{DD}) = DD(1e-270,0.); Base.floatmax(::Type{DD}) = DD(1e300,0.); Base.precision(::Type{DD}) = 106; Base.typemax(::Type{DD}) = DD(Inf,0.); Base.typemin(::Type{DD}) = DD(-Inf,0.)
@inline Base.:-(a::DD) = DD(-a.h,-a.l)
@inline function Base.:+(a::DD,b::DD); s,e = s2(a.h,b.h); t,f = s2(a.l,b.l); x = q2s(s,e+t); q2s(x.h,x.l+f); end
@inline Base.:-(a::DD,b::DD) = a+(-b)
@inline function Base.:*(a::DD,b::DD); p,e = p2(a.h,b.h); q2s(p,e+(a.h*b.l+a.l*b.h)); end
@inline function Base.:/(a::DD,b::DD); q1 = a.h/b.h; r = a-b*DD(q1,0.); q = r.h/b.h; r = r-b*DD(q,0.); q3 = r.h/b.h; x = q2s(q1,q); x+DD(q3,0.); end
function Base.sqrt(a::DD); a.h==0 && return zero(DD); a.h<0 && throw(DomainError(a.h,"sqrt")); x = 1/sqrt(a.h); y = a.h*x; d = a-DD(y,0.)*DD(y,0.); DD(y,0.)+DD(d.h*x/2,0.); end
Base.:(==)(a::DD,b::DD) = a.h==b.h && a.l==b.l; Base.isless(a::DD,b::DD) = a.h<b.h || (a.h==b.h && a.l<b.l); Base.:<(a::DD,b::DD) = a.h<b.h || (a.h==b.h && a.l<b.l); Base.:<=(a::DD,b::DD) = a.h<b.h || (a.h==b.h && a.l<=b.l)
Base.abs(a::DD) = a.h<0 ? -a : a; Base.signbit(a::DD) = signbit(a.h); Base.isfinite(a::DD) = isfinite(a.h); Base.isnan(a::DD) = isnan(a.h); Base.isinf(a::DD) = isinf(a.h); Base.inv(a::DD) = one(DD)/a; Base.abs2(a::DD) = a*a; Base.hash(a::DD,u::UInt) = hash(a.h,hash(a.l,u))
Base.show(io::IO,a::DD) = print(io,a.h); Base.string(a::DD) = string(setprecision(()->BigFloat(a),BigFloat,120))
Base.sin(a::DD) = setprecision(()->DD(sin(BigFloat(a))),BigFloat,160); Base.cos(a::DD) = setprecision(()->DD(cos(BigFloat(a))),BigFloat,160)
Base.sincos(a::DD) = (sin(a),cos(a))
rdd(s::AbstractString) = DD(parse(BigFloat,s))
