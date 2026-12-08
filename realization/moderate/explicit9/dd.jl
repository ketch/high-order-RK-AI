# Double-double numbers (about 31 digits), enough operations for red7.jl and redk.jl, and a Levenberg-Marquardt iteration with residuals in double-double and derivatives in double precision.
# Include after red7.jl or redk.jl.
struct DD <: AbstractFloat; h::Float64; l::Float64; end
@inline qts(a, b) = (s = a+b; DD(s, b-(s-a)))                                   # |a| >= |b|
@inline ts(a, b) = (s = a+b; v = s-a; (s, (a-(s-v))+(b-v)))
DD(x::DD) = x; DD(x::Float64) = DD(x, 0.0); DD(x::Integer) = DD(Float64(x), 0.0); DD(x::BigFloat) = (h = Float64(x); DD(h, Float64(x-h))); DD(x::Rational) = DD(numerator(x))/DD(denominator(x)); DD(x::AbstractIrrational) = DD(BigFloat(x))
Base.Float64(x::DD) = x.h; Base.BigFloat(x::DD) = BigFloat(x.h)+BigFloat(x.l); Base.AbstractFloat(x::DD) = x; Base.convert(::Type{DD}, x::Real) = DD(x); Base.convert(::Type{DD}, x::DD) = x
Base.promote_rule(::Type{DD}, ::Type{Float64}) = DD; Base.promote_rule(::Type{DD}, ::Type{<:Integer}) = DD; Base.promote_rule(::Type{DD}, ::Type{<:Rational}) = DD; Base.promote_rule(::Type{BigFloat}, ::Type{DD}) = BigFloat
Base.zero(::Type{DD}) = DD(0.0, 0.0); Base.one(::Type{DD}) = DD(1.0, 0.0); Base.eps(::Type{DD}) = DD(2.0^-104, 0.0); Base.floatmin(::Type{DD}) = DD(1e-290, 0.0)
@inline Base.:-(a::DD) = DD(-a.h, -a.l)
@inline function Base.:+(a::DD, b::DD); s, e = ts(a.h, b.h); t, f = ts(a.l, b.l); e += t; q = qts(s, e); qts(q.h, q.l+f); end
@inline Base.:-(a::DD, b::DD) = a+(-b)
@inline function Base.:*(a::DD, b::DD); p = a.h*b.h; e = fma(a.h, b.h, -p); e += a.h*b.l+a.l*b.h; qts(p, e); end
@inline function Base.:*(a::DD, b::Float64); p = a.h*b; e = fma(a.h, b, -p); e += a.l*b; qts(p, e); end
@inline Base.:*(a::Float64, b::DD) = b*a
@inline function Base.:/(a::DD, b::DD); q1 = a.h/b.h; r = a-b*q1; q2 = r.h/b.h; r = r-b*q2; q3 = r.h/b.h; q = qts(q1, q2); q+DD(q3); end
Base.inv(a::DD) = one(DD)/a
function Base.sqrt(a::DD); a.h == 0 && return zero(DD); a.h < 0 && throw(DomainError(a.h, "sqrt")); isfinite(a.h) || return DD(NaN); x = 1/sqrt(a.h); y = a.h*x; r = a-DD(y)*DD(y); DD(y)+DD(r.h*x*.5); end
Base.abs(a::DD) = a.h < 0 ? -a : a; Base.signbit(a::DD) = signbit(a.h); Base.sign(a::DD) = DD(sign(a.h)); Base.isfinite(a::DD) = isfinite(a.h); Base.isnan(a::DD) = isnan(a.h); Base.isinf(a::DD) = isinf(a.h); Base.iszero(a::DD) = a.h == 0
Base.:<(a::DD, b::DD) = a.h < b.h || (a.h == b.h && a.l < b.l); Base.:(==)(a::DD, b::DD) = a.h == b.h && a.l == b.l; Base.:<=(a::DD, b::DD) = a < b || a == b; Base.isless(a::DD, b::DD) = a < b
Base.hash(a::DD, h::UInt) = hash(a.h, hash(a.l, h)); Base.show(io::IO, a::DD) = print(io, a.h, "+", a.l)
"context and openings: computed with 300 bits and rounded"
Ctx(::Type{DD}, N::Int) = setprecision(() -> (c = Ctx(BigFloat, N); Ctx{DD}(N, DD.(c.TM), DD.(c.JM), DD.(c.gx), DD.(c.gw), c.G)), 300)
openingr(c::Ctx{DD}, op) = setprecision(() -> map(M -> DD.(M), opening(Ctx(BigFloat, c.N), op)), 300)
"basis with stored normalization"
const NRM = setprecision(() -> [sqrt(BigFloat(2k+1)/BigFloat(RR)) for k in 0:60], 300); const NRD = DD.(NRM); const NRF = Float64.(NRM)
nrms(::Type{DD}) = NRD; nrms(::Type{Float64}) = NRF
function basis(x::S, N, ::Type{T}) where {S,T<:Union{DD,Float64}}
    y = x*(T(2)/T(RR))-1; b = Vector{S}(undef, N+1); b[1] = one(S); b[2] = y; @inbounds for k in 1:N-1; b[k+2] = ((2k+1)*(y*b[k+1])-k*b[k])/(k+1); end; q = nrms(T); @inbounds for k in 0:N; b[k+1] *= q[k+1]; end; b
end
jaco(f, v) = ForwardDiff.jacobian(f, v)      # redq.jl has its own method
"residual in double precision, computed in double-double"
ddres(fd) = v -> Float64.(fd(DD.(v)))
const BROY = parse(Int, get(ENV, "BROY", "0"))         # at most BROY rank-one updates (Broyden, in the scaled variables) between two Jacobians
"Levenberg-Marquardt as lmg (walk.jl): f for the derivatives, g for the residuals"
function lmd(f, g, v; it=200, tol=1e-13, wmin=.2, la=1e-2, pat=12, fac=.95)
    r = safe(g, v); r === nothing && return v, Inf; n = norm(r); slow = 0; n < tol && return v, n; M = nothing; age = 0; k = 0
    while k < it
        k += 1; if M === nothing; M = try jaco(f, v) catch e; e isa ERRS ? nothing : rethrow() end; age = 0; end; (M === nothing || !all(isfinite, M)) && return v, n; w = max.(wmin, abs.(v)); F = svd(M*Diagonal(w)); ur = F.U'*r; done = false
        for q in 1:(age > 0 ? 3 : 12)
            D = F.S ./ (F.S.^2 .+ la*n); s = -(F.V*(D .* ur)); m = maximum(abs, s); m > .5 && (s *= .5/m); t = safe(g, v .+ w .* s); nn = t === nothing ? Inf : norm(t)
            if nn < n
                slow = nn > fac*n ? slow+1 : 0; v = v .+ w .* s; if age < BROY && nn > tol; M = M .+ ((t .- r .- M*(w .* s)) ./ sum(abs2, s))*(s ./ w)'; age += 1; nn > .8n && (M = nothing); else; M = nothing; end
                r = t; n = nn; la = max(la/5, 1e-14); done = true; break
            end
            la = max(la*6, 1e-10)
        end
        if !done && age > 0; M = nothing; la = max(la/216, 1e-14); continue; end
        (!done || slow > pat || maximum(abs, v) > 60 || n < tol) && break
    end
    v, n
end
const TR = Ref{Any}(nothing)      # if it is a list, nle stores step, damping factor, length of the Newton step, residual, least singular value (rows scaled)
"""Damped Newton iteration with least-norm steps and the natural monotonicity test (error-oriented, after P. Deuflhard, Newton Methods for Nonlinear Problems, Springer 2004, Section 3.3 (NLEQ-ERR)): invariant under linear transformations of the equations.
Returns the point, the length of the last Newton step (scaled variables), the number of steps and the reason why it stopped"""
function nle(f, g, v; it=200, tol=1e-9, wmin=.2, lmin=1e-4, smax=.3, vmax=40.0)
    r = safe(g, v); r === nothing && return v, Inf, 0, :start; la = 1.0; so = nothing; sb = nothing; n = Inf
    for k in 1:it
        M = try jaco(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, n, k, :jac; w = max.(wmin, abs.(v)); M = M*Diagonal(w); sc = [1/(norm(M[i, :])+1e-300) for i in axes(M, 1)]; F = svd(Diagonal(sc)*M); pin(q) = -(F.V*((F.U'*(sc .* q)) ./ F.S)); s = pin(r); n = norm(s); isfinite(n) || return v, Inf, k, :sing
        n < tol && return v .+ w .* s, n, k, :ok
        if so !== nothing; mu = norm(so)*norm(sb)/(norm(sb .- s)*n+1e-300)*la; la = min(1.0, mu); end; la = min(la, smax/maximum(abs, s)); la0 = la; la = max(la, lmin*2)
        while true
            la < lmin && (TR[] === nothing || push!(TR[], (k, la, n, norm(r), F.S[end])); return v, n, k, :lambda)
            u = v .+ la .* w .* s; t = safe(g, u); if t === nothing; la /= 4; continue; end
            b = pin(t); th = norm(b)/n; d = norm(b .- (1-la) .* s)
            if !(th < 1-la/4); la = min(.5n*la^2/(d+1e-300), la/2); continue; end
            TR[] === nothing || push!(TR[], (k, la, n, norm(r), F.S[end])); v = u; r = t; so = s; sb = b; break
        end
        maximum(abs, v) > vmax && return v, n, k, :large
    end
    v, n, it, :it
end
