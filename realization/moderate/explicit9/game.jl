# Reduced equations for both parts (NOTES.md, Section 4), for any number type.
# Polynomials: rows of coefficients in the orthonormal Legendre basis on [0,R]. Functionals: their values on this basis.
using LinearAlgebra, ForwardDiff, Random, Printf
const R0 = 1.2
const RR = rationalize(parse(Float64, get(ENV, "RR", "1.2")))      # the polynomials are written in the Legendre basis of [0, RR]
"Gauss-Legendre rule on [0,1]"
function gauss(T, n)
    x = zeros(T, n); w = zeros(T, n)
    for i in 1:n
        z = T(cos(pi*(i-0.25)/(n+0.5))); dp = zero(T)
        for it in 1:60
            p0 = one(T); p1 = z
            for k in 1:n-1; p0, p1 = p1, ((2k+1)*z*p1 - k*p0)/(k+1); end
            dp = n*(z*p1-p0)/(z^2-1); s = p1/dp; z -= s; abs(s) < 10*eps(T) && break
        end
        x[i] = (1+z)/2; w[i] = 1/((1-z^2)*dp^2)
    end
    x, w
end
function basis(x::S, N, ::Type{T}) where {S,T}
    y = 2x/T(RR)-1; b = Vector{S}(undef, N+1); b[1] = one(S); b[2] = y
    for k in 1:N-1; b[k+2] = ((2k+1)*y*b[k+1]-k*b[k])/(k+1); end
    for k in 0:N; b[k+1] *= sqrt(T(2k+1)/T(RR)); end
    b
end
struct Ctx{T}; N::Int; TM::Matrix{T}; JM::Matrix{T}; gx::Vector{T}; gw::Vector{T}; G::Array{Float64,3}; end
function Ctx(T, N)
    gx, gw = gauss(T, N+14); r = T(RR); B = reduce(hcat, [basis(x*r, N, T) for x in gx]); W = gw .* r
    TM = B*Diagonal(W .* gx .* r)*B'; JM = zeros(T, N+1, N+1)          # (op u)_k = sum_j M[k,j] u_j
    for (i, x) in enumerate(gx)                                        # integral from 0 to x*r of phi_j, by the rule on [0, x*r]
        v = sum(gw[k]*x*r .* basis(gx[k]*x*r, N, T) for k in eachindex(gx)); JM .+= W[i] .* (B[:, i]*v')
    end
    Ctx{T}(N, TM, JM, gx, gw, randn(MersenneTwister(777), 40, 12, N+1))
end
J(c, u) = c.JM*u
tx(c, u, x) = c.TM*u .- x .* u
nrm(u) = u ./ sqrt(sum(abs2, u))
"functional f -> integral over [0,h] of weight(y) f(y) dy"
function integral(c::Ctx{T}, h::S, weight) where {T,S}
    s = zeros(promote_type(S, typeof(weight(h))), c.N+1)
    for k in eachindex(c.gx); y = c.gx[k]*h; s = s .+ (c.gw[k]*h*weight(y)) .* basis(y, c.N, T); end
    s
end
"basis (list of vectors) of the polynomials of degree <= j killed by the functionals F"
function killed(F, j, N, T)
    V = Vector{T}[]; Q = Vector{T}[]
    orth(u, L) = (for l in L; u = u .- dot(l, u) .* l; end; for l in L; u = u .- dot(l, u) .* l; end; u)
    for f in F; u = orth(f[1:j+1], Q); n = norm(u); n > sqrt(eps(T)) && push!(Q, u ./ n); end
    for i in 1:j+1
        length(Q)+length(V) == j+1 && break
        u = zeros(T, j+1); u[i] = 1; u = orth(u, [Q; V]); n = norm(u); n > 0.05 && push!(V, u ./ n)
    end
    @assert length(Q)+length(V) == j+1
    [vcat(v, zeros(T, N-j)) for v in V]
end
"U(j), j = 0..jm, of a method of order q on [0,1] followed by its endpoint"
function seedU(c::Ctx{T}, q, jm) where T
    map(0:jm) do j
        F = [basis(zero(T), c.N, T)]; j <= q && push!(F, basis(one(T), c.N, T))
        for i in 0:q-1-j; push!(F, integral(c, one(T), y -> y^i)); end
        length(F) >= j+1 ? Vector{T}[] : killed(F, j, c.N, T)
    end
end
val(x) = x; val(x::ForwardDiff.Dual) = val(ForwardDiff.value(x))
"subspace of span(L) (orthonormal) killed by f"
function cut(L, f)
    length(L) <= 1 && return empty(L)
    v = [dot(f, u) for u in L]; n = sqrt(sum(abs2, v)); h = v ./ n; p = argmax(abs.(val.(h))); s = val(h[p]) >= 0 ? 1 : -1; h[p] += s; b = 2/sum(abs2, h); H = sum(h[k] .* L[k] for k in eachindex(L))
    [L[k] .- (b*h[k]) .* H for k in eachindex(L) if k != p]
end
function proj(g, S)       # removes the span of S from g
    isempty(S) && return g
    Q = empty(S)
    for u in S; for r in 1:2, l in Q; u = u .- dot(l, u) .* l; end; n = sqrt(sum(abs2, u)); val(n) > 1e-9 && push!(Q, u ./ n); end
    for r in 1:2, l in Q; g = g .- dot(l, g) .* l; end
    g
end
"number of parameters of the stages with the given orders"
function nfree(u0, ords)
    u = copy(u0); n = 0
    for H in ords; f = u[H+1]-2u[H]; @assert f >= 1 (H, u); n += f; for j in 0:H; u[j+1] = max(0, u[j+1]-1); end; end
    n, u
end
"adds the stages; v[i+1..] = node and coefficients of each. Returns next index, U, list (order, node, functional)"
function stages(c::Ctx{T}, U0, ords, v, i) where T
    S = eltype(v); U = [Vector{S}[S.(u) for u in L] for L in U0]; info = Tuple{Int,S,Vector{S}}[]
    last = Vector{S}[]
    for (k, H) in enumerate(ords)
        L = U[H]; last = L; f = length(U[H+1])-2length(L); x = v[i+1]; g = S.(T.(c.G[k, 1, :]))
        for a in 1:f-1; g = g .+ v[i+1+a] .* T.(c.G[k, a+1, :]); end
        i += f; for a in H+2:c.N+1; g[a] = zero(S); end
        B = U[H+1]; co(h) = S[dot(h, b) for b in B]; al = nrm(proj(co(g), vcat([co(J(c, u)) for u in L], [co(tx(c, u, x)) for u in L])))      # functional in the span of U(H), norm 1: it cannot tend to one that is already available
        g = sum(al[k] .* B[k] for k in eachindex(B)); push!(info, (H, x, g))
        for j in 0:H; U[j+1] = cut(U[j+1], g); end
    end
    i, U, info, last
end
"second part: v = [d, marks (without 0), x_1..x_I, stage parameters]; nm marks"
function second(c::Ctx{T}, U0, ords, e, nm, I, v; detail=false, br=0) where T
    d = v[1]; m = v[2:1+nm]; x = v[2+nm:1+nm+I]; i, U, info, last = stages(c, U0, ords, v, 1+nm+I); h = 1/d
    w(y) = (1-d*y)*prod(1-d*y-a for a in m; init=one(d)); P = [integral(c, h, y -> w(y)*prod(y-x[u] for u in k+1:I; init=one(d))) for k in 0:I]
    L = U[e+1]; r = eltype(v)[]
    lowdeg(f, j) = [k <= j+1 ? f[k] : zero(f[k]) for k in eachindex(f)]
    Pn = [nrm(lowdeg(p, e+1)) for p in P]; for u in L; push!(r, dot(nrm(lowdeg(P[1], e)), u)); end
    br == 1 && for u in last; push!(r, dot(nrm(lowdeg(P[1], e)), u)); end                        # branch 1: the last stage (node x_1) does not enter psi p_0
    for k in 1:I
        isempty(L) && break
        for u in L; push!(r, dot(Pn[k+1], J(c, u))*3); end
        L = cut(L, nrm(lowdeg(Pn[k+1], e)))
    end
    detail ? (r, d, m, x, info, P, length(L)) : r
end
"first part: v = [marks x_1..x_w (normalized, without 0 and 1), stage parameters]"
function first_part(c::Ctx{T}, U0, ords, K, w, v; detail=false, defl=true) where T
    x = v[1:w]; i, U, info, last = stages(c, U0, ords, v, w); L = U[K+1]; r = eltype(v)[]
    for k in 1:w
        h = x[k]^2*(1-x[k])^2*prod((x[k]-x[i])^2 for i in 1:k-1; init=one(x[k]))*(defl ? 1 : 0) + (defl ? 0 : 1)        # Ju has double zeros at 0, 1 and the earlier marks
        for u in L; push!(r, dot(basis(x[k], c.N, T), J(c, u))/h); end
        f = basis(x[k], c.N, T); f[K+2:end] .*= 0; L = cut(L, nrm(f))
    end
    detail ? (r, x, info, length(L)) : r
end
"""main + sum a_i oth_i, with a from least squares (or of least norm) for the conditions g(Ju) = 0, g((t-y)u) = 0, u in L; jf: for the first u the second condition is g(u) = 0.
Returns the functional, scaled to norm 1 on L, the remaining conditions (empty if they can be solved), and the scale"""
function elim(c::Ctx{T}, main, oth, L, y, jf) where T
    m = length(L); S = promote_type(eltype(main), typeof(y)); m == 0 && return S.(main), S[], one(S)
    P = vcat([J(c, u) for u in L], [i == 1 && jf ? u : tx(c, u, y) for (i, u) in enumerate(L)]); b = S[dot(main, u) for u in P]; n = length(oth); g = S.(main); r = b
    if n > 0
        M = S[dot(o, u) for u in P, o in oth]; a = n < 2m ? -(qr(M, NoPivot()) \ b) : n == 2m ? -(M \ b) : -(M'*((M*M') \ b)); for i in 1:n; g = g .+ a[i] .* oth[i]; end; r = n < 2m ? M*a .+ b : S[]
    end
    s = sqrt(sum(dot(g, u)^2 for u in L)+T(1e-14)); g ./ s, r ./ s, s
end
const ERRS = Union{SingularException, DomainError, LAPACKException, BoundsError}
safe(f, v) = try q = f(v); all(isfinite, q) ? q : nothing catch e; e isa ERRS ? nothing : rethrow() end
function lm(f, v; it=150, tol=1e-12, wmin=.2, la=1e-2, pat=12)
    r = safe(f, v); r === nothing && return v, Inf; n = norm(r); slow = 0; (isempty(r) || n < tol) && return v, n
    for k in 1:it
        M = ForwardDiff.jacobian(f, v); all(isfinite, M) || return v, Inf; w = max.(wmin, abs.(v)); F = svd(M*Diagonal(w)); ur = F.U'*r; done = false
        for q in 1:12
            s = -w.*(F.V*(F.S.*ur./(F.S.^2 .+ la*n))); m = maximum(abs.(s./w)); m > .5 && (s *= .5/m); t = safe(f, v+s); nn = t === nothing ? Inf : norm(t)
            if nn < n; slow = nn > .95n ? slow+1 : 0; v = v+s; r = t; n = nn; la = max(la/5, 1e-14); done = true; break; end
            la = max(la*6, 1e-10)
        end
        (!done || slow > pat || maximum(abs, v) > 60) && break
        n < tol && break
    end
    v, n
end
mindist(L) = minimum(abs(L[i]-L[j]) for i in eachindex(L) for j in 1:i-1)

"least squares in rounds: the equations are divided by the norms of their rows of the Jacobian, which are computed anew in each round"
function lmw(f, v; rounds=12, it=40, tol=1e-12, stop=0.7, kw...)
    old = Inf; r = Inf
    for k in 1:rounds
        M = try ForwardDiff.jacobian(f, v) catch e; e isa ERRS ? nothing : rethrow() end; (M === nothing || !all(isfinite, M)) && return v, Inf; w0 = max.(.2, abs.(v)); s = 1 ./ [norm(M[i, :] .* w0)+1e-12 for i in axes(M, 1)]
        v, r = lm(z -> s .* f(z), v; it=it, tol=tol, kw...); (r < tol || !isfinite(r) || (k > 2 && r > stop*old)) && break; old = r
    end
    v, r
end
