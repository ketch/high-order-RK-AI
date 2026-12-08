# Fast version of the equations of sp10.jl (same unknowns, same equations up to rotations of the residual blocks): subspaces as matrices with orthonormal columns, updated in place; multiplication by t and J are tridiagonal in the Legendre basis.
include("prim.jl")
struct Wt{S}; d::S; m::Vector{S}; end                                      # weight (1-dy) prod(1-dy-a)
@inline function (w::Wt)(y); t = 1-w.d*y; z = t; for a in w.m; z *= t-a; end; z; end
function eqf(p::SP{T}, v::Vector{S}; detail=false) where {T,S}
    c = p.c; e, I, nW = p.e, p.I, p.nW; N1 = c.N+1; d = v[1]; .2 < val(d) < DMAX || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = v[3:2+I]; i = 2+I; TM, JM = c.TM, c.JM
    w = Wt{S}(d, m); raw = psis(c, 1/d, w, x, e+1); U = [Sub{S}(Matrix{S}(undef, j+1, length(p.U0[j+1])), length(p.U0[j+1]), j+1) for j in 0:e]; for j in 0:e, (k, u) in enumerate(p.U0[j+1]), a in 1:j+1; U[j+1].A[a, k] = u[a]; end
    h = Vector{S}(undef, 40); Hb = Vector{S}(undef, N1); C = Matrix{S}(undef, 40, 24); t1 = Vector{S}(undef, N1); t2 = Vector{S}(undef, N1); g = zeros(S, N1); co = Vector{S}(undef, 40); info = Tuple{Int,S,Vector{S}}[]; r = S[]; mn = Float64[]
    for k in 1:length(p.ords)-1                                              # free stages but the last
        H = p.ords[k]; L = U[H]; B = U[H+1]; f = B.n-2L.n; xk = v[i+1]; for a in 1:H+1; s = S(T(c.G[k, 1, a])); for b in 1:f-1; s += v[i+1+b]*T(c.G[k, b+1, a]); end; g[a] = s; end; i += f
        for b in 1:B.n; co[b] = cdot(B, b, g); end
        for l in 1:L.n; u = view(L.A, :, l); tri!(t1, JM, u, H+1, H); tri!(t2, TM, u, H+1, H); @inbounds for a in 1:H; t2[a] -= xk*u[a]; end; for b in 1:B.n; C[b, l] = cdot(B, b, t1); C[b, L.n+l] = cdot(B, b, t2); end; end
        gsproj!(co, C, B.n, 2L.n); s = zero(S); for b in 1:B.n; s += co[b]^2; end; s = 1/sqrt(s); @inbounds for a in 1:H+1; z = zero(S); for b in 1:B.n; z += B.A[a, b]*co[b]; end; g[a] = s*z; end
        detail && push!(info, (H, xk, [a <= H+1 ? g[a] : zero(S) for a in 1:N1])); for j in 0:H; U[j+1].n > 0 && fcut!(U[j+1], g, h, Hb); end
    end
    y = [zeros(S, 2); v[i+1:i+nW-2]]; i += nW-2; F0 = U[e-1]; L = U[e]; Le = U[e+1]; @assert F0.n == 1 && L.n == nW+1
    psi = [nrmf(q, e+2, N1) for q in raw]; PJ = Vector{S}[nrmf(k == 1 ? psi[1] : trit!(t1, JM, psi[k], e+1, e+2), e+1, N1) for k in 1:nW]; k = nW-1; B = vcat([PJ[k+1]], PJ[1:k], psi[2:k]); nb = length(B)
    for l in 1:L.n; u = view(L.A, :, l); tri!(t1, JM, u, e+1, e); for b in 1:nb; s = zero(S); q = B[b]; @inbounds for a in 1:e+1; s += q[a]*t1[a]; end; C[b, l] = s; end; end
    for b in 1:nb; s = S(T(c.G[30, 1, b])); for a in 1:nW-4; s += v[i+a]*T(c.G[30, a+1, b]); end; co[b] = s; end; i += nW-4; gsproj!(co, C, nb, L.n); hn = sqrt(sum(val(co[b])^2 for b in 1:nb))
    W = zeros(S, N1); for b in 1:nb, a in 1:e+1; W[a] += co[b]*B[b][a]; end; yk = y[k+1]; trit!(t1, TM, W, e, e+1); @inbounds for a in 1:e; t1[a] -= yk*W[a]; end            # W(t-y) on P_(e-1)
    for l in 1:L.n; co[l] = cdot(L, l, t1); end; s = zero(S); for l in 1:L.n; s += co[l]^2; end; s = 1/sqrt(s); for a in 1:N1; g[a] = zero(S); end; for l in 1:L.n, a in 1:e; g[a] += s*co[l]*L.A[a, l]; end
    f0 = view(F0.A, :, 1); gf = zero(S); for a in 1:e-1; gf += g[a]*f0[a]; end; tri!(t2, TM, f0, e, e-1); gt = zero(S); for a in 1:e; gt += g[a]*t2[a]; end; detail && push!(info, (e-1, gt/gf, copy(g))); push!(mn, abs(val(gf))); fcut!(L, g, h, Hb)
    s = T(1e-14)*sum(abs2, W); for l in 1:L.n; s += cdot(L, l, W)^2; end; s = 1/sqrt(s); W .*= s; push!(mn, 1/(val(s)*hn)); detail && push!(info, (e, yk, copy(W))); fcut!(L, W, h, Hb); fcut!(Le, W, h, Hb); R = Matrix{S}(undef, 12, 12); co2 = Vector{S}(undef, 24)
    for k in nW-2:-1:2
        B = vcat([PJ[k+1]], PJ[1:k], psi[2:k]); n = length(B)-1; mm = L.n; yk = y[k+1]
        for l in 1:mm; u = view(L.A, :, l); tri!(t1, JM, u, e+1, e); tri!(t2, TM, u, e+1, e); @inbounds for a in 1:e; t2[a] -= yk*u[a]; end; for b in 0:n; q = B[b+1]; s = zero(S); z = zero(S); @inbounds for a in 1:e+1; s += q[a]*t1[a]; z += q[a]*t2[a]; end; if b == 0; co[l] = s; co[mm+l] = z; else; C[l, b] = s; C[mm+l, b] = z; end; end; end
        lsq!(co2, C, co, 2mm, n, R); W = zeros(S, N1); @inbounds for a in 1:e+1; s = B[1][a]; for b in 1:n; s += co2[b]*B[b+1][a]; end; W[a] = s; end
        s = S(T(1e-14)); for l in 1:mm; s += cdot(L, l, W)^2; end; s = 1/sqrt(s); for l in 1:2mm; push!(r, co[l]*s); end; W .*= s; push!(mn, 1/val(s)); detail && push!(info, (e, yk, W)); fcut!(L, W, h, Hb); fcut!(Le, W, h, Hb)
    end
    @assert L.n == 2; P = zeros(S, N1); trit!(P, JM, raw[2], e+1, e+2); q0 = copy(raw[1]); for a in e+2:N1; q0[a] = zero(S); end; u1, u2 = L.A[:, 1], L.A[:, 2]
    a1 = dt(P, u1, e); a2 = dt(P, u2, e); sa = sqrt(a1^2+a2^2); for u in (u1, u2); tri!(t1, JM, u, e+1, e); push!(r, dt(P, t1, e+1)/sa); end; push!(mn, val(sa)/norm(val.(P))); f = (a1 .* u2 .- a2 .* u1) ./ sa; f2 = (a1 .* u1 .+ a2 .* u2) ./ sa; z0 = dt(q0, f, e)
    tri!(t1, JM, f, e+1, e); push!(r, dt(raw[1], t1, e+1)/sqrt(z0^2+T(1e-14)*sum(abs2, q0))); push!(mn, abs(val(z0))/norm(val.(q0)))
    if detail; tri!(t1, JM, f2, e+1, e); tri!(t2, TM, f, e+1, e); push!(info, (e, x[1]+dt(raw[1], t1, e+1)/dt(raw[2], t1, e+1), nrmf(P, e+1, N1))); push!(info, (e, dt(raw[1], t2, e+1)/z0, nrmf(q0, e+1, N1))); end; fcut!(Le, P, h, Hb); fcut!(Le, q0, h, Hb); w0 = Le.n
    for k in 1:I
        Le.n == 0 && break; if k >= nW; s = S(T(1e-14)); for l in 1:Le.n; s += cdot(Le, l, psi[k+1])^2; end; s = 1/sqrt(s); push!(mn, 1/val(s)); for l in 1:Le.n; tri!(t1, JM, view(Le.A, :, l), e+2, e+1); push!(r, dt(psi[k+1], t1, e+2)*s); end; end; fcut!(Le, psi[k+1], h, Hb)
    end
    detail ? (r=r, d=d, m=m, x=x, info=info, w=w0, mn=mn, left=Le.n) : r
end
