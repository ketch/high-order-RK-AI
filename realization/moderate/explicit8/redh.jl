# Reduced equations for second parts with the openings of ../explicit20to22 and a tight top level, any e >= 11 (NOTES.md, Section 2).
# Orders 8, 9 (3), 10 (4), 11 (5), 12 (5), 13 (6), 14 (6), ...: before the last stage of every level H-1 the space U(H-2) has dimension 2, and this stage and the next two (order H) are a triple.
# L1=1 (environment): one top stage fewer, one element of U(e-1) is left before the chain (NOTES.md, Section 4): W_2 = (x_2-y_1) psi_2 J + psi_1 J, W_1 = psi_1 J; the unknown y_2 is replaced by y_1, and x_1 is an eigenvalue (hpg.jl).
# e = 11, 12: the structures of red11.jl, red12.jl. Complements are computed by Householder reflections, J and multiplication by s are tridiagonal.
# State between the triples: E = U(H-1), Y = U(H), orthonormal columns.
include("red12.jl")
const LL = get(ENV, "L1", "0") == "1"
struct RG{T}; p::R60{T}; E::Matrix{Float64}; e::Int; m::Int; hom::Vector{Int}; end
"sizes of the homogeneous groups of parameters, number of nodes: c, n2, free stages and triples, W'"
function layout(e)
    h = [3, 4]; a, b = 3, 8; m = (e+1)÷2-1-LL                        # a = u_(H-1), b = u_H; nW = m+1
    for H in 10:e-1
        while a > 2; push!(h, b-2a); a -= 1; b -= 1; end
        if H < e-1; push!(h, 2(H+1-b)-(b-2)); a, b = b-3, H-1; end
    end
    LL || push!(h, 2(m-1)-b); m, h
end
"number of the free stages that are not in a triple, after the second triple"
function nodesn(e); n = 0; a, b = 3, 8; for H in 10:e-1; n += a-2; b -= a-2; a, b = b-3, H-1; end; n; end
RG(T, op, e, K, mk) = (c = Ctx(T, e+3); L = layout(e); RG{T}(R60{T}(c, openingr(c, op), e, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 30, 40), e, L...))
withmk(q::RG{T}, mk) where T = RG{T}(withmk(q.p, mk), q.E, q.e, q.m, q.hom)
start(q::RG, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, sum(q.hom)), -.2 .+ 1.5rand(rng, nodesn(q.e)+q.m-2))     # nodes of the free stages, rho, y_(m-2), .., y_2
names(q::RG) = [["d", "a"]; ["x$k" for k in 2:q.p.I]; fill("h", sum(q.hom)); ["yf$k" for k in 1:nodesn(q.e)]; "rho"; ["y$k" for k in q.m-2:-1:3]; LL ? "yy1" : "y2"]
"orthonormal basis of the complement of the columns of X (k columns): Householder reflections with a fixed sign, so that the basis is a smooth function of X"
function cpl(X0::AbstractMatrix{S}, E, k) where S
    X = Matrix{S}(X0); n, m = size(X); @assert k == n-m; b = Vector{S}(undef, m)
    @inbounds for j in 1:m
        s = zero(S); for i in j:n; s += X[i, j]^2; end; s = sqrt(s); x = X[j, j]; b[j] = 1/(s*(s+x)); X[j, j] = x+s
        for l in j+1:m; t = zero(S); for i in j:n; t += X[i, j]*X[i, l]; end; t *= b[j]; for i in j:n; X[i, l] -= t*X[i, j]; end; end
    end
    B = zeros(S, n, k); @inbounds for l in 1:k; B[m+l, l] = one(S); for j in m:-1:1; t = zero(S); for i in j:n; t += X[i, j]*B[i, l]; end; t *= b[j]; for i in j:n; B[i, l] -= t*X[i, j]; end; end; end; B
end
"tridiagonal matrix (multiplication by s, or J), as an operator"
struct Tri{T}; M::Matrix{T}; end
struct TriT{T}; M::Matrix{T}; end
Base.adjoint(A::Tri) = TriT(A.M)
function Base.:*(A::Tri, X::AbstractMatrix{S}) where S; n, m = size(X); Y = Matrix{S}(undef, n, m); @inbounds for l in 1:m, i in 1:n; t = zero(S); for j in max(1, i-1):min(n, i+1); t += A.M[i, j]*X[j, l]; end; Y[i, l] = t; end; Y; end
function Base.:*(A::Tri, x::AbstractVector{S}) where S; n = length(x); y = Vector{S}(undef, n); @inbounds for i in 1:n; t = zero(S); for j in max(1, i-1):min(n, i+1); t += A.M[i, j]*x[j]; end; y[i] = t; end; y; end
function Base.:*(A::TriT, x::AbstractVector{S}) where S; n = length(x); y = Vector{S}(undef, n); @inbounds for i in 1:n; t = zero(S); for j in max(1, i-1):min(n, i+1); t += A.M[j, i]*x[j]; end; y[i] = t; end; y; end
"like fit (red.jl), but with the independent equations only: the values of main on the columns of P, projected on the complement of the values of oth"
function fitn(main::Vector{S}, oth::Matrix{S}, P::Matrix{S}) where S; M = P'*oth; b = P'*main; c = cpl(M, nothing, size(M, 1)-size(M, 2))'*b; W, _ = fit(main, oth, P); W, c; end
istri(M) = all(iszero(M[i, j]) || abs(i-j) <= 1 for i in axes(M, 1), j in axes(M, 2))
kr(X, Z, E) = X*cpl(X'*Z, E, size(X, 2)-size(Z, 2))              # subspace of the span of X killed by the columns of Z
function eqs(q::RG{T}, v::Vector{S}; detail=false) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; I = p.I; e = q.e; m = q.m; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); mk = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); r = S[]
    TM = Tri(c.TM[1:D, 1:D]); JM = Tri(c.JM[1:D, 1:D]); Id = Matrix{S}(LinearAlgebra.I, D, D); e0 = S.(basis(zero(T), c.N, T)[1:D]); pos = Ref(1+I); hn = Ref(0); hom() = (kh = q.hom[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); ny = Ref(1+I+sum(q.hom)); node() = v[ny[] += 1]
    co(L) = S.(L[1:D, :]); L = Any[]; annlo(j, Z) = (Bh = zeros(S, D, j-size(Z, 2)); Bh[1:j+1, :] = cpl(hcat(e0[1:j+1], Z[1:j+1, :]), E, j-size(Z, 2)); Bh)        # annlo: elements of sP_(j-1) killed by Z
    JF, G3 = co(O.JF), co(O.G3); Rb = hcat(G3, co(O.Q3)*hom()); S6 = hcat(JF, Rb)                                      # U(9) after 16', 17', 18'
    A2 = annlo(10, JM*S6); n2, n2b = pair(A2, A2'*Rb, A2'*(TM*Rb), hom(), E); U = hcat(JF, kr(Rb, hcat(n2, n2b, TM'*n2b), E)); Y = annlo(10, hcat(n2, n2b))      # U(9), U(10) after 19', 20', 21'
    detail && push!(L, (:triple, 10, n2, n2b, co(O.F2)))
    for H in 10:e-1
        while size(U, 2) > 2; y = node(); C = Y'*hcat(JM*U, TM*U .- y .* U); g = Y*(cpl(C, E, size(Y, 2)-size(C, 2))*hom()); G = reshape(g, D, 1); detail && push!(L, (:single, H, g, y)); U = kr(U, G, E); Y = kr(Y, G, E); end
        H == e-1 && break
        Q = gs(Y'*(JM*U)); JF2 = Y*Q; R = Y*cpl(Q, E, size(Y, 2)-2); A = annlo(H+1, JM*Y); M0 = A'*R; M1 = A'*(TM*R); na, nr = size(M0)
        if na == nr; a = hom(); b = sol(collect(M0'), M1'*a)
        else; a = cpl(M1*cpl(collect(M0'), E, nr-na), E, 2na-nr)*hom(); b, _ = fitc(collect(M0'), M1'*a); end
        n = A*a; nz = A*b; detail && push!(L, (:triple, H+1, n, nz, U)); U = hcat(JF2, kr(R, hcat(n, nz, TM'*nz), E)); Y = annlo(H+1, hcat(n, nz))
    end
    fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); C3 = hcat(u1, u2, pJ(1)); Ck(k) = reduce(hcat, [[C3]; [hcat(pk(i), pJ(i)) for i in 2:k-1]]); Tk(k) = hcat(Ck(k), pJ(k))
    F = U; Q = gs(Y'*(JM*F)); JFb = Y*Q; R = Y*cpl(Q, E, size(Y, 2)-2); A = annlo(e, JM*Y); if LL; W1, rw = fitn(pJ(m-1), Ck(m-1), JM*Y); else; W1 = kr(gs(Tk(m-1)), JM*Y, E)*hom(); end; o = R'*W1; s1 = nv(o); LL && append!(r, rw .* dn(s1)); W1 = W1 ./ s1; o = o ./ s1; rho = node()
    B = collect((A'*(TM*R) .- rho .* (A'*R))'); if size(B, 1) == size(B, 2); a = sol(B, o); else; a, _ = fitc(B, o); append!(r, cpl(B, E, size(B, 1)-size(B, 2))'*o); end
    N = A*a; nn = nv(N); V = cpl(hcat(e0, Tk(m)), E, e-2m); append!(r, (V'*N) ./ nn); if LL                      # psi_(m+1) J, .., on the elements of V killed by psi_m, ..
        V1 = V; for k in m:e-m-2; V1 = kr(V1, reshape(unit(pk(k)), D, 1), E); append!(r, V1'*pJ(k+1)); end
    elseif e == 2m+2; t = V'*pk(m); w = V'*pJ(m+1); push!(r, (t[1]*w[2]-t[2]*w[1])/(nv(t)*nv(w))); end
    Nz = W1 .+ rho .* N; detail && push!(L, (:top, e, N, Nz, F, rho)); U = hcat(JFb, kr(R, hcat(N ./ nn, Nz, TM'*Nz), E)); sz = [s1, 1/nn]
    for k in m-2:-1:2+LL; y = node(); W, rk = fitn(pJ(k), Ck(k), hcat(JM*U, TM*U .- y .* U)); wk = U'*W; s = sqrt(sum(abs2, wk)+T(1e-20)); append!(r, rk .* dn(s)); push!(sz, s); detail && push!(L, (:single, e, W, y)); U = kr(U, reshape(W, D, 1), E); end
    if LL
        y1 = node(); W2 = unit((x[2]-y1) .* (c.JM'*raw[3])[1:D] .+ (c.JM'*raw[2])[1:D]); w2 = U'*W2; s = sqrt(sum(abs2, w2)+T(1e-20)); append!(r, ((JM*U)'*W2) .* dn(s)); push!(sz, s); U2 = U; U = kr(U, reshape(W2, D, 1), E); P1 = pJ(1); k1 = U'*P1; sq = sqrt(sum(abs2, k1)+T(1e-20))
        append!(r, ((JM*U)'*P1) .* dn(sq)); append!(r, ((TM*U .- y1 .* U)'*P1) .* dn(sq)); G = kr(U, reshape(P1, D, 1), E); gg = hcat(G'*u1, G'*u2); dt2 = gg[1, 1]*gg[2, 2]-gg[1, 2]*gg[2, 1]; append!(r, ((JM*G)'*u2) ./ nv(vec(gg)))
        return detail ? (r=r, d=d, m=mk, x=x, raw=raw, L=L, S6=S6, S2=U, U2=U2, W2=W2, y1=y1, G=G, sizes=[sz; sq; nv(vec(gg)); abs(dt2)/sum(abs2, gg)]) : r
    end
    P1 = pJ(1); k1 = U'*P1; sq = sqrt(sum(abs2, k1)+T(1e-20)); append!(r, ((JM*U)'*P1) .* dn(sq)); f1 = U*[k1[2], -k1[1]] ./ sq; gg = [dot(u1, f1), dot(u2, f1)]; push!(r, dot(u2, JM*f1)/nv(gg))
    detail ? (r=r, d=d, m=mk, x=x, raw=raw, L=L, S6=S6, S2=U, f1=f1, sizes=[sz; sq; nv(gg)]) : r
end
"equation of the chain alone for even e (d, a, x_2..x_I = v[1:1+I]): psi_(m+1) J on the last element of U(e), with its sign"
function chaineq(q::RG{T}, v::Vector{S}) where {T,S}
    p = q.p; c = p.c; m = q.m; e = q.e; D = e+1; d = v[1]; mk = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+p.I]]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); e0 = S.(basis(zero(T), c.N, T)[1:D])
    V = cpl(reduce(hcat, [[e0 u1 u2 pJ(1)]; [hcat(pk(i), pJ(i)) for i in 2:m-1]; reshape(pJ(m), D, 1)]), nothing, e-2m); t = V'*pk(m); w = V'*pJ(m+1); (t[1]*w[2]-t[2]*w[1])/(nv(t)*nv(w))
end
