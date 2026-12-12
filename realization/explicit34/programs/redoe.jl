# redoe.jl: redo.jl (l = 1, last letters q, u) with the letter E of redue.jl (four new special nodes at one level: the new node number ESEL is dropped). rk_explicit34, 2026-12-11
# redo.jl: redb.jl with one element left in U(e-1) before the chain (l = 1), one top stage fewer (NOTES.md, Section 4). Last letters: q (like p, m = b-2), u (like t, m = b-3), b = dim U(e-1) before the top level.
# W_(m-2) (q) or W_(m-1) (u) is a combination of the basis of T(k) with homogeneous unknowns and has to kill J U(e-1) (more equations than unknowns); W_2 = (x_2-y_1) psi_2 J + psi_1 J, W_1 = psi_1 J (after redh.jl of ../explicit8); x_1 is an eigenvalue.
# redb.jl: redr2.jl of ../explicit11 with one more equation for words ending with p (NOTES.md, Section 2). BR=1: k(W) = 0, the first three top stages kill J U(e-1) as it was before the last free stage g; BR=2: l = 0 in the other branch (node of g repeated); BR=0: the equations of redr2.jl
# (redq.jl of ../explicit9 with c' as the only parameter of the first two triples: NOTES.md, Section 2)
# (redp.jl in three parts - chain, free levels, top stages - with a Jacobian that uses them separately; products written as loops)
# (redk.jl of ../explicit8 with other equations for the same zeros and the same unknowns: the W_k are unit vectors in T(k), all equations are angles; NOTES.md, Section 3)
# Reduced equations for second parts with the openings of ../explicit20to22 and a tight top level; the levels from 10 on are given by a word (NOTES.md, Section 5):
# T: triple (the last stage of order H-1 and the first two of order H; dim U(H-2) = 2 before it); E: no such last stage, three stages of order H with special nodes (dim A = dim R); P: the same with three free nodes (dim A = dim R + 1);
# t: the triple at the beginning of the top level. Between these blocks free stages of order H until dim U(H-1) = 2. "t": e = 11; "Tt": e = 12 (E7); "TTt", "TTTt": e = 13, 14 with 40, 46 stages; "TEt": e = 13 with 39; "TEPt": e = 14 with 45; "TEPTt": e = 15 with 52.
# p: top level that begins with two elements left in U(e-2) and dim A = dim R + 1: the first three top stages span N, a space of functionals in A that is invariant under multiplication by s on R, with W_(m-2) in T(m-2), dim (N and T(m-1)) = 2, N in T(m). "TEp": e = 13 with 39 stages, seven top stages, w = 6.
# State between the blocks: U = U(H-1), Y = U(H), orthonormal columns. F = U(H-2), S = U(H-1), Z = U(H) before a block, A = functionals on Z that kill JS, R = S/JF.
const BR = parse(Int, get(ENV, "BR", "1")); const BRV = Ref{Any}(nothing)      # BRV: (k, l, node of g) of the last call with detail
include("red12.jl")   # openings, unit, gs, fit, psis, pair
"orthonormal basis of the complement of the columns of X (k columns): Householder reflections with a fixed sign, so that the basis is a smooth function of X"
function cpl(X0::AbstractMatrix{S}, E, k) where S
    X = Matrix{S}(X0); n, m = size(X); @assert k == n-m; b = Vector{S}(undef, m)
    @inbounds for j in 1:m
        q = zero(S); for i in j+1:n; q += X[i, j]^2; end; x = X[j, j]; s = sqrt(q+x^2); xs = val(x) < 0 ? q/(s-x) : x+s; b[j] = 1/(s*xs); X[j, j] = xs      # x+s without cancellation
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
"unit vector c for which c'B is smallest (B: n x m, n <= m), with exact derivatives: start in double precision, Newton steps for (BB' - la) c = 0, c'c = 1"
function tls(B::Matrix{S}) where S
    n = size(B, 1); n == 1 && return S[1]; G = B*B'; tr = sum(G[i, i] for i in 1:n); G = G ./ tr; V = svd(Float64.(val.(B ./ sqrt(tr)))).U[:, n]; p = argmax(abs.(V)); V[p] < 0 && (V = -V); c = S.(V); la = dot(c, G*c)
    for _ in 1:3; M = zeros(S, n+1, n+1); for i in 1:n, j in 1:n; M[i, j] = G[i, j]; end; for i in 1:n; M[i, i] -= la; M[i, n+1] = -c[i]; M[n+1, i] = c[i]; end; b = [la .* c .- G*c; (1-dot(c, c))/2]; z = sol(M, b); c = c .+ z[1:n]; la = la+z[n+1]; end; c
end
istri(M) = all(iszero(M[i, j]) || abs(i-j) <= 1 for i in axes(M, 1), j in axes(M, 2))
"A'B and AB as plain loops"
function tmu(A::AbstractMatrix{P}, B::AbstractMatrix{Q}) where {P,Q}; S = promote_type(P, Q); n, m, k = size(A, 2), size(B, 2), size(A, 1); C = Matrix{S}(undef, n, m); @inbounds for j in 1:m, i in 1:n; t = zero(S); for l in 1:k; t = muladd(A[l, i], B[l, j], t); end; C[i, j] = t; end; C; end
function tmu(A::AbstractMatrix{P}, b::AbstractVector{Q}) where {P,Q}; S = promote_type(P, Q); n, k = size(A, 2), size(A, 1); c = Vector{S}(undef, n); @inbounds for i in 1:n; t = zero(S); for l in 1:k; t = muladd(A[l, i], b[l], t); end; c[i] = t; end; c; end
function mmu(A::AbstractMatrix{P}, B::AbstractMatrix{Q}) where {P,Q}; S = promote_type(P, Q); n, m, k = size(A, 1), size(B, 2), size(A, 2); C = zeros(S, n, m); @inbounds for j in 1:m, l in 1:k; b = B[l, j]; for i in 1:n; C[i, j] = muladd(A[i, l], b, C[i, j]); end; end; C; end
function mmu(A::AbstractMatrix{P}, b::AbstractVector{Q}) where {P,Q}; S = promote_type(P, Q); n, k = size(A, 1), size(A, 2); c = zeros(S, n); @inbounds for l in 1:k; z = b[l]; for i in 1:n; c[i] = muladd(A[i, l], z, c[i]); end; end; c; end
kr(X, Z, E) = mmu(X, cpl(tmu(X, Z), E, size(X, 2)-size(Z, 2)))              # subspace of the span of X killed by the columns of Z
struct RK{T}; p::R60{T}; E::Matrix{Float64}; w::String; e::Int; m::Int; hom::Vector{Int}; ny::Int; end
"e, m = nW-1, sizes of the homogeneous groups, number of nodes"
function layout(w)
    h = [6]; a, b, H, ny, m = 3, 8, 10, 0, 0
    for ch in w
        while a > 2; b-2a > 0 || error("no parameter"); push!(h, b-2a); ny += 1; a -= 1; b -= 1; end
        H += 1; A, R = H-b, b-2
        if ch == 'T'; R-1 <= A <= R || error("T"); push!(h, 2A-R); a, b = b-3, H-2
        elseif ch == 'E'; A == R || error("E"); a, b = b-3, H-3
        elseif ch == 'P'; A == R+1 || error("P"); ny += 3; a, b = b-3, H-3
        elseif ch == 'p'; A == R+1 || error("p"); m = b-1; push!(h, b-6, 2); ny += 2+m-4
        elseif ch == 'q'; A == R+1 || error("q"); m = b-2; push!(h, 2(m-2), 2); ny += 2+m-4
        elseif ch == 'u'; A == R || error("u"); m = b-3; push!(h, 2(m-1)); ny += 1+m-3
        else; m = b-2; push!(h, b-6); A == R+1 && push!(h, 2); R-1 <= A <= R+1 || error("t"); ny += 1+m-3; end
    end
    H, m, h, ny                                                   # H = e
end
RK(T, op, w, K, mk) = (L = layout(w); e = L[1]; c = Ctx(T, e+3); RK{T}(R60{T}(c, openingr(c, op), e, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 30, 40), w, L...))
withmk(q::RK{T}, mk) where T = RK{T}(withmk(q.p, mk), q.E, q.w, q.e, q.m, q.hom, q.ny)
start(q::RK, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, sum(q.hom)), -.2 .+ 1.5rand(rng, q.ny))     # nodes of the free stages, rho, y_(m-2), .., y_2
names(q::RK) = (t = q.w[end] == 't'; n = q.m-3-(t ? 0 : 1); [["d", "a"]; ["x$k" for k in 2:q.p.I]; fill("h", sum(q.hom)); ["yf$k" for k in 1:q.ny-n-(t ? 1 : 2)]; (t ? ["rho"] : ["t1", "t2"]); ["y$k" for k in n+1:-1:2]])
"(ind: independent ones only) numbers of equations up to the end of each group: chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J"
function groups(q::RK; ind=false)
    q.w[end] in "qu" || return groups0(q; ind=ind); k = q.e-2q.m; g = [k*(k-1)÷2]; b = q.w[end] == 'q' ? q.m+2 : q.m+3; push!(g, g[end]+b)
    if q.w[end] == 'q'; push!(g, g[end]+b-5); push!(g, g[end]+k+2); end; push!(g, g[end]+k); for j in q.m-(q.w[end] == 'u' ? 2 : 3):-1:3; push!(g, g[end]+(ind ? j+2 : 2(j+2))); end; for j in (4, 3, 3); push!(g, g[end]+j); end; g
end
function groups0(q::RK; ind=false); k = q.e-2q.m; t = q.w[end] == 't'; b = t ? q.m+2 : q.m+1; g = k > 1 ? [k*(k-1)÷2] : Int[]; l = isempty(g) ? 0 : g[end]; push!(g, t ? (TRI && !ind ? l+(b-2)+k : TRI ? l+k+(b-2)-(q.e-b)-(q.m-4)+1 : l+k+max(0, 2b-2-q.e)) : l+(b-5)+(k+2)+k+(BR == 2 || (BR == 1 && !ind) ? 1 : 0)); for k in q.m-(t ? 2 : 3):-1:2; push!(g, g[end]+(ind ? 3 : nrow(k))); end; push!(g, g[end]+2); push!(g, g[end]+1); g; end
# REL=1: the last three equations are divided by the size of psi_1 J on the last two elements of U(e-1), so that this size cannot go to 0
# equations for W_k: proj: z.X is the smallest vector, three independent equations; tls: all k+1 values of z.X; fit: W_k = psi_k J + .., least squares on all 2(k+1) conditions (red12.jl), divided by the size of W_k on U. tls and fit contain dependent equations
const REL = get(ENV, "REL", "1") == "1"
const TRI = get(ENV, "TRI", "0") == "1"
const FORM = get(ENV, "FORM", "fit"); nrow(k) = FORM == "proj" ? 3 : FORM == "tls" ? k+1 : 2(k+1)
"unknowns of the chain, of the free levels, of the top stages"
function parts(q::RK); nh = length(q.hom); nt = (q.w[end] in "pq" || top2(q)) ? 2 : 1; hl = sum(q.hom[1:nh-nt]); h = sum(q.hom); n0 = 1+q.p.I; nty = q.w[end] in "tu" ? 1+q.m-3 : 2+q.m-4; nl = q.ny-nty; collect(1:n0), [n0+1:n0+hl; n0+h+1:n0+h+nl], [n0+hl+1:n0+h; n0+h+nl+1:n0+h+q.ny]; end
"does the top triple have two homogeneous groups (dim A = dim R + 1)?"
top2(q::RK) = q.w[end] == 't' && q.e == 2q.m+3
mats(c, D) = (Tri(c.TM[1:D, 1:D]), Tri(c.JM[1:D, 1:D]))
"elements of sP_(j-1) killed by Z"
function annlo(S, e0, D, E, j, Z); k = size(Z, 2); B = zeros(S, D, j-k); X = Matrix{S}(undef, j+1, k+1); @inbounds for i in 1:j+1; X[i, 1] = e0[i]; for l in 1:k; X[i, l+1] = Z[i, l]; end; end; B[1:j+1, :] = cpl(X, E, j-k); B; end
"chain: orthonormal basis Q of T(m), its first 2k columns span T(k); V: killed by T(m)"
function chain(q::RK{T}, v::Vector{S}) where {T,S}
    p = q.p; c = p.c; I = p.I; e = q.e; m = q.m; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); mk = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); r = S[]; JT = Tri(c.JM)'; e0 = basis(zero(T), c.N, T)[1:D]
    pk = [unit(raw[k+1][1:D]) for k in 1:max(m, e-m-1)]; pJ = [unit((JT*raw[k+1])[1:D]) for k in 1:max(m, e-m-1)]; u1 = pk[1]; u2 = (Tri(c.TM)'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); B = Matrix{S}(undef, D, 2m); B[:, 1] = u1; B[:, 2] = u2; B[:, 3] = pJ[1]; B[:, 4] = pJ[2]; for k in 3:m; B[:, 2k-1] = pk[k-1]; B[:, 2k] = pJ[k]; end; Q = gs(B)
    V = annlo(S, e0, D, q.E, e, Q); V1 = V; for k in m:e-m-2; V1 = kr(V1, reshape(pk[k], D, 1), q.E); f = tmu(V1, pJ[k+1]); append!(r, q.w[end] in "qu" ? f ./ sqrt(sum(abs2, f)+sum(abs2, tmu(V1, pk[k+1]))) : f ./ nv(tmu(V, pJ[k+1])));      # l = 1: relative to psi_(k+1) on the same elements
        end
    (d=d, mk=mk, x=x, raw=raw, u1=u1, u2=u2, P1=pJ[1], Q=Q, V=V, r=r)
end
"free levels: v = homogeneous parameters and nodes in the order of use; state before the top level"
function lower(q::RK{T}, v::Vector{S}; L=nothing) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; e = q.e; D = e+1; TM, JM = mats(c, D); e0 = basis(zero(T), c.N, T)[1:D]; nh = length(q.hom)-length(parts_hom(q)); pos = Ref(0); hn = Ref(0); ny = Ref(sum(q.hom[1:nh])); hom() = (kh = q.hom[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); node() = v[ny[] += 1]
    co(X) = X[1:D, :]; an(j, Z) = annlo(S, e0, D, E, j, Z); detail = L !== nothing; JF, G3 = co(O.JF), co(O.G3); G6 = hcat(G3, co(O.Q3)); c1 = mmu(G6, hom()); U = hcat(S.(JF), c1); Y = gs(hcat(S.(JM*JF), S.(JM*G3), c1, JM*c1, TM*c1)); H = 10; yl = zero(S); gl = zeros(S, D); S6 = U      # U(9) = JF + <c'>, U(10) = J(F + sF + JF) + <c', Jc', sc'>
    if detail                                                     # c, n2 and zn2 of redq.jl
        Rb = hcat(S.(G3), unit(mmu(co(O.Q3), tmu(co(O.Q3), c1)))); S6 = hcat(S.(JF), Rb); A2 = an(10, JM*S6); pr(a) = pair(A2, tmu(A2, Rb), tmu(A2, TM*Rb), a, E); B4 = [pr(S[i == j for i in 1:4]) for j in 1:4]; sc1 = TM*c1; Mc = S[i == 1 ? dot(B4[j][1], c1) : i == 2 ? dot(B4[j][2], c1) : dot(B4[j][2], sc1) for i in 1:3, j in 1:4]; al = cpl(collect(Mc'), E, 1)[:, 1]; n2, n2b = pr(al); push!(L, (:triple, 10, n2, n2b, S.(co(O.F2))))
    end
    for ch in q.w
        while size(U, 2) > 2; y = node(); yl = y; C = tmu(Y, hcat(JM*U, TM*U .- y .* U)); g = mmu(Y, mmu(cpl(C, E, size(Y, 2)-size(C, 2)), hom())); G = reshape(g, D, 1); gl = g; detail && push!(L, (:single, H, g, y)); U = kr(U, G, E); Y = kr(Y, G, E); end
        H += 1; ch in "tpqu" && break
        Q = gs(tmu(Y, JM*U)); JF2 = mmu(Y, Q); R = mmu(Y, cpl(Q, E, size(Y, 2)-2)); A = an(H, JM*Y); M0 = tmu(A, R); M1 = tmu(A, TM*R); na, nr = size(M0)
        if ch == 'T'
            if na == nr; a = hom(); b = sol(collect(M0'), tmu(M1, a))
            else; a = mmu(cpl(mmu(M1, cpl(collect(M0'), E, nr-na)), E, 2na-nr), hom()); b, _ = fitc(collect(M0'), tmu(M1, a)); end
            n = mmu(A, a); nz = mmu(A, b); detail && push!(L, (:triple, H, n, nz, U)); U = hcat(JF2, kr(R, hcat(n, nz, TM'*nz), E)); Y = an(H, hcat(n, nz))
        else
            if ch == 'E'; nl(M) = cpl(tmu(M, E[1:na, 1:na-1]), E, 1); B0 = hcat(mmu(M0, nl(M1)), mmu(M0, nl(M1 .- yl .* M0))); na == 5 || na == 6 || error("E: na"); if na == 6; B0 = hcat(B0, mmu(M0, edrop(M0, M1, yl, nl))); end; N3 = mmu(A, cpl(B0, E, 3)); detail && push!(L, (:eig, H, N3, R))     # without the eigenvalues 0 and yl (and the dropped one, as in redue.jl)
            else; ys = [node() for _ in 1:3]; N3 = reduce(hcat, [mmu(A, cpl(M1 .- y .* M0, E, 1)) for y in ys]); detail && append!(L, [(:single, H, N3[:, k], ys[k]) for k in 1:3]); end
            U = hcat(JF2, kr(R, N3, E)); Y = an(H, N3)
        end
    end
    JY = JM*Y; Q = gs(tmu(Y, JM*U)); R = mmu(Y, cpl(Q, E, size(Y, 2)-2)); A = an(e, JY); sR = TM*R; (gl=gl, yl=yl, S6=S6, F=U, JY=JY, JFb=mmu(Y, Q), R=R, A=A, sR=sR, AR=tmu(A, R), AsR=tmu(A, sR))
end
parts_hom(q::RK) = (q.w[end] in "pq" || top2(q)) ? q.hom[end-1:end] : q.hom[end:end]
"k(W1) (br = 1): W1 J on the element cut off by g, relative to W1; l (br = 2): W((s-y).) on the same element, W = the functional in N that belongs to the node y of g, relative to W"
function brk(Z, R, N3, f3, TM, JM, br); W1 = N3[:, 1]; br == 1 && return dot(W1, JM*Z.gl)/nv(W1); X = tmu(R, N3); a = sol(collect(tmu(X, X)), tmu(X, f3)); y = Z.yl; b = y-a[3]; cc = y*b-a[2]; W = N3[:, 3] .+ b .* N3[:, 2] .+ cc .* N3[:, 1]; dot(W, TM*Z.gl .- y .* Z.gl)/nv(W); end
"top stages: C from chain, Z from lower, v: homogeneous parameters and nodes"
function topst(q::RK{T}, C, Z, v::Vector{S}; L=nothing, nmax=1000) where {T,S}      # nmax: only the first nmax equations are needed
    nmax > 0 || return S[]
    p = q.p; c = p.c; E = q.E; e = q.e; m = q.m; D = e+1; TM, JM = mats(c, D); hs = parts_hom(q); pos = Ref(0); hn = Ref(0); ny = Ref(sum(hs)); hom() = (kh = hs[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); node() = v[ny[] += 1]; detail = L !== nothing; r = S[]; e0 = basis(zero(T), c.N, T)[1:D]
    R, A, sR, AR, AsR = Z.R, Z.A, Z.sR, Z.AR, Z.AsR; TB(k) = C.Q[:, 1:2k]
    if q.w[end] in "pq"                                           # first three top stages
        W1 = q.w[end] == 'q' ? mmu(TB(m-2), hom()) : mmu(kr(TB(m-2), Z.JY, E), hom()); if q.w[end] == 'q'; append!(r, tmu(Z.JY, W1) ./ nv(tmu(R, W1))); length(r) >= nmax && return r; end; s1 = nv(tmu(R, W1)); W1 = W1 ./ s1; K0 = cpl(AR, E, 1); ka = mmu(A, K0)[:, 1]; A5 = mmu(A, cpl(K0, E, size(A, 2)-1)); M5 = S.(tmu(R, A5)); lift(f) = mmu(A5, sol(M5, S.(f)))      # ka vanishes on R
        w1 = lift(tmu(sR, W1)) .+ node() .* ka; w2 = lift(tmu(sR, w1)) .+ node() .* ka; N3 = hcat(W1, w1, w2); f3 = tmu(sR, w2); if q.w[end] == 'q'                                        # k(W) = 0, then the functionals of A that kill J(element cut off by g) span a hyperplane B on R, and N and zN are in B: one equation is left
            push!(r, brk(Z, R, N3, f3, TM, JM, 1)); ga = tmu(A, JM*Z.gl); b0 = cpl(tmu(R, mmu(A, cpl(reshape(ga, length(ga), 1), E, length(ga)-1))) * cpl(reshape(cpl(reshape(unit(ga), length(ga), 1), E, length(ga)-1)'*K0[:, 1], :, 1), E, length(ga)-2), E, 1)
            append!(r, tmu(cpl(hcat(b0, tmu(R, N3)), E, size(R, 2)-4), f3) ./ nv(f3))
        else; append!(r, tmu(cpl(tmu(R, N3), E, size(R, 2)-3), f3) ./ nv(f3)); BR > 0 && push!(r, brk(Z, R, N3, f3, TM, JM, BR)); end; q.w[end] == 'q' && length(r) >= nmax && return r; detail && (BRV[] = (brk(Z, R, N3, f3, TM, JM, 1), brk(Z, R, N3, f3, TM, JM, 2), Z.yl)); be = hom(); g5 = be[1] .* w1 .+ be[2] .* w2; append!(r, tmu(annlo(S, e0, D, E, e, TB(m-1)), g5) ./ nv(g5)); q.w[end] == 'q' && length(r) >= nmax && return r; g6 = be[2] .* w1 .- be[1] .* w2; append!(r, tmu(C.V, g6) ./ nv(g6))
        detail && push!(L, (:eig, e, N3, R)); U = hcat(Z.JFb, kr(R, N3, E)); sz = [s1, nv(tmu(R, g5))/nv(g5)]; kt = m-3
    else                                                          # top triple
        Ws = q.w[end] == 'u' ? TB(m-1) : kr(TB(m-1), Z.JY, E); nw = size(Ws, 2)
        if TRI                                                    # n and W' together: the unit vector (n, W') in A x Ws for which ((z-rho)n - W' on R, n on V) is smallest; all its values are equations
            rho = node(); na, nr = size(AR); nV = size(C.V, 2); B = zeros(S, na+nw, nr+nV); B[1:na, 1:nr] = AsR .- rho .* AR; B[na+1:end, 1:nr] = -tmu(Ws, R); B[1:na, nr+1:end] = tmu(A, C.V); z = tls(B); f = tmu(B, z); append!(r, f); N = mmu(A, z[1:na]); W1 = mmu(Ws, z[na+1:end]); nn = nv(N); N = N ./ nn; W1 = W1 ./ nn; Nz = W1 .+ rho .* N
            if L !== nothing; push!(L, (:top, e, N, Nz, Z.F, rho)); w1 = z[na+1:end]; s1 = nv(tmu(R, mmu(Ws, w1))); push!(L, (:hom, unit(w1), na > nr ? unit(tmu(cpl(collect(hcat(collect((AsR .- rho .* AR)'), -(tmu(R, mmu(Ws, w1)) ./ s1))'), E, 2), [z[1:na]; s1])) : S[])); end
            U = hcat(Z.JFb, kr(R, hcat(N, Nz, TM'*Nz), E)); sz = [nv(tmu(Ws, W1)), nv(tmu(R, W1)), nv(tmu(R, N))]
        else
        W1 = mmu(Ws, hom()); o = tmu(R, W1); s1 = nv(o); if q.w[end] == 'u'; append!(r, tmu(Z.JY, W1) ./ s1); length(r) >= nmax && return r; end; W1 = W1 ./ s1; o = o ./ s1; rho = node(); B = collect((AsR .- rho .* AR)'); nr, na = size(B)
        if nr == na; a = sol(B, o); elseif nr > na; a, _ = fitc(B, o); append!(r, tmu(cpl(B, E, nr-na), o)); else; z = mmu(cpl(collect(hcat(B, -o)'), E, 2), hom()); a = z[1:na]; W1 = z[na+1] .* W1; end
        N = mmu(A, a); nn = nv(N); append!(r, tmu(C.V, N) ./ nn); N = N ./ nn; W1 = W1 ./ nn; Nz = W1 .+ rho .* N; detail && push!(L, (:top, e, N, Nz, Z.F, rho)); U = hcat(Z.JFb, kr(R, hcat(N, Nz, TM'*Nz), E)); sz = [s1, nv(tmu(R, W1)), nv(tmu(R, N))]
        end; kt = m-2
    end
    U = S.(U)
    LL = q.w[end] in "qu"; for k in kt:-1:(LL ? 3 : 2)
        length(r) >= nmax && return r; y = node()
        if FORM == "fit"; W, rk = fit(S.(C.Q[:, 2k]), S.(C.Q[:, 1:2k-1]), hcat(JM*U, TM*U .- y .* U)); s = sqrt(sum(abs2, tmu(U, W))+T(1e-20)); append!(r, rk .* dn(s)); push!(sz, s); W = W ./ nv(W)
        else; X = kr(TB(k), JM*U, E); M0 = tmu(X, U); M1 = tmu(X, TM*U); nB = sqrt(sum(abs2, M0)+sum(abs2, M1)); B = (M1 .- y .* M0) ./ nB; n, l = size(B); z = tls(B); f = tmu(B, z); append!(r, n == 1 || FORM == "tls" ? f : tmu(cpl(tmu(B, cpl(reshape(z, n, 1), E, n-1)), E, 3), f)); W = mmu(X, z); push!(sz, nv(tmu(U, W))); end
        detail && push!(L, (:single, e, W, y)); U = kr(U, reshape(W, D, 1), E)
    end
    length(r) >= nmax && return r
    if LL
        y1 = node(); x2 = C.x[2]; P2 = (Tri(c.JM)'*C.raw[3])[1:D]; p1 = (Tri(c.JM)'*C.raw[2])[1:D]; W2 = unit((x2-y1) .* P2 .+ p1); s = sqrt(sum(abs2, tmu(U, W2))+T(1e-20)); append!(r, tmu(U, JM'*W2) .* dn(s)); push!(sz, s, (x2-y1)*nv(P2)/nv(p1)); length(r) >= nmax && return r
        U2 = U; U = kr(U, reshape(W2, D, 1), E); P1 = C.P1; k1 = tmu(U, P1); sq = sqrt(sum(abs2, k1)+T(1e-20)); append!(r, tmu(U, JM'*P1) .* dn(sq)); length(r) >= nmax && return r; append!(r, (tmu(U, TM'*P1) .- y1 .* k1) .* dn(sq)); detail || return r
        G = kr(U, reshape(P1, D, 1), E); g1 = tmu(G, C.u1); g2 = tmu(G, C.u2); ng = sqrt(sum(abs2, g1)+sum(abs2, g2)); detail || return r      # psi_1 s J = 0 on G follows: psi_1 J s = psi_1 s J - psi_1 J J
        return (r=[C.r; r], d=C.d, m=C.mk, x=C.x, raw=C.raw, L=L, S6=Z.S6, S2=U, U2=U2, W2=W2, y1=y1, G=G, sizes=[sz; sq; ng; abs(g1[1]*g2[2]-g1[2]*g2[1])/ng^2])
    end
    P1 = C.P1; P1s = TM'*P1; P1s = unit(P1s .- dot(P1s, P1) .* P1); k1 = tmu(U, P1); k2 = tmu(U, P1s); sq = nv(k1); nd = sqrt(sum(abs2, k1)+sum(abs2, k2)); if REL; append!(r, tmu(U, unit(JM'*P1)) .* dn(sq)); push!(r, (k1[1]*k2[2]-k1[2]*k2[1])/(nd*sq)); else; append!(r, tmu(U, unit(JM'*P1))); push!(r, (k1[1]*k2[2]-k1[2]*k2[1])/nd); end; detail || return r
    f1 = mmu(U, [k1[2], -k1[1]]) ./ sq; gg = [dot(C.u1, f1), dot(C.u2, f1)]; (r=[C.r; r], d=C.d, m=C.mk, x=C.x, raw=C.raw, L=L, S6=Z.S6, S2=U, f1=f1, sizes=[sz; sq; nv(gg)])
end
function eqs(q::RK{T}, v::Vector{S}; detail=false, nmax=1000) where {T,S}; ic, il, it = parts(q); L = detail ? Any[] : nothing; C = chain(q, v[ic]); !detail && length(C.r) >= nmax && return C.r; Z = lower(q, v[il]; L=L); r = topst(q, C, Z, v[it]; L=L, nmax=detail ? 1000 : nmax-length(C.r)); detail ? r : [C.r; r]; end
"with TRI the homogeneous unknowns of the top triple are not used; this fills them in for redl.jl"
function fillhom(q::RK, v); (TRI && q.w[end] == 't') || return v; D = eqs(q, v; detail=true); h = [l for l in D.L if l[1] == :hom][1]; v = copy(v); n0 = 1+q.p.I+sum(q.hom); u = Float64.([h[2]; h[3]]); v[n0-length(u)+1:n0] = u; v; end
"Jacobian: chain unknowns with the free levels in double precision; unknowns of the free levels with the chain in double precision; the top unknowns fill the chunks"
struct QF{T}; q::RK{T}; n::Int; qd::Any; end                     # qd: the problem in double-double for the chain, or nothing
QF(q::RK{T}, n) where T = QF{T}(q, n, nothing)
                           # first n equations
(f::QF{T})(v) where T = Float64.(eqs(f.q, T.(v); nmax=f.n)[1:f.n])
struct JTag end
const CH = 10
toD(x::ForwardDiff.Dual{JTag,Float64,N}, T) where N = ForwardDiff.Dual{JTag,T,N}(T(ForwardDiff.value(x)), ForwardDiff.Partials(ntuple(i -> T(ForwardDiff.partials(x, i)), N))); toD(x::Float64, T) = T(x)
toF(x::ForwardDiff.Dual{JTag,V,N}) where {V,N} = ForwardDiff.Dual{JTag,Float64,N}(Float64(ForwardDiff.value(x)), ForwardDiff.Partials(ntuple(i -> Float64(ForwardDiff.partials(x, i)), N))); toF(x::AbstractFloat) = Float64(x)
chainp(q, qd, v) = qd === nothing ? chain(q, v) : (C = chain(qd, [toD(x, typeof(qd.p.mk[1])) for x in v]); (P1=toF.(C.P1), Q=toF.(C.Q), V=toF.(C.V), r=toF.(C.r)))
function jaco(f::QF{T}, v0::Vector{Float64}) where T
    q = f.q; v = T.(v0); on = one(T); ze = zero(T); ic, il, it = parts(q); nv0 = length(v); M = Matrix{Float64}(undef, 0, 0); C0 = chainp(q, f.qd, v[ic]); nm = f.n-length(C0.r); Z0 = nm > 0 ? lower(q, v[il]) : nothing; D = ForwardDiff.Dual{JTag,T,CH}; nc = length(C0.r); rest = copy(it); chunks = Vector{Vector{Int}}[]; res = nothing
    g1 = [ic[i:min(end, i+CH-1)] for i in 1:CH:length(ic)]; g2 = [il[i:min(end, i+CH-1)] for i in 1:CH:length(il)]
    for (kind, gg) in ((1, g1), (2, g2)), g in gg
        s = copy(g); while length(s) < CH && !isempty(rest); push!(s, popfirst!(rest)); end
        w = [D(x) for x in v]; for (k, i) in enumerate(s); w[i] = D(v[i], ForwardDiff.Partials(ntuple(j -> j == k ? on : ze, CH))); end
        C = kind == 1 ? chain(q, w[ic]) : C0; Z = kind == 2 && nm > 0 ? lower(q, w[il]) : Z0; r = topst(q, C, Z, w[it]; nmax=nm); res === nothing && (M = zeros(nc+length(r), nv0); res = 1)
        for (k, i) in enumerate(s); if kind == 1; for j in 1:nc; M[j, i] = ForwardDiff.partials(C.r[j], k); end; end; for j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    end
    while !isempty(rest); s = splice!(rest, 1:min(CH, length(rest))); w = [D(x) for x in v[it]]; for (k, i) in enumerate(s); w[findfirst(==(i), it)] = D(v[i], ForwardDiff.Partials(ntuple(j -> j == k ? on : ze, CH))); end; r = topst(q, C0, Z0, w; nmax=nm); for (k, i) in enumerate(s), j in eachindex(r); M[nc+j, i] = ForwardDiff.partials(r[j], k); end; end
    M[1:f.n, :]
end
"matrix K of multiplication by s on the span of the functionals N3 of a block E; its eigenvalues are the nodes"
eigK(c, l) = (n = size(l[3], 1); M0 = l[3]'*l[4]; M1 = l[3]'*(c.TM[1:n, 1:n]*l[4]); (M1*M0')/(M0*M0'))
"nodes of the blocks E in double precision"
enodes(q::RK, D) = reduce(vcat, [eigvals(Float64.(eigK(q.p.c, l))) for l in D.L if l[1] == :eig]; init=ComplexF64[])

"starting values for group g (popo.jl): first top stage = least singular vector of its conditions"
function initg(q::RK, v, g, rng); (g == 2 && q.w[end] in "qu") || return v; ic, il, it = parts(q); C = chain(q, v[ic]); Z = lower(q, v[il]); k = q.hom[end-(q.w[end] == 'q' ? 1 : 0)]; F = svd(tmu(Z.JY, C.Q[:, 1:k])*Diagonal(1.0 ./ [1 for _ in 1:k])); v = copy(v); v[it[1:k]] = F.V[:, end-(rand(rng) < .2)]; v; end

const ESEL = parse(Int, get(ENV, "ESEL", "1"))
"right eigenvector of the pencil (M1 - y M0) for the new eigenvalue number ESEL (without 0 and yl, sorted by real part); the eigenvalue is refined by two-sided Rayleigh quotients in the type of M0, so that derivatives and high precision are right"
function edrop(M0, M1, yl, nl)
    ev = eigvals(Float64.(val.(M1)), Float64.(val.(M0))); ev = ev[sortperm(abs.(ev))]; ev = ev[2:end]; ev = ev[sortperm(abs.(ev .- Float64(val(yl))))][2:end]; ev = ev[sortperm(real.(ev))]
    z = ev[ESEL]; abs(imag(z)) > 1e-12*(1+abs(z)) && throw(DomainError(z, "dropped node complex")); S = eltype(M0); la = S(real(z))
    for _ in 1:7; X = M1 .- la .* M0; u = nl(X); w = nl(permutedims(X)); la = dot(w, mmu(M1, u))/dot(w, mmu(M0, u)); end
    nl(M1 .- la .* M0)
end
