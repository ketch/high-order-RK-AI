# redr2.jl with a SEED of order q (even) instead of an opening (NOTES.md, Section 2): words that begin with S. S: a level that is completed by single stages. "SSSTt", e = q/2+7: R0 = 40, 46, 52 for q = 12, 14, 16. q = 0: openings, as in redr2.jl
# (redq.jl of ../explicit9 with c' as the only parameter of the first two triples: NOTES.md, Section 2)
# (redp.jl in three parts - chain, free levels, top stages - with a Jacobian that uses them separately; products written as loops)
# (redk.jl of ../explicit8 with other equations for the same zeros and the same unknowns: the W_k are unit vectors in T(k), all equations are angles; NOTES.md, Section 3)
# Reduced equations for second parts with the openings of ../explicit20to22 and a tight top level; the levels from 10 on are given by a word (NOTES.md, Section 5):
# T: triple (the last stage of order H-1 and the first two of order H; dim U(H-2) = 2 before it); E: no such last stage, three stages of order H with special nodes (dim A = dim R); P: the same with three free nodes (dim A = dim R + 1);
# t: the triple at the beginning of the top level. Between these blocks free stages of order H until dim U(H-1) = 2. "t": e = 11; "Tt": e = 12 (E7); "TTt", "TTTt": e = 13, 14 with 40, 46 stages; "TEt": e = 13 with 39; "TEPt": e = 14 with 45; "TEPTt": e = 15 with 52.
# p: top level that begins with two elements left in U(e-2) and dim A = dim R + 1: the first three top stages span N, a space of functionals in A that is invariant under multiplication by s on R, with W_(m-2) in T(m-2), dim (N and T(m-1)) = 2, N in T(m). "TEp": e = 13 with 39 stages, seven top stages, w = 6.
# State between the blocks: U = U(H-1), Y = U(H), orthonormal columns. F = U(H-2), S = U(H-1), Z = U(H) before a block, A = functionals on Z that kill JS, R = S/JF.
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
struct RK{T}; p::R60{T}; E::Matrix{Float64}; w::String; e::Int; m::Int; hom::Vector{Int}; ny::Int; q::Int; SR::Vector{Matrix{T}}; end       # SR[j]: orthonormal basis of the functionals f(0), f(1), moments of order >= j on P_j
"dimension of U(j) after the opening (j >= 10) or after the seed"
uz(q::Int, j) = q == 0 ? j : j <= q ? 2j-1-q : j
uz(q::RK, j) = uz(q.q, j); ue(q::RK) = uz(q.q, q.e)
"e, m = nW-1, sizes of the homogeneous groups, number of nodes"
function layout(w, q=0)
    h = q == 0 ? [6] : Int[]; fT = true; a, b, H, ny, m = q == 0 ? (3, 8, 10, 0, 0) : (1, 3, q÷2+2, 0, 0)
    for ch in w
        if ch == 'S'; while a > 0; b-2a > 0 || error("no parameter"); push!(h, b-2a); ny += 1; a -= 1; b -= 1; end; H += 1; a, b = b, uz(q, H); continue; end
        while a > 2; b-2a > 0 || error("no parameter"); push!(h, b-2a); ny += 1; a -= 1; b -= 1; end
        H += 1; z = uz(q, H); A, R = z-b, b-2
        if ch == 'T'; R-1 <= A <= R || error("T"); push!(h, q > 0 && fT && A == R-1 ? 2A-R+1 : 2A-R); fT = false; a, b = b-3, z-2
        elseif ch == 'E'; A == R || error("E"); a, b = b-3, z-3
        elseif ch == 'P'; A == R+1 || error("P"); ny += 3; a, b = b-3, z-3
        elseif ch == 'p'; A == R+1 || error("p"); m = b-1; push!(h, b-6, 2); ny += 2+m-4
        else; m = b-2; push!(h, b-6); A == R+1 && push!(h, 2); R-1 <= A <= R+1 || error("t"); ny += 1+m-3; end
    end
    H, m, h, ny                                                   # H = e
end
"op: number of an opening, or the order of a seed (>= 8)"
function RK(T, op, w, K, mk); q = op >= 8 ? op : 0; L = layout(w, q); e = L[1]; c = Ctx(T, e+3); RK{T}(R60{T}(c, openingr(c, q == 0 ? op : 5), e, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 30, 40), w, L..., q, seedrows(T, q, e)); end
"computed with 300 bits"
seedrows(T, q, e) = setprecision(300) do; c = Ctx(BigFloat, e+3); [begin F = [basis(big(0.0), c.N, BigFloat)]; if q > 0; j <= q && push!(F, basis(big(1.0), c.N, BigFloat)); for i in 0:q-1-j; push!(F, integral(c, big(1.0), y -> y^i)); end; end; nf = min(length(F), j+1); T.(gs(reduce(hcat, [f[1:j+1] for f in F[1:nf]]))) end for j in 1:e+1]; end
withmk(q::RK{T}, mk) where T = RK{T}(withmk(q.p, mk), q.E, q.w, q.e, q.m, q.hom, q.ny, q.q, q.SR)
start(q::RK, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, sum(q.hom)), -.2 .+ 1.5rand(rng, q.ny))     # nodes of the free stages, rho, y_(m-2), .., y_2
names(q::RK) = (t = q.w[end] == 't'; n = q.m-3-(t ? 0 : 1); [["d", "a"]; ["x$k" for k in 2:q.p.I]; fill("h", sum(q.hom)); ["yf$k" for k in 1:q.ny-n-(t ? 1 : 2)]; (t ? ["rho"] : ["t1", "t2"]); ["y$k" for k in n+1:-1:2]])
"(ind: independent ones only) numbers of equations up to the end of each group: chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J"
function groups(q::RK; ind=false); ee = ue(q); k = ee-2q.m; t = q.w[end] == 't'; b = t ? q.m+2 : q.m+1; g = k > 1 ? [k*(k-1)÷2] : Int[]; l = isempty(g) ? 0 : g[end]; push!(g, t ? (TRI && !ind ? l+(b-2)+k : TRI ? l+k+(b-2)-(ee-b)-(q.m-4)+1 : l+k+max(0, 2b-2-ee)) : l+(b-5)+(k+2)+k); for k in q.m-(t ? 2 : 3):-1:2; push!(g, g[end]+(ind ? 3 : nrow(k))); end; push!(g, g[end]+2); push!(g, g[end]+1); g; end
# REL=1: the last three equations are divided by the size of psi_1 J on the last two elements of U(e-1), so that this size cannot go to 0
# equations for W_k: proj: z.X is the smallest vector, three independent equations; tls: all k+1 values of z.X; fit: W_k = psi_k J + .., least squares on all 2(k+1) conditions (red12.jl), divided by the size of W_k on U. tls and fit contain dependent equations
const REL = get(ENV, "REL", "1") == "1"
const TRI = get(ENV, "TRI", "0") == "1"
const FORM = get(ENV, "FORM", "fit"); nrow(k) = FORM == "proj" ? 3 : FORM == "tls" ? k+1 : 2(k+1)
"unknowns of the chain, of the free levels, of the top stages"
function parts(q::RK); nh = length(q.hom); nt = (q.w[end] == 'p' || top2(q)) ? 2 : 1; hl = sum(q.hom[1:nh-nt]); h = sum(q.hom); n0 = 1+q.p.I; nty = q.w[end] == 't' ? 1+q.m-3 : 2+q.m-4; nl = q.ny-nty; collect(1:n0), [n0+1:n0+hl; n0+h+1:n0+h+nl], [n0+hl+1:n0+h; n0+h+nl+1:n0+h+q.ny]; end
"does the top triple have two homogeneous groups (dim A = dim R + 1)?"
top2(q::RK) = q.w[end] == 't' && ue(q) == 2q.m+3
mats(c, D) = (Tri(c.TM[1:D, 1:D]), Tri(c.JM[1:D, 1:D]))
"elements of U(j) after the opening or seed killed by Z; R0: basis of the rows of the seed"
function annlo(S, SR, D, E, j, Z); R0 = SR[j]; k = size(Z, 2); n0 = size(R0, 2); B = zeros(S, D, j+1-n0-k); X = Matrix{S}(undef, j+1, k+n0); @inbounds for i in 1:j+1; for l in 1:n0; X[i, l] = R0[i, l]; end; for l in 1:k; X[i, l+n0] = Z[i, l]; end; end; B[1:j+1, :] = cpl(X, E, j+1-n0-k); B; end
"chain: orthonormal basis Q of T(m), its first 2k columns span T(k); V: killed by T(m)"
function chain(q::RK{T}, v::Vector{S}) where {T,S}
    p = q.p; c = p.c; I = p.I; e = q.e; m = q.m; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); mk = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); r = S[]; JT = Tri(c.JM)'; mv = m+ue(q)-2m
    pk = [unit(raw[k+1][1:D]) for k in 1:max(m, mv-2)]; pJ = [unit((JT*raw[k+1])[1:D]) for k in 1:max(m, mv-1)]; u1 = pk[1]; u2 = (Tri(c.TM)'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); B = Matrix{S}(undef, D, 2m); B[:, 1] = u1; B[:, 2] = u2; B[:, 3] = pJ[1]; B[:, 4] = pJ[2]; for k in 3:m; B[:, 2k-1] = pk[k-1]; B[:, 2k] = pJ[k]; end; Q = gs(B)
    V = annlo(S, q.SR, D, q.E, e, Q); V1 = V; for k in m:mv-2; V1 = kr(V1, reshape(pk[k], D, 1), q.E); append!(r, tmu(V1, pJ[k+1]) ./ nv(tmu(V, pJ[k+1]))); end
    (d=d, mk=mk, x=x, raw=raw, u1=u1, u2=u2, P1=pJ[1], Q=Q, V=V, r=r)
end
"free levels: v = homogeneous parameters and nodes in the order of use; state before the top level"
function lower(q::RK{T}, v::Vector{S}; L=nothing) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; e = q.e; D = e+1; TM, JM = mats(c, D); nh = length(q.hom)-length(parts_hom(q)); pos = Ref(0); hn = Ref(0); ny = Ref(sum(q.hom[1:nh])); hom() = (kh = q.hom[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); node() = v[ny[] += 1]
    co(X) = X[1:D, :]; an(j, Z) = annlo(S, q.SR, D, E, j, Z); detail = L !== nothing; yl = zero(S)
    if q.q > 0; H = q.q÷2+2; U = S.(an(H-1, zeros(T, D, 0))); Y = S.(an(H, zeros(T, D, 0))); S6 = U
    else; JF, G3 = co(O.JF), co(O.G3); G6 = hcat(G3, co(O.Q3)); c1 = mmu(G6, hom()); U = hcat(S.(JF), c1); Y = gs(hcat(S.(JM*JF), S.(JM*G3), c1, JM*c1, TM*c1)); H = 10; S6 = U      # U(9) = JF + <c'>, U(10) = J(F + sF + JF) + <c', Jc', sc'>
    if detail                                                     # c, n2 and zn2 of redq.jl
        Rb = hcat(S.(G3), unit(mmu(co(O.Q3), tmu(co(O.Q3), c1)))); S6 = hcat(S.(JF), Rb); A2 = an(10, JM*S6); pr(a) = pair(A2, tmu(A2, Rb), tmu(A2, TM*Rb), a, E); B4 = [pr(S[i == j for i in 1:4]) for j in 1:4]; sc1 = TM*c1; Mc = S[i == 1 ? dot(B4[j][1], c1) : i == 2 ? dot(B4[j][2], c1) : dot(B4[j][2], sc1) for i in 1:3, j in 1:4]; al = cpl(collect(Mc'), E, 1)[:, 1]; n2, n2b = pr(al); push!(L, (:triple, 10, n2, n2b, S.(co(O.F2))))
    end
    end
    hT = q.q > 0 ? q.q÷2+1+findfirst(==('T'), q.w*"T")+1 : 0
    for ch in q.w
        while size(U, 2) > (ch == 'S' ? 0 : 2); y = node(); yl = y; C = tmu(Y, hcat(JM*U, TM*U .- y .* U)); g = mmu(Y, mmu(cpl(C, E, size(Y, 2)-size(C, 2)), hom())); G = reshape(g, D, 1); detail && push!(L, (:single, H, g, y)); U = size(U, 2) == 1 ? zeros(S, D, 0) : kr(U, G, E); Y = kr(Y, G, E); end
        H += 1; if ch == 'S'; U = Y; Y = an(H, zeros(T, D, 0)); continue; end; ch in "tp" && break
        Q = gs(tmu(Y, JM*U)); JF2 = mmu(Y, Q); R = mmu(Y, cpl(Q, E, size(Y, 2)-2)); A = an(H, JM*Y); M0 = tmu(A, R); M1 = tmu(A, TM*R); na, nr = size(M0)
        if ch == 'T'
            if q.q > 0 && H == hT                                     # first triple after a seed: A has rank nr-2 on R (NOTES.md, Section 2)
                n0 = cpl(mmu(M0, E[1:nr, 1:na-1]), E, 1); P3 = cpl(n0, E, na-1); K2 = cpl(tmu(M0, E[1:na, 5:3+na]), E, nr-na+1); N3 = cpl(mmu(M1, mmu(K2, E[1:nr-na+1, 1:1])), E, na-1); h4 = hom(); a = mmu(N3, h4[1:na-1]); b3, _ = fitc(tmu(M0, P3), tmu(M1, a)); b = mmu(P3, b3) .+ h4[na] .* n0[:, 1]
            elseif na == nr; a = hom(); b = sol(collect(M0'), tmu(M1, a))
            else; a = mmu(cpl(mmu(M1, cpl(collect(M0'), E, nr-na)), E, 2na-nr), hom()); b, _ = fitc(collect(M0'), tmu(M1, a)); end
            n = mmu(A, a); nz = mmu(A, b); detail && push!(L, (:triple, H, n, nz, U)); U = hcat(JF2, kr(R, hcat(n, nz, TM'*nz), E)); Y = an(H, hcat(n, nz))
        else
            if ch == 'E'; nl(M) = cpl(tmu(M, E[1:na, 1:na-1]), E, 1); N3 = mmu(A, cpl(hcat(mmu(M0, nl(M1)), mmu(M0, nl(M1 .- yl .* M0))), E, na-2)); na == 5 || error("E: only three new nodes"); detail && push!(L, (:eig, H, N3, R))     # without the eigenvalues 0 and yl
            else; ys = [node() for _ in 1:3]; N3 = reduce(hcat, [mmu(A, cpl(M1 .- y .* M0, E, 1)) for y in ys]); detail && append!(L, [(:single, H, N3[:, k], ys[k]) for k in 1:3]); end
            U = hcat(JF2, kr(R, N3, E)); Y = an(H, N3)
        end
    end
    JY = JM*Y; Q = gs(tmu(Y, JM*U)); R = mmu(Y, cpl(Q, E, size(Y, 2)-2)); A = an(e, JY); sR = TM*R; (S6=S6, F=U, JY=JY, JFb=mmu(Y, Q), R=R, A=A, sR=sR, AR=tmu(A, R), AsR=tmu(A, sR))
end
parts_hom(q::RK) = (q.w[end] == 'p' || top2(q)) ? q.hom[end-1:end] : q.hom[end:end]
"top stages: C from chain, Z from lower, v: homogeneous parameters and nodes"
function topst(q::RK{T}, C, Z, v::Vector{S}; L=nothing, nmax=1000) where {T,S}      # nmax: only the first nmax equations are needed
    nmax > 0 || return S[]
    p = q.p; c = p.c; E = q.E; e = q.e; m = q.m; D = e+1; TM, JM = mats(c, D); hs = parts_hom(q); pos = Ref(0); hn = Ref(0); ny = Ref(sum(hs)); hom() = (kh = hs[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); node() = v[ny[] += 1]; detail = L !== nothing; r = S[]
    R, A, sR, AR, AsR = Z.R, Z.A, Z.sR, Z.AR, Z.AsR; TB(k) = C.Q[:, 1:2k]
    if q.w[end] == 'p'                                            # first three top stages
        W1 = mmu(kr(TB(m-2), Z.JY, E), hom()); s1 = nv(tmu(R, W1)); W1 = W1 ./ s1; K0 = cpl(AR, E, 1); ka = mmu(A, K0)[:, 1]; A5 = mmu(A, cpl(K0, E, size(A, 2)-1)); M5 = S.(tmu(R, A5)); lift(f) = mmu(A5, sol(M5, S.(f)))      # ka vanishes on R
        w1 = lift(tmu(sR, W1)) .+ node() .* ka; w2 = lift(tmu(sR, w1)) .+ node() .* ka; N3 = hcat(W1, w1, w2); f3 = tmu(sR, w2); append!(r, tmu(cpl(tmu(R, N3), E, size(R, 2)-3), f3) ./ nv(f3)); be = hom(); g5 = be[1] .* w1 .+ be[2] .* w2; append!(r, tmu(annlo(S, q.SR, D, E, e, TB(m-1)), g5) ./ nv(g5)); g6 = be[2] .* w1 .- be[1] .* w2; append!(r, tmu(C.V, g6) ./ nv(g6))
        detail && push!(L, (:eig, e, N3, R)); U = hcat(Z.JFb, kr(R, N3, E)); sz = [s1, nv(tmu(R, g5))/nv(g5)]; kt = m-3
    else                                                          # top triple
        Ws = kr(TB(m-1), Z.JY, E); nw = size(Ws, 2)
        if TRI                                                    # n and W' together: the unit vector (n, W') in A x Ws for which ((z-rho)n - W' on R, n on V) is smallest; all its values are equations
            rho = node(); na, nr = size(AR); nV = size(C.V, 2); B = zeros(S, na+nw, nr+nV); B[1:na, 1:nr] = AsR .- rho .* AR; B[na+1:end, 1:nr] = -tmu(Ws, R); B[1:na, nr+1:end] = tmu(A, C.V); z = tls(B); f = tmu(B, z); append!(r, f); N = mmu(A, z[1:na]); W1 = mmu(Ws, z[na+1:end]); nn = nv(N); N = N ./ nn; W1 = W1 ./ nn; Nz = W1 .+ rho .* N
            if L !== nothing; push!(L, (:top, e, N, Nz, Z.F, rho)); w1 = z[na+1:end]; s1 = nv(tmu(R, mmu(Ws, w1))); push!(L, (:hom, unit(w1), na > nr ? unit(tmu(cpl(collect(hcat(collect((AsR .- rho .* AR)'), -(tmu(R, mmu(Ws, w1)) ./ s1))'), E, 2), [z[1:na]; s1])) : S[])); end
            U = hcat(Z.JFb, kr(R, hcat(N, Nz, TM'*Nz), E)); sz = [nv(tmu(Ws, W1)), nv(tmu(R, W1)), nv(tmu(R, N))]
        else
        W1 = mmu(Ws, hom()); o = tmu(R, W1); s1 = nv(o); W1 = W1 ./ s1; o = o ./ s1; rho = node(); B = collect((AsR .- rho .* AR)'); nr, na = size(B)
        if nr == na; a = sol(B, o); elseif nr > na; a, _ = fitc(B, o); append!(r, tmu(cpl(B, E, nr-na), o)); else; z = mmu(cpl(collect(hcat(B, -o)'), E, 2), hom()); a = z[1:na]; W1 = z[na+1] .* W1; end
        N = mmu(A, a); nn = nv(N); append!(r, tmu(C.V, N) ./ nn); N = N ./ nn; W1 = W1 ./ nn; Nz = W1 .+ rho .* N; detail && push!(L, (:top, e, N, Nz, Z.F, rho)); U = hcat(Z.JFb, kr(R, hcat(N, Nz, TM'*Nz), E)); sz = [s1, nv(tmu(R, W1)), nv(tmu(R, N))]
        end; kt = m-2
    end
    U = S.(U)
    for k in kt:-1:2
        length(r) >= nmax && return r; y = node()
        if FORM == "fit"; W, rk = fit(S.(C.Q[:, 2k]), S.(C.Q[:, 1:2k-1]), hcat(JM*U, TM*U .- y .* U)); s = sqrt(sum(abs2, tmu(U, W))+T(1e-20)); append!(r, rk .* dn(s)); push!(sz, s); W = W ./ nv(W)
        else; X = kr(TB(k), JM*U, E); M0 = tmu(X, U); M1 = tmu(X, TM*U); nB = sqrt(sum(abs2, M0)+sum(abs2, M1)); B = (M1 .- y .* M0) ./ nB; n, l = size(B); z = tls(B); f = tmu(B, z); append!(r, n == 1 || FORM == "tls" ? f : tmu(cpl(tmu(B, cpl(reshape(z, n, 1), E, n-1)), E, 3), f)); W = mmu(X, z); push!(sz, nv(tmu(U, W))); end
        detail && push!(L, (:single, e, W, y)); U = kr(U, reshape(W, D, 1), E)
    end
    length(r) >= nmax && return r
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
