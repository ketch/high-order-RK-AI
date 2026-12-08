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
struct RK{T}; p::R60{T}; E::Matrix{Float64}; w::String; e::Int; m::Int; hom::Vector{Int}; ny::Int; end
"e, m = nW-1, sizes of the homogeneous groups, number of nodes"
function layout(w)
    h = [3, 4]; a, b, H, ny, m = 3, 8, 10, 0, 0
    for ch in w
        while a > 2; b-2a > 0 || error("no parameter"); push!(h, b-2a); ny += 1; a -= 1; b -= 1; end
        H += 1; A, R = H-b, b-2
        if ch == 'T'; R-1 <= A <= R || error("T"); push!(h, 2A-R); a, b = b-3, H-2
        elseif ch == 'E'; A == R || error("E"); a, b = b-3, H-3
        elseif ch == 'P'; A == R+1 || error("P"); ny += 3; a, b = b-3, H-3
        elseif ch == 'p'; A == R+1 || error("p"); m = b-1; push!(h, b-6, 2); ny += 2+m-4
        else; m = b-2; push!(h, b-6); A == R+1 && push!(h, 2); R-1 <= A <= R+1 || error("t"); ny += 1+m-3; end
    end
    H, m, h, ny                                                   # H = e
end
RK(T, op, w, K, mk) = (L = layout(w); e = L[1]; c = Ctx(T, e+3); RK{T}(R60{T}(c, openingr(c, op), e, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 30, 40), w, L...))
withmk(q::RK{T}, mk) where T = RK{T}(withmk(q.p, mk), q.E, q.w, q.e, q.m, q.hom, q.ny)
start(q::RK, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, sum(q.hom)), -.2 .+ 1.5rand(rng, q.ny))     # nodes of the free stages, rho, y_(m-2), .., y_2
names(q::RK) = (t = q.w[end] == 't'; n = q.m-3-(t ? 0 : 1); [["d", "a"]; ["x$k" for k in 2:q.p.I]; fill("h", sum(q.hom)); ["yf$k" for k in 1:q.ny-n-(t ? 1 : 2)]; (t ? ["rho"] : ["t1", "t2"]); ["y$k" for k in n+1:-1:2]])
"numbers of equations up to the end of each group: chain; n; W_(m-2); ..; W_2; psi_1 J J; psi_0 J"
function groups(q::RK); k = q.e-2q.m; t = q.w[end] == 't'; b = t ? q.m+2 : q.m+1; g = k > 1 ? [k*(k-1)÷2] : Int[]; l = isempty(g) ? 0 : g[end]; push!(g, t ? l+k+max(0, 2b-2-q.e) : l+(b-5)+(k+2)+k); for _ in q.m-(t ? 2 : 3):-1:2; push!(g, g[end]+3); end; push!(g, g[end]+2); push!(g, g[end]+1); g; end
function eqs(q::RK{T}, v::Vector{S}; detail=false) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; I = p.I; e = q.e; m = q.m; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); mk = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); r = S[]
    TM = Tri(c.TM[1:D, 1:D]); JM = Tri(c.JM[1:D, 1:D]); e0 = S.(basis(zero(T), c.N, T)[1:D]); pos = Ref(1+I); hn = Ref(0); hom() = (kh = q.hom[hn[] += 1]; ah = v[pos[]+1:pos[]+kh]; pos[] += kh; unit(ah)); ny = Ref(1+I+sum(q.hom)); node() = v[ny[] += 1]
    co(L) = S.(L[1:D, :]); L = Any[]; annlo(j, Z) = (Bh = zeros(S, D, j-size(Z, 2)); Bh[1:j+1, :] = cpl(hcat(e0[1:j+1], Z[1:j+1, :]), E, j-size(Z, 2)); Bh)        # annlo: elements of sP_(j-1) killed by Z
    # chain and top functionals
    fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); C3 = hcat(u1, u2, pJ(1)); Ck(k) = reduce(hcat, [[C3]; [hcat(pk(i), pJ(i)) for i in 2:k-1]]); Tk(k) = hcat(Ck(k), pJ(k))
    V = annlo(e, Tk(m)); V1 = V; for k in m:e-m-2; V1 = kr(V1, reshape(pk(k), D, 1), E); append!(r, V1'*pJ(k+1)); end       # psi_(k+1) J on the elements of U(e) that are left after psi_k
    # free levels
    JF, G3 = co(O.JF), co(O.G3); Rb = hcat(G3, co(O.Q3)*hom()); S6 = hcat(JF, Rb)                                      # U(9) after 16', 17', 18'
    A2 = annlo(10, JM*S6); n2, n2b = pair(A2, A2'*Rb, A2'*(TM*Rb), hom(), E); U = hcat(JF, kr(Rb, hcat(n2, n2b, TM'*n2b), E)); Y = annlo(10, hcat(n2, n2b)); H = 10; yl = zero(S); detail && push!(L, (:triple, 10, n2, n2b, co(O.F2)))      # U(9), U(10) after 19', 20', 21'
    for ch in q.w
        while size(U, 2) > 2; y = node(); yl = y; C = Y'*hcat(JM*U, TM*U .- y .* U); g = Y*(cpl(C, E, size(Y, 2)-size(C, 2))*hom()); G = reshape(g, D, 1); detail && push!(L, (:single, H, g, y)); U = kr(U, G, E); Y = kr(Y, G, E); end
        H += 1; ch in "tp" && break
        Q = gs(Y'*(JM*U)); JF2 = Y*Q; R = Y*cpl(Q, E, size(Y, 2)-2); A = annlo(H, JM*Y); M0 = A'*R; M1 = A'*(TM*R); na, nr = size(M0)
        if ch == 'T'
            if na == nr; a = hom(); b = sol(collect(M0'), M1'*a)
            else; a = cpl(M1*cpl(collect(M0'), E, nr-na), E, 2na-nr)*hom(); b, _ = fitc(collect(M0'), M1'*a); end
            n = A*a; nz = A*b; detail && push!(L, (:triple, H, n, nz, U)); U = hcat(JF2, kr(R, hcat(n, nz, TM'*nz), E)); Y = annlo(H, hcat(n, nz))
        else
            if ch == 'E'; nl(M) = cpl(collect(M')*S.(E[1:na, 1:na-1]), E, 1); N3 = A*cpl(hcat(M0*nl(M1), M0*nl(M1 .- yl .* M0)), E, na-2); na == 5 || error("E: only three new nodes"); detail && push!(L, (:eig, H, N3, R))     # without the eigenvalues 0 and yl
            else; ys = [node() for _ in 1:3]; N3 = reduce(hcat, [A*cpl(M1 .- y .* M0, E, 1) for y in ys]); detail && append!(L, [(:single, H, N3[:, k], ys[k]) for k in 1:3]); end
            U = hcat(JF2, kr(R, N3, E)); Y = annlo(H, N3)
        end
    end
    F = U; Q = gs(Y'*(JM*F)); JFb = Y*Q; R = Y*cpl(Q, E, size(Y, 2)-2); A = annlo(e, JM*Y)
    if q.w[end] == 'p'                                            # first three top stages
        W1 = kr(gs(Tk(m-2)), JM*Y, E)*hom(); s1 = nv(R'*W1); W1 = W1 ./ s1; K0 = cpl(A'*R, E, 1); ka = (A*K0)[:, 1]; A5 = A*cpl(K0, E, size(A, 2)-1); M5 = collect((A5'*R)'); sR = TM*R; lift(f) = A5*sol(M5, f)      # ka vanishes on R
        w1 = lift(sR'*W1) .+ node() .* ka; w2 = lift(sR'*w1) .+ node() .* ka; N3 = hcat(W1, w1, w2); f3 = sR'*w2; append!(r, (cpl(R'*N3, E, size(R, 2)-3)'*f3) ./ nv(f3)); be = hom(); g5 = be[1] .* w1 .+ be[2] .* w2; append!(r, (annlo(e, Tk(m-1))'*g5) ./ nv(g5)); g6 = be[2] .* w1 .- be[1] .* w2; append!(r, (V'*g6) ./ nv(g6))
        detail && push!(L, (:eig, e, N3, R)); U = hcat(JFb, kr(R, N3, E)); sz = [s1, nv(R'*g5)/nv(g5)]; kt = m-3
    else                                                          # top triple
        W1 = kr(gs(Tk(m-1)), JM*Y, E)*hom(); o = R'*W1; s1 = nv(o); W1 = W1 ./ s1; o = o ./ s1; rho = node(); B = collect((A'*(TM*R) .- rho .* (A'*R))'); nr, na = size(B)
        if nr == na; a = sol(B, o); elseif nr > na; a, _ = fitc(B, o); append!(r, cpl(B, E, nr-na)'*o); else; z = cpl(collect(hcat(B, -o)'), E, 2)*hom(); a = z[1:na]; W1 = z[na+1] .* W1; end
        N = A*a; nn = nv(N); append!(r, (V'*N) ./ nn); N = N ./ nn; W1 = W1 ./ nn; Nz = W1 .+ rho .* N; detail && push!(L, (:top, e, N, Nz, F, rho)); U = hcat(JFb, kr(R, hcat(N, Nz, TM'*Nz), E)); sz = [s1, nv(R'*W1), nv(R'*N)]
        kt = m-2
    end
    for k in kt:-1:2; y = node(); W, rk = fitn(pJ(k), Ck(k), hcat(JM*U, TM*U .- y .* U)); wk = U'*W; s = sqrt(sum(abs2, wk)+T(1e-20)); append!(r, rk .* dn(s)); push!(sz, s); detail && push!(L, (:single, e, W, y)); U = kr(U, reshape(W, D, 1), E); end
    P1 = pJ(1); k1 = U'*P1; sq = sqrt(sum(abs2, k1)+T(1e-20)); append!(r, ((JM*U)'*P1) .* dn(sq)); f1 = U*[k1[2], -k1[1]] ./ sq; gg = [dot(u1, f1), dot(u2, f1)]; push!(r, dot(u2, JM*f1)/nv(gg))
    detail ? (r=r, d=d, m=mk, x=x, raw=raw, L=L, S6=S6, S2=U, f1=f1, sizes=[sz; sq; nv(gg)]) : r
end
"matrix K of multiplication by s on the span of the functionals N3 of a block E; its eigenvalues are the nodes"
eigK(c, l) = (n = size(l[3], 1); M0 = l[3]'*l[4]; M1 = l[3]'*(c.TM[1:n, 1:n]*l[4]); (M1*M0')/(M0*M0'))
"nodes of the blocks E in double precision"
enodes(q::RK, D) = reduce(vcat, [eigvals(Float64.(eigK(q.p.c, l))) for l in D.L if l[1] == :eig]; init=ComplexF64[])
