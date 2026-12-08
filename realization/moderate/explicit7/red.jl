# Reduced equations for second parts with the openings of ../explicit20to22 and a tight top level (NOTES.md, Section 2).
# State after 16', 17', 18': U(8) = F2 = <Ju, Jb>, U(9) = S6 = G5 + <c>, G5 = <Ju, Jb, J^2 u, sJu, J^2 b>, c in U0(9)/G5 (two parameters). U(j) = sP_(j-1) for j >= 10.
# e = 10 (24 stages before the chain): unknowns d, a, x_2..x_6, c (3 homogeneous), rho, y_2
include("game.jl"); include("walk.jl"); include("prim.jl"); include("lmg.jl")
struct Wt{S}; d::S; m::Vector{S}; end
@inline function (w::Wt)(y); t = 1-w.d*y; z = t; for a in w.m; z *= t-a; end; z; end
"data of the openings: v0 and b = (s^2 - P s + M) v0 in powers of s"
function opdata(T, k)
    t = read("data/openings.json", String); B = split(t, "\"fam\"")[2:end][k]; g(n) = parse(T, match(Regex("\"$n\": *\"([^\"]*)\""), B)[1]); v0 = parse.(T, [m[1] for m in eachmatch(r"\"([^\"]*)\"", match(r"\"v0\": *\[([^\]]*)\]", B)[1])]); v0, g("P"), g("M")
end
function orthcols(L::Vector{Vector{T}}, tol) where T; Q = Vector{T}[]; for u in L; n0 = norm(u); for _ in 1:3, l in Q; u = u .- dot(l, u) .* l; end; n = norm(u); n > tol*n0 && push!(Q, u ./ n); end; Q; end
pad(a, n) = [a; zeros(eltype(a), n-length(a))]
hc(L) = reduce(hcat, L)
"fixed data of an opening in the orthonormal basis: U7, U8, U9 and G5, JF2, the rest of G5, the quotient U9/G5"
function opening(c::Ctx{T}, op) where T
    N = c.N; mon = zeros(T, N+1, N+1); x = zeros(T, N+1); x[1] = sqrt(T(12//10)); for k in 0:N; mon[:, k+1] = x; x = c.TM*x; end; for k in 0:N, j in k+2:N+1; mon[j, k+1] = 0; end; pol(a) = mon[:, 1:length(a)]*a
    v0, P, M = opdata(T, op); JJ(a) = [zero(T); [a[i]/i for i in eachindex(a)]]; sh(a) = [zero(T); a]; u = JJ(JJ(v0)); b = pad(sh(sh(v0)), 8) .- P .* pad(sh(v0), 8) .+ M .* pad(v0, 8); tol = T == Float64 ? 1e-9 : T(10)^-60; O(L) = orthcols(pol.(L), tol)
    S7 = O([u, b]); S8 = O([u, sh(u), JJ(u), b, sh(b)]); L9 = [u, sh(u), sh(sh(u)), JJ(u), sh(JJ(u)), JJ(JJ(u)), b, sh(b), sh(sh(b))]; S9 = O(L9)
    F2 = O([JJ(u), JJ(b)]); JF = O([JJ(JJ(u)), JJ(JJ(b))]); G = O([JJ(JJ(u)), JJ(JJ(b)), JJ(u), JJ(b), sh(JJ(u)), sh(JJ(b))]); A = O([JJ(JJ(u)), JJ(JJ(b)), JJ(u), JJ(b), sh(JJ(u)), sh(JJ(b)), L9...])
    @assert (length(S7), length(S8), length(S9), length(F2), length(JF), length(G), length(A)) == (2, 5, 8, 2, 2, 5, 8) length.((S7, S8, S9, F2, JF, G, A))
    (S7=hc(S7), S8=hc(S8), S9=hc(S9), F2=hc(F2), JF=hc(JF), G3=hc(G[3:5]), Q3=hc(A[6:8]))
end
"double precision: the openings are computed with 300 bits and rounded"
openingr(c::Ctx{Float64}, op) = setprecision(() -> map(M -> Float64.(M), opening(Ctx(BigFloat, c.N), op)), 300)
openingr(c::Ctx, op) = opening(c, op)
"orthonormal columns from M (two passes)"
function gs(M::Matrix{S}) where S
    Q = copy(M); m, n = size(Q); for k in 1:n; for _ in 1:2, j in 1:k-1; s = zero(S); @inbounds for i in 1:m; s += Q[i, j]*Q[i, k]; end; @inbounds for i in 1:m; Q[i, k] -= s*Q[i, j]; end; end; s = zero(S); @inbounds for i in 1:m; s += Q[i, k]^2; end; s = 1/sqrt(s); @inbounds for i in 1:m; Q[i, k] *= s; end; end; Q
end
"orthonormal basis of the orthogonal complement of the orthonormal columns Q, from the fixed columns E"
function compl(Q::Matrix{S}, E) where S; n = size(Q, 2); gs(hcat(Q, S.(E)))[:, n+1:end]; end
"small linear system (Gaussian elimination with partial pivoting), any number type"
function sol(A::Matrix{S}, b::Vector{S}) where S
    A = copy(A); b = copy(b); n = length(b); for k in 1:n; p = k; for i in k+1:n; abs(val(A[i, k])) > abs(val(A[p, k])) && (p = i); end; if p != k; for j in k:n; A[k, j], A[p, j] = A[p, j], A[k, j]; end; b[k], b[p] = b[p], b[k]; end; val(A[k, k]) == 0 && throw(SingularException(k)); for i in k+1:n; f = A[i, k]/A[k, k]; for j in k+1:n; A[i, j] -= f*A[k, j]; end; b[i] -= f*b[k]; end; end
    for k in n:-1:1; s = b[k]; for j in k+1:n; s -= A[k, j]*b[j]; end; b[k] = s/A[k, k]; end; b
end
"functional main + sum c_i oth_i that minimizes its values on the columns P; returns the functional and the remaining values"
function fit(main::Vector{S}, oth::Matrix{S}, P::Matrix{S}) where S; n = size(oth, 2); m = size(P, 2); b = P'*main; M = P'*oth; R = Matrix{S}(undef, n, n); a = Vector{S}(undef, n); lsq!(a, M, b, m, n, R); main .+ oth*a, b; end
nv(x) = sqrt(sum(abs2, x)); unit(x) = x ./ nv(x)
"element of the span of the columns of B (orthonormal) killed by the functionals F (one less than the columns of B), by projection of a fixed vector"
function last1(B::Matrix{S}, F::Matrix{S}) where S; M = B'*F; Q = gs(M); n = size(B, 2); E = reshape(S.([.83, -.61, .47, .95, -.36, .72][1:n]), n, 1); w = compl(Q, E)[:, 1]; B*w; end
struct R60{T}; c::Ctx{T}; O; e::Int; K::Int; I::Int; mk::Vector{T}; E::Matrix{Float64}; op::Int; end
R60(T, op, K, mk) = (c = Ctx(T, 13); R60{T}(c, openingr(c, op), 10, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op))
withmk(p::R60{T}, mk) where T = R60{T}(p.c, p.O, p.e, p.K, p.K-length(mk), T.(mk), p.E, p.op)
start(p::R60, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, p.I-1), randn(rng, 3), -.3+1.6rand(rng), -.2+1.5rand(rng))
const X1 = .37
function eqs(p::R60{T}, v::Vector{S}; detail=false) where {T,S}
    c = p.c; e = 10; I = p.I; D = e+1; TM = c.TM; JM = c.JM; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, m), x, e+1); r = S[]; D1 = 1:D; O = p.O
    pk(k) = unit(raw[k+1][D1]); pJ(k) = unit((JM'*raw[k+1])[D1]); p1, p1s = raw[2][D1], (TM'*raw[2])[D1]; p1s = p1s .- (dot(p1, p1s)/dot(p1, p1)) .* p1
    cc = unit(v[I+2:I+4]); rho, y2 = v[I+5], v[I+6]; c9 = O.Q3*cc; e0 = reshape(unit(S.(basis(zero(T), c.N, T)[D1])), D, 1)
    T6 = hcat(unit(p1), unit(p1s), pJ(1), pk(2), pJ(2), pJ(3)); T8 = hcat(T6, pk(3), pJ(4)); V2 = compl(gs(hcat(e0, T8)), p.E[D1, 1:2])
    a = V2'*pk(4); b = V2'*pJ(5); push!(r, (a[1]*b[2]-a[2]*b[1])/(nv(a)*nv(b)))
    S6 = hcat(S.(O.JF), S.(O.G3), c9); Rb = hcat(S.(O.G3), c9); JS = gs((JM*S6)[D1, :]); W3, r2 = fit(T6[:, 6], T6[:, 1:5], JS); s = W3'*Rb[D1, :]; n3 = nv(s); append!(r, r2 ./ n3); W3 = W3 ./ n3
    A = compl(hcat(e0, gs(JS .- e0*(e0'*JS))), p.E[D1, 3:6]); sR = (TM*Rb)[D1, :]; A0 = A'*Rb[D1, :]; A1 = A'*sR; w3 = Rb[D1, :]'*W3; al = sol(collect((A1 .- rho .* A0)'), w3); N = unit(al); nn = nv(al); N = A*N; append!(r, V2'*N)          # n = al.A, (z-rho) n = W3
    N2 = W3 ./ nn .+ rho .* N; h = last1(Rb, vcat(hcat(N, N2, TM[D1, D1]'*N2 .* 1), zeros(S, c.N+1-D, 3))); S3 = hcat(S.(O.JF), h)
    t4 = hcat(unit(p1), unit(p1s), pJ(1)); JS3 = (JM*S3)[D1, :]; W2, r5 = fit(pJ(2), t4, hcat(JS3, (TM*S3 .- y2 .* S3)[D1, :])); w2 = S3[D1, :]'*W2; n2 = sqrt(sum(abs2, w2)+T(1e-20)); append!(r, r5 ./ n2)
    S2 = S3*compl(reshape(w2 ./ n2, 3, 1), p.E[1:3, 8:9]); P1 = pJ(1); q = S2[D1, :]'*P1; nq = sqrt(sum(abs2, q)+T(1e-20)); append!(r, (P1'*(JM*S2)[D1, :])[:] ./ nq); f1 = S2*[q[2], -q[1]] ./ nq
    u1 = unit(p1); u2 = unit(p1s); g = [dot(u1, f1[D1]), dot(u2, f1[D1])]; push!(r, dot(u2, (JM*f1)[D1])/nv(g))
    detail ? (r=r, d=d, m=m, x=x, raw=raw, V2=V2, S6=S6, c9=c9, W3=W3, N=N, N2=N2, A=A, S3=S3, W2=W2, S2=S2, f1=f1, rho=rho, y2=y2, n3=n3, nn=nn, n2=n2, nq=nq, ng=nv(g)) : r
end
