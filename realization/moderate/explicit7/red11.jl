# Reduced equations for e = 11 with 29 stages before the chain: openings of ../explicit20to22, orders 8, 9 (3), 10 (4), six top stages (NOTES.md, Section 4)
# unknowns: d, a, x_2..x_I, c (3 homogeneous), n2 (4 homogeneous), the stage of order 10 after the second triple (2 homogeneous, node), rho, y_3, y_2
include("red.jl")
struct R11{T}; p::R60{T}; E::Matrix{Float64}; end
R11(T, op, K, mk) = (c = Ctx(T, 14); R11{T}(R60{T}(c, openingr(c, op), 11, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 20, 20)))
withmk(p::R11{T}, mk) where T = R11{T}(withmk(p.p, mk), p.E)
start(q::R11, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, 9), -.2 .+ 1.5rand(rng, 4))
"element of the span of the orthonormal columns X killed by the functionals Z (one less than the columns of X)"
nullv(X, Z, E) = X*compl(gs(X'*Z), E[1:size(X, 2), 20:20])[:, 1]
"subspace of the span of the orthonormal columns X killed by the columns Z"
kern(X, Z, E) = (k = size(Z, 2); n = size(X, 2); X*compl(gs(X'*Z), E[1:n, 1:n-k]))
"""second triple: A0 (A on R, 4 x 4) has rank 3: one more element psi0 of R is in JS6, and one functional n0 in A vanishes on S6 (NOTES.md, Section 2).
n2 = a.A with a A1 in the row space of A0 (three-dimensional), zn2 = particular solution + t n0; al = (three coordinates of n2, t), homogeneous"""
function pair(A, A0, A1, al, E); k = compl(gs(A0'*E[1:4, 1:3]), E[1:4, 4:4]); Q = gs(A0*E[1:4, 5:7]); l = compl(Q, E[1:4, 8:8]); a = compl(gs(A1*k), E[1:4, 9:11])*al[1:3]; b, _ = fitc(A0'*Q, A1'*a); A*a, A*(Q*b .+ al[4] .* l[:, 1]); end
function eqs(q::R11{T}, v::Vector{S}; detail=false) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; I = p.I; e = 11; D = e+1; M = c.N+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, m), x, e+1); r = S[]
    TM = c.TM[1:D, 1:D]; JM = c.JM[1:D, 1:D]; i = 1+I; cc = unit(v[i+1:i+3]); al = unit(v[i+4:i+7]); g2 = unit(v[i+8:i+9]); y, rho, y3, y2 = v[i+10:i+13]; e0 = unit(S.(basis(zero(T), c.N, T)[1:D])); top = zeros(S, D, 1); top[D] = 1
    co(L) = S.(L[1:D, :]); JF, G3 = co(O.JF), co(O.G3); c9 = co(O.Q3)*cc; Rb = hcat(G3, c9); S6 = hcat(JF, Rb); e10 = [e0[1:D-1]; zero(S)]; e10 = unit(e10)
    A2 = kern(Matrix{S}(LinearAlgebra.I, D, D), hcat(e10, top, JM*S6), E); A0 = A2'*Rb; A1 = A2'*(TM*Rb); n2, n2b = pair(A2, A0, A1, al, E); E3 = hcat(JF, nullv(Rb, hcat(n2, n2b, TM'*n2b), E))                          # U(9)
    Y8 = kern(Matrix{S}(LinearAlgebra.I, D, D), hcat(e10, top, n2, n2b), E); C = Y8'*hcat(JM*E3, TM*E3 .- y .* E3); g = Y8*(compl(gs(C), E[1:8, 11:12])*g2); F = kern(E3, reshape(g, D, 1), E); S7 = kern(Y8, reshape(g, D, 1), E)        # U(9), U(10)
    Q = gs(S7'*(JM*F)); JF2 = S7*Q; R5 = S7*compl(Q, E[1:7, 1:5]); A = kern(Matrix{S}(LinearAlgebra.I, D, D), hcat(e0, JM*S7), E)
    fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); B3 = hcat(u1, u2, pJ(1)); B5 = hcat(B3, pk(2), pJ(2)); T8 = hcat(B5, pJ(3), pk(3), pJ(4))
    W4 = nullv(gs(T8), JM*S7, E); o4 = R5'*W4; s4 = nv(o4); W4 = W4 ./ s4; o4 = o4 ./ s4; B = (A'*(TM*R5) .- rho .* (A'*R5))'; a, r1 = fitc(collect(B), o4); append!(r, r1); N = A*a; nn = nv(N)
    V = compl(gs(hcat(e0, T8, pk(4), pJ(5))), E[1:D, 13:13])[:, 1]; push!(r, dot(N, V)/nn); Nz = W4 .+ rho .* N; S4 = hcat(JF2, kern(R5, hcat(N ./ nn, Nz, TM'*Nz), E))
    W3, r3 = fit(pJ(3), B5, hcat(JM*S4, TM*S4 .- y3 .* S4)); w3 = S4'*W3; s3 = sqrt(sum(abs2, w3)+T(1e-20)); append!(r, r3 .* dn(s3)); S3 = kern(S4, reshape(W3, D, 1), E)
    W2, r2 = fit(pJ(2), B3, hcat(JM*S3, TM*S3 .- y2 .* S3)); w2 = S3'*W2; s2 = sqrt(sum(abs2, w2)+T(1e-20)); append!(r, r2 .* dn(s2)); S2 = kern(S3, reshape(W2, D, 1), E)
    P1 = pJ(1); k1 = S2'*P1; sq = sqrt(sum(abs2, k1)+T(1e-20)); append!(r, ((JM*S2)'*P1) .* dn(sq)); f1 = S2*[k1[2], -k1[1]] ./ sq; gg = [dot(u1, f1), dot(u2, f1)]; push!(r, dot(u2, JM*f1)/nv(gg))
    detail ? (r=r, d=d, m=m, x=x, rho=rho, y=y, y3=y3, y2=y2, sizes=[s4, 1/nn, s3, s2, sq, nv(gg)], raw=raw, S6=S6, n2=n2, n2b=n2b, g=g, F=F, S7=S7, N=N, Nz=Nz, W4=W4, W3=W3, W2=W2, S4=S4, S3=S3, S2=S2, f1=f1) : r
end
"1/s, but at least 1: a functional whose coefficients grow without bound is not a zero (NOTES.md, Section 5)"
dn(s) = sqrt(1/s^2+1)
"least squares for B a = b: a and the remaining part of B a - b"
function fitc(B::Matrix{S}, b::Vector{S}) where S; m, n = size(B); a = Vector{S}(undef, n); w = -b; lsq!(a, B, w, m, n, Matrix{S}(undef, n, n)); a, w; end
