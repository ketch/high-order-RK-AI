# Reduced equations for e = 12 with 34 stages before the chain: openings of ../explicit20to22, orders 8, 9 (3), 10 (4), 11 (5), six top stages (NOTES.md, Section 5)
# unknowns: d, a, x_2..x_I, c (3 homogeneous), n2 (4 hom.), 22' (2 hom., node), n3 (3 hom.), 26' (node), 27' (2 hom., node), rho, y_3, y_2
include("red11.jl")
struct R12{T}; p::R60{T}; E::Matrix{Float64}; end
R12(T, op, K, mk) = (c = Ctx(T, 15); R12{T}(R60{T}(c, openingr(c, op), 12, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 20, 20)))
withmk(p::R12{T}, mk) where T = R12{T}(withmk(p.p, mk), p.E)
start(q::R12, rng) = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), randn(rng, 14), -.2 .+ 1.5rand(rng, 6))
"names of the unknowns"
names(q::R12) = [["d", "a"]; ["x$k" for k in 2:q.p.I]; ["c", "c", "c", "n2", "n2", "n2", "n2", "g22", "g22", "n3", "n3", "n3", "g27", "g27", "y22", "y26", "y27", "rho", "y3", "y2"]]
names(q::R11) = [["d", "a"]; ["x$k" for k in 2:q.p.I]; ["c", "c", "c", "n2", "n2", "n2", "n2", "g22", "g22", "y22", "rho", "y3", "y2"]]
"a stage with functional in Y, two parameters (g2 homogeneous, node y), for U(H-1) = E3 (dimension 3), U(H) = Y (dimension 8): the functional"
step2(Y, E3, y, g2, TM, JM, E) = Y*(compl(gs(Y'*hcat(JM*E3, TM*E3 .- y .* E3)), E[1:8, 11:12])*g2)
"S and JF: orthonormal bases of JF and of the rest of S"
split2(S7, F, JM, E) = (Q = gs(S7'*(JM*F)); (S7*Q, S7*compl(Q, E[1:7, 1:5])))
function eqs(q::R12{T}, v::Vector{S}; detail=false) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; I = p.I; e = 12; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); m = [v[2]; v[2] .* p.mk]; x = [S(T(X1)); v[3:1+I]]; raw = psis(c, 1/d, Wt{S}(d, m), x, e+1); r = S[]
    TM = c.TM[1:D, 1:D]; JM = c.JM[1:D, 1:D]; i = 1+I; cc = unit(v[i+1:i+3]); al = unit(v[i+4:i+7]); g22 = unit(v[i+8:i+9]); a3 = unit(v[i+10:i+12]); g27 = unit(v[i+13:i+14]); y22, y26, y27, rho, y3, y2 = v[i+15:i+20]; Id = Matrix{S}(LinearAlgebra.I, D, D); e0 = S.(basis(zero(T), c.N, T)[1:D])
    lo(j) = (f = copy(e0); f[j+2:D] .= zero(S); hcat(unit(f), Id[:, j+2:D])); co(L) = S.(L[1:D, :]); cut1(X, g) = kern(X, reshape(g, D, 1), E)                                  # lo(j): functionals whose kernel is sP_(j-1)
    JF, G3 = co(O.JF), co(O.G3); Rb = hcat(G3, co(O.Q3)*cc); S6 = hcat(JF, Rb)                                                                                       # U(9) after 16', 17', 18'
    A2 = kern(Id, hcat(lo(10), JM*S6), E); n2, n2b = pair(A2, A2'*Rb, A2'*(TM*Rb), al, E); E3 = hcat(JF, nullv(Rb, hcat(n2, n2b, TM'*n2b), E)); Y8 = kern(Id, hcat(lo(10), n2, n2b), E)      # U(9), U(10) after 19', 20', 21'
    g = step2(Y8, E3, y22, g22, TM, JM, E); F = cut1(E3, g); S7 = cut1(Y8, g); JF2, R5 = split2(S7, F, JM, E)                                                             # after 22'
    A3 = kern(Id, hcat(lo(11), JM*S7), E); M0 = A3'*R5; M1 = A3'*(TM*R5); k5 = compl(gs(collect(M0')), E[1:5, 14:14]); B3 = compl(gs(M1*k5), E[1:4, 15:17]); a = B3*a3; b, _ = fitc(collect(M0'), M1'*a); n3 = A3*a; n3b = A3*b          # n3 and z n3 in A3
    S4 = hcat(JF2, kern(R5, hcat(n3, n3b, TM'*n3b), E)); Y9 = kern(Id, hcat(lo(11), n3, n3b), E)                                                                          # U(10), U(11) after 23', 24', 25'
    h26 = nullv(Y9, hcat(JM*S4, TM*S4 .- y26 .* S4), E); E3b = cut1(S4, h26); Y8b = cut1(Y9, h26); h27 = step2(Y8b, E3b, y27, g27, TM, JM, E); Fb = cut1(E3b, h27); S7b = cut1(Y8b, h27); JFb, R = split2(S7b, Fb, JM, E)                  # after 26', 27'
    fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1); C3 = hcat(u1, u2, pJ(1)); C5 = hcat(C3, pk(2), pJ(2)); T8 = hcat(C5, pJ(3), pk(3), pJ(4))
    A = kern(Id, hcat(e0, JM*S7b), E); W4 = nullv(gs(T8), JM*S7b, E); o4 = R'*W4; s4 = nv(o4); W4 = W4 ./ s4; N = A*sol(collect((A'*(TM*R) .- rho .* (A'*R))'), o4 ./ s4); nn = nv(N)
    V2 = compl(gs(hcat(e0, T8, pk(4), pJ(5))), E[1:D, 12:13]); append!(r, (V2'*N) ./ nn); push!(r, (t = V2'*pk(5); w = V2'*pJ(6); (t[1]*w[2]-t[2]*w[1])/(nv(t)*nv(w)))); Nz = W4 .+ rho .* N; S4t = hcat(JFb, kern(R, hcat(N ./ nn, Nz, TM'*Nz), E))
    W3, r3 = fit(pJ(3), C5, hcat(JM*S4t, TM*S4t .- y3 .* S4t)); w3 = S4t'*W3; s3 = sqrt(sum(abs2, w3)+T(1e-20)); append!(r, r3 .* dn(s3)); S3 = cut1(S4t, W3)
    W2, r2 = fit(pJ(2), C3, hcat(JM*S3, TM*S3 .- y2 .* S3)); w2 = S3'*W2; s2 = sqrt(sum(abs2, w2)+T(1e-20)); append!(r, r2 .* dn(s2)); S2 = cut1(S3, W2)
    P1 = pJ(1); k1 = S2'*P1; sq = sqrt(sum(abs2, k1)+T(1e-20)); append!(r, ((JM*S2)'*P1) .* dn(sq)); f1 = S2*[k1[2], -k1[1]] ./ sq; gg = [dot(u1, f1), dot(u2, f1)]; push!(r, dot(u2, JM*f1)/nv(gg))
    detail ? (r=r, d=d, m=m, x=x, raw=raw, ys=[y22, y26, y27, rho, y3, y2], sizes=[s4, 1/nn, s3, s2, sq, nv(gg)], n2=n2, n2b=n2b, S6=S6, E3=E3, Y8=Y8, g22=g, F=F, S7=S7, n3=n3, n3b=n3b, S4=S4, Y9=Y9, h26=h26, h27=h27, E3b=E3b, Fb=Fb, S7b=S7b, N=N, Nz=Nz, W4=W4, W3=W3, W2=W2, S4t=S4t, S3=S3, S2=S2, f1=f1) : r
end
