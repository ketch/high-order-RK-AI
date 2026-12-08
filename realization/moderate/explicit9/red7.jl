# Order 23 with 60 stages (e = 10, 24 stages before the chain): the chain and the node y_2 are the only unknowns (NOTES.md, Section 2)
# unknowns: d, a, x_2..x_I, y_2; seven equations. F = <Ju, Jb>, G = U(9) after 16', 17', 18' without the element c.
# 1 psi_4, psi_5 J dependent on the polynomials killed by T(4); 2 W_2 in T(2) kills J^2 F, J(s-y_2)F; 3 psi_1 J J J f0 = 0, W_2(J f0) = 0; 4, 5 the element h (killed by W_3, W_3 s, W_3 J, W_2, W_2 s, W_2 J) satisfies psi_1 J J h = 0 and
# the dependence of psi_1 J, psi_1 J s on <J f0, h>; 6, 7 n'(h) = n'(sh) = 0 for n' in T(4) that kills J(G + <h>) and is independent of W_3
include("redk.jl")
struct R7{T}; p::R60{T}; E::Matrix{Float64}; fm::Bool; end                          # fm: the marks are unknowns, too (only for tests)
R7(T, op, K, mk; fm=false) = (c = Ctx(T, 13); R7{T}(R60{T}(c, openingr(c, op), 10, K, K-length(mk), T.(mk), randn(MersenneTwister(5), 20, 12), op), randn(MersenneTwister(9), 30, 40), fm))
withmk(q::R7{T}, mk) where T = R7{T}(withmk(q.p, mk), q.E, q.fm)
start(q::R7, rng) = (v = vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, q.p.I-1), -.2+1.5rand(rng)); q.fm ? [v; q.p.mk .+ .05 .* randn(rng, length(q.p.mk))] : v)
cosv(f, g) = dot(f, g)/(nv(f)*nv(g))
"unit vector c with B c as small as possible (B: 2 x 2), in closed form"
function small2(B); a = B[1, 1]^2+B[2, 1]^2; b = B[1, 2]^2+B[2, 2]^2; h = B[1, 1]*B[1, 2]+B[2, 1]*B[2, 2]; z = sqrt((a-b)^2+4h^2); C = (a-b)/z; s = 2h/z; if C >= 0; k = sqrt((1+C)/2); [-s/(2k), k]; else; k = sqrt((1-C)/2); s >= 0 ? [-k, s/(2k)] : [k, -s/(2k)]; end; end
function eqs(q::R7{T}, v::Vector{S}; detail=false) where {T,S}
    p = q.p; c = p.c; O = p.O; E = q.E; I = p.I; e = 10; D = e+1; d = v[1]; .2 < val(d) < 4 || throw(DomainError(val(d), "d")); mk = q.fm ? [v[2]; v[2] .* v[3+I:end]] : [v[2]; v[2] .* S.(p.mk)]; x = [S(T(X1)); v[3:1+I]]; y2 = v[2+I]; raw = psis(c, 1/d, Wt{S}(d, mk), x, e+1); r = S[]
    TM = Tri(c.TM[1:D, 1:D]); JM = Tri(c.JM[1:D, 1:D]); e0 = unit(S.(basis(zero(T), c.N, T)[1:D])); co(L) = S.(L[1:D, :]); F = co(O.F2); JF = co(O.JF); G3 = co(O.G3); Q3 = co(O.Q3)
    fu(w) = unit(w[1:D]); pk(k) = fu(raw[k+1]); pJ(k) = fu(c.JM'*raw[k+1]); u1 = pk(1); u2 = (c.TM'*raw[2])[1:D]; u2 = unit(u2 .- dot(u1, u2) .* u1)
    T4 = hcat(u1, u2, pJ(1), pJ(2)); T6 = gs(hcat(u1, u2, pJ(1), pk(2), pJ(2), pJ(3))); T8 = gs(hcat(T6, pk(3), pJ(4))); V2 = cpl(hcat(e0, T8), E, 2); a = V2'*pk(4); b = V2'*pJ(5); push!(r, (a[1]*b[2]-a[2]*b[1])/(nv(a)*nv(b)))
    JG = gs(hcat(JM*JF, JM*G3)); W3 = T6*cpl(T6'*JG, E, 1)[:, 1]                                         # W_3: T(3), kills JG
    J1 = gs(JM*F); X = kr(gs(T4), gs(JM*J1), E); sF = JM*(TM*F); B1 = sF'*X; B0 = (JM*F)'*X; B = B1 .- y2 .* B0; cw = small2(B); W2 = X*cw; nB = sqrt(sum(abs2, B1)+sum(abs2, B0)); push!(r, (B[1, 1]*B[2, 2]-B[1, 2]*B[2, 1])/nB/nv(B*[cw[2], -cw[1]]))
    g = (JM*F)'*W2; g = g ./ nv(g); Jf0 = unit(JM*(F*[-g[2], g[1]])); P1 = pJ(1); J2 = JM*Jf0; push!(r, cosv(P1, J2))
    U9 = hcat(JF, G3, Q3); Y = U9*cpl(reshape(U9'*Jf0, 8, 1), E, 7); W3 = unit(W3); tr(w) = hcat(w, unit(TM'*w), unit(JM'*w)); C = Y'*hcat(tr(W3), tr(W2)); h = Y*cpl(gs(C), E, 1)[:, 1]
    P2 = unit(JM'*P1); P1s = unit(TM'*(P1) .- dot(TM'*P1, P1) .* P1); push!(r, dot(P2, h)); a1, a2 = dot(P1, Jf0), dot(P1s, Jf0); b1, b2 = dot(P1, h), dot(P1s, h); push!(r, (a1*b2-a2*b1)/(sqrt(a1^2+a2^2)))        # P1s: psi_1 J(s .) without its component along P1
    nn = T8*cpl(T8'*hcat(JG, JM*h, W3), E, 1)[:, 1]; push!(r, dot(nn, h)); push!(r, dot(unit(TM'*nn), h))
    detail || return r
    hG = h .- hcat(JF, G3)*(hcat(JF, G3)'*h); c9 = unit(hG); M = hcat(G3'*(TM'*W3), -(G3'*nn), -(G3'*W3)); z = sol(M, -(G3'*(TM'*nn))); t, rho, k1 = z; N = nn .+ t .* W3; k = k1-rho*t; s = nv(N); N = N ./ s; Nz = rho .* N .+ (k/s) .* W3
    sg = sqrt(b1^2+b2^2); f1 = unit(b1 .* Jf0 .- a1 .* h); U = gs(hcat(Jf0, h)); L = Any[(:top, e, N, Nz, F, rho), (:single, e, W2, y2)]
    (r=r, d=d, m=mk, x=x, raw=raw, L=L, S6=hcat(JF, G3, c9), S2=U, f1=f1, h=h, c9=c9, rho=rho, y2=y2, W3=W3, W2=W2, nn=nn, sizes=[nv(hG), nv(hcat(JF, G3)'*W3), nv(V2'*pk(4)), nv(V2'*pJ(5)), nB, nv((JM*F)'*W2), sqrt(a1^2+a2^2), sg, nv(G3'*N), nv(G3'*W3), svdvals(Float64.(val.(C)))[end]])
end
