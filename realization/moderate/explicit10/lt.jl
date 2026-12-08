# Lifted equations for the word t (e = 11): functionals, polynomials and nodes are all unknowns; every equation is a product of few factors (NOTES.md, Section 2)
include("redq.jl"); include("dd.jl")
struct LT{T}; q::RK{T}; F::Matrix{T}; JF::Matrix{T}; J2F::Matrix{T}; r::Vector{T}; al::Vector{T}; U9::Matrix{T}; end
"relation r.(sa) = al.a + be.(Ja) for the basis a of F = <Ju, Jb>"
function relF(F, TM, JM); M = hcat(TM*F, -F, -(JM*F)); s = svd(Float64.(M)); z = eltype(F).(s.V[:, 6]); A = M'*M; for _ in 1:4; z = (A+eltype(F)(1e-12)*LinearAlgebra.I) \ z; z = z ./ norm(z); end; z, norm(M*z); end
function LT(T, op, K, mk; w="t"); q = RK(T, op, w, K, mk); c = q.p.c; D = q.e+1; TM = c.TM[1:D, 1:D]; JM = c.JM[1:D, 1:D]; F = q.p.O.F2[1:D, :]; z, d = relF(F, TM, JM); z = z ./ norm(z[1:2]); LT{T}(q, F, JM*F, JM*(JM*F), z[1:2], z[3:4], hcat(q.p.O.JF, q.p.O.G3, q.p.O.Q3)[1:D, :]); end
withmk(P::LT{T}, mk) where T = LT{T}(withmk(P.q, mk), P.F, P.JF, P.J2F, P.r, P.al, P.U9)
# unknowns: chain 1+I; y, y3, y2, rho; c 8; W3 6; W2 4; n 10; W4 8; k; l1 5; l2 5
nun(P::LT) = 1+P.q.p.I+4+8+6+4+10+8+1+10
function start(P::LT, rng); I = P.q.p.I; vcat(.45+.8rand(rng), .3+.65rand(rng), -.1 .+ 1.5rand(rng, I-1), -.2 .+ 1.5rand(rng, 4), .4 .* randn(rng, 8+6+4+10+8+1+10)); end
const WD = parse(Float64, get(ENV, "WD", "1"))
dn2(s) = sqrt((1/(s^2+1e-12)+1)/2)
function eqs(P::LT{T}, v::Vector{S}; detail=false) where {T,S}
    q = P.q; c = q.p.c; D = q.e+1; I = q.p.I; TM, JM = mats(c, D); C = chain(q, v[1:1+I]); Q = C.Q; i = Ref(1+I); nx(k) = (a = v[i[]+1:i[]+k]; i[] += k; a); y, y3, y2, rho = nx(4); cc = unit(nx(8)); w3 = unit(nx(6)); w2 = unit(nx(4)); nn = unit(nx(10)); w4 = unit(nx(8)); kk = nx(1)[1]; l1 = nx(5); l2 = nx(5)
    c1 = P.U9*cc; Jc = JM*c1; nJ = nv(Jc); Jc = Jc ./ nJ; sc = TM*c1; W3 = Q[:, 1:6]*w3; W2 = Q[:, 1:4]*w2; N = Q[:, 1:10]*nn; W4 = Q[:, 1:8]*w4
    qq = P.al .- y .* P.r; qq = unit(qq); ph = unit(P.JF*qq); Jph = unit(P.J2F*qq); qp = [-qq[2], qq[1]]; rp = [-P.r[2], P.r[1]]; a2 = P.JF*rp; p2 = unit(TM*a2 .- y .* a2); p3 = unit(P.J2F*qp); L = hcat(ph, p2, p3, Jph)
    h1 = c1 .+ L*l1[1:4] .+ l1[5] .* Jc; h2 = sc .+ L*l2[1:4] .+ l2[5] .* Jc; h1 = h1; n1 = nv(h1); n2 = nv(h2); h1 = h1 ./ n1; h2 = h2 ./ n2; H = hcat(h1, h2); sH = TM*H; JH = JM*H; r = S[]
    JS = JM*hcat(L, c1, Jc, sc); R3 = L[:, 1:3]; a = tmu(R3, N); b = tmu(R3, W4); ss = tmu(TM*R3, N); s4 = nv(b); sn = nv(a)
    app(x, d) = append!(r, x .* d); d4 = dn2(s4); dN = dn2(sn)*dn2(2nv(nn[9:10])); app(tmu(JS, W4), d4); app(tmu(H, W4), d4); app(tmu(sH, W4), d4); app(tmu(JS, N), dN); app(tmu(H, N), dN); app(tmu(sH, N), dN); app(ss .- rho .* a .- kk .* b, dN)
    s3 = dot(W3, Jph); d3 = dn2(s3); sJ = TM*Jph; JJp = JM*Jph; app([dot(W3, JJp), dot(W3, sJ)-y3*s3, dot(W3, Jc)], d3); sJc = TM*Jc; JJc = JM*Jc; app([dot(W3, JJc), dot(W3, sJc)], d3); app(tmu(H, W3), d3); app(tmu(sH, W3), d3); app(tmu(JH, W3), d3)
    s2 = dot(W2, Jc); d2 = dn2(s2); app([dot(W2, JJc), dot(W2, sJc)-y2*s2], d2); app(tmu(H, W2), d2); app(tmu(sH, W2), d2); app(tmu(JH, W2), d2)
    P1 = C.P1; P2 = unit(JM'*P1); P1s = TM'*P1; P1s = unit(P1s .- dot(P1s, P1) .* P1); append!(r, tmu(H, P2)); k1 = tmu(H, P1); k2 = tmu(H, P1s); push!(r, (k1[1]*k2[2]-k1[2]*k2[1])/sqrt(sum(abs2, k1)+sum(abs2, k2)))
    detail ? (r=r, C=C, y=y, y3=y3, y2=y2, rho=rho, c1=c1, W3=W3, W2=W2, N=N, W4=W4, kk=kk, H=H, sizes=[s4, sn, nv(nn[9:10]), s3, s2, kk, nv(cpl(H, nothing, D-2)'*hcat(h1,h2)), n1, n2]) : r
end
