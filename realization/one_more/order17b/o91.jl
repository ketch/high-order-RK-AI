# Left part of type (9,1): Z = 2..10 and 11 except one live stage, one live defect t of degree 7.  31 stages (left 14, right 17 reflected stages).  See NOTES.md.
# Visible unknowns v[1:9] = x, xi = x/d, z1/d, w1/d, w3, c, D, w', w'' (the last two in units of c); hidden h[1:6] = r2, r3, x6/c, x8/c, x10/c, th.
include("o16.jl"); include("lm.jl")
der1(f::Vector{T}) where T = T[f[i+1]*i for i in 1:length(f)-1]
"opening in units of d: polynomials Psi, H0 and numbers (NOTES.md, Section 3)"
function opening(xi::T, z1::T, W1::T) where T
    o = one(T); z = zero(T); k = xi*(xi-1)*(4xi-5)/(6xi^2-15xi+10); a = k^3*(6k^2-15k+10); Q = pmul(T[z,z,o], pmul(T[-xi,o], T[-xi,o]))
    tm(i) = (p = zeros(T, 5+i); p[i+1:end] = Q; p); nu7(f) = ev(f, k)-a*ev(f, o); la = T[nu7(der1(tm(i))) for i in 0:2]; mu = T[ev(Jp(tm(i)), xi) for i in 0:2]
    pc = T[la[2]*mu[3]-la[3]*mu[2], la[3]*mu[1]-la[1]*mu[3], la[1]*mu[2]-la[2]*mu[1]]; pc = pc/maximum(abs.(val.(pc))); e1 = pc[3]/7; e0 = -pc[1]/(3xi)
    s = gsolve(T[la[1] la[2]; la[2] la[3]], reshape(T[la[3]*e1, la[2]*e0*xi-la[3]*(e0-e1*xi)], 2, 1)); b0, b1, b2 = s[1], s[2], -e1
    Ph = T[-z1*b0, -e0*xi+b0-z1*b1, e0-e1*xi+b1-z1*b2]; Cu = T[z, -e0*xi, e0-e1*xi, e1]        # H0 = Q Cu, Psi = Q Ph
    ka = -ev(Cu, W1)/ev(Ph, W1); be = -(ev(der1(Cu), W1)+ka*ev(der1(Ph), W1))/ev(Ph, W1); C3 = e1+be*Ph[3]; C2 = e0-e1*xi+ka*Ph[3]+be*(Ph[2]-W1*Ph[3]); W2 = -C2/C3-2W1
    Psi = pmul(Q, Ph); JP = Jp(Psi); n0 = ev(JP, xi); E2 = JP-pad(sh(Psi, W1), 8); E1 = pmul(Q, pmul(pmul(T[-W1,o], T[-W1,o]), T[-W2,o])); om = -ev(der1(E2), W2)/ev(der1(E1), W2); F = (E2+om*E1)/n0
    (k=k, a=a, Q=Q, Ph=Ph, Cu=Cu, ka=ka, be=be, W2=W2, Psi=Psi, F=F, pc=pc, Pb=T[b0,b1,b2], t1=ev(JP,W1)/n0, t2=ev(E2,W2)/n0)
end
"live nodes x, w1, w2, w3 and t"
function left91(u::Vector{T}) where T
    x, xi, z1, W1, w3 = u; d = x/xi; O = opening(xi, z1, W1); nod = T[x, W1*d, O.W2*d, w3]; t = T[one(T), O.t1, O.t2, ev(O.F, w3/d)]
    for k in 6:2:length(u); push!(nod, u[k]); push!(t, u[k+1]); end
    nod, t, O
end
function U7t(nod::Vector{T}, t) where T; z = zero(T); U7(T[nod[1]; nod[1]; nod[2:end]], T[one(T); z; t[2:end]], T[z; one(T); zeros(T, length(t)-1)]); end
"R = <om, J om, s om, (s-w')(s-w'')v0>"
function right31(r::Vector{T}) where T; c, D, w1, w2 = r; v0, om = vom(D); [sc(om, c), sc(Jp(om), c), sc(T[0;om], c), sc(sh(sh(v0, w1), w2), c)]; end
function join31(v::Vector{T}) where T
    nod, t, O = left91(v[1:5]); L = U7t(nod, t); length(L) == 4 || throw(SingularException(4)); R = right31(v[6:9]); R = [g/maximum(abs(val(a)) for a in g) for g in R]
    P0 = T[pair(g, l) for g in R, l in L]; PJ = T[pair(Jp(g), l) for g in R, l in L]; PT = T[pair(g, l)-pair(T[0;g], l) for g in R, l in L]; s = gsolve(P0, hcat(PJ, PT)); j = s[:,1:4]; m = s[:,5:8]; o = P0[1,:]
    q = vec(val.(o)'*val.(j)^3); (nod, t, O), Join{T}(L, j, m, 0, argmax(abs.(q))), o
end
"nine equations: j nilpotent; j and m triangular in the flag of j, with the row of om and a column as generators"
function eq31(v::Vector{T}) where T
    _, G, o = join31(v); j, m = 10*G.j, G.m; j2 = j*j; j3 = j2*j; c1 = [q == G.k ? one(T) : zero(T) for q in 1:4]; C = [c1, j*c1, j2*c1, j3*c1]; r2 = j2'*o; r3 = j3'*o; a = dot(r3, c1); m2 = m'*r2; m3 = m'*r3
    T[tr(j), tr(j2), tr(j3), tr(j2*j2), dot(m2, C[3])/a, dot(m2, C[4])/a, dot(m3, C[2])/a, dot(m3, C[3])/a, dot(m3, C[4])/a]
end
"columns (functionals of 14'..17') and nodes of the four middle stages, first from the right"
function mids(G::Join{T}, o) where T
    j, m = G.j, G.m; n = size(j, 1); c1 = [q == G.k ? one(T) : zero(T) for q in 1:n]; C = [c1]; R = [o]; for i in 2:n; push!(C, j*C[end]); push!(R, j'*R[end]); end; C = C[n:-1:1]
    C, T[dot(R[i], m*C[i])/dot(R[i], C[i]) for i in 1:n]
end
function allnodes(v); (nod, t, O), G, o = join31(v); C, mu = mids(G, o); [nod; mu; 1 .- v[6]*[1; v[8:9]]], mu, t; end
