# live2.jl: live system for a general four-dimensional space La (= L_4) of polynomials in t: NOTES.md, Section 3.  Needs live.jl (pol.jl, elim.jl, live39.jl).
# phi(f) = B(om,f), psi(f) = B(v0,f).  l1 = element of La with phi(J^2 l1) = phi(J^3 l1) = phi(J^2 t l1) = 0.  f^ = f+(A+Bt) l1 with phi(Jf^) = phi(Jtf^) = 0.
# E(f) = (phi, phi t, phi t^2, psi, psi t)(f^).  Unknown y2 (node of l2) is part of the unknowns; four equations.
isdefined(Main, :core) || include("live.jl")
lc(v, B::Vector{Vector{T}}) where T = (f = zeros(T, maximum(length.(B))); for i in eachindex(B); f += v[i]*pad(B[i], length(f)); end; f)
"square system by elimination with partial pivoting (generic), several right sides"
solv(A::Matrix{T}, R::Matrix{T}) where T = gsolv2(copy(A), copy(R))
function gsolv2(A::Matrix{T}, R::Matrix{T}) where T
    n = size(A, 1); for i in 1:n; s = maximum(abs(val(A[i,j])) for j in 1:n); s > 0 || throw(SingularException(i)); A[i,:] /= s; R[i,:] /= s; end
    for k in 1:n; p = k; for i in k+1:n; abs(val(A[i,k])) > abs(val(A[p,k])) && (p = i); end; val(A[p,k]) == 0 && throw(SingularException(k)); if p != k; A[[k,p],:] = A[[p,k],:]; R[[k,p],:] = R[[p,k],:]; end
        for i in 1:n; i == k && continue; f = A[i,k]/A[k,k]; for j in k:n; A[i,j] -= f*A[k,j]; end; for j in axes(R, 2); R[i,j] -= f*R[k,j]; end; end; end
    T[R[i,j]/A[i,i] for i in 1:n, j in axes(R, 2)]
end
struct Core2{T}; c::T; D::T; om::Vector{T}; v0::Vector{T}; B::Vector{Vector{T}}; l1::Vector{T}; ba::Vector{T}; bg::Vector{T}; bt::Vector{T}; m::NTuple{3,T}; De::T; end
function core2(B::Vector{Vector{T}}, c::T, D::T) where T
    v0, om = vom(D); n = l2(T[om[i]/c^(i-1) for i in eachindex(om)]); om = om/n; v0 = v0/n; phi(f) = BB(om, f, c); J2(f) = Jp(Jp(f)); al(f) = phi(J2(f)); ga(f) = phi(Jp(J2(f))); ta(f) = phi(J2(tm(f)))
    M = T[g(f) for g in (al, ga, ta), f in B]; k = kerv(T[M[i,j]/sqrt(sum(abs2, M[i,:])) for i in 1:3, j in 1:4]); k = k/sqrt(sum(abs2, k)); X = solv([M; permutedims(k)], T[i == j for i in 1:4, j in 1:3]); l1 = lc(k, B); m = (phi(Jp(l1)), phi(Jp(tm(l1))), phi(Jp(tm(tm(l1)))))
    Core2{T}(c, D, om, v0, B, l1, lc(X[:,1], B), lc(X[:,2], B), lc(X[:,3], B), m, m[1]*m[3]-m[2]^2)
end
"coefficients (A, B) of f^ = f+(A+Bt) l1, and E(f)"
function hat(K::Core2{T}, f) where T; m0, m1, m2 = K.m; a, b = BB(K.om, Jp(f), K.c), BB(K.om, Jp(tm(f)), K.c); (-(a*m2-b*m1)/K.De, -(b*m0-a*m1)/K.De); end
function EE(K::Core2{T}, f) where T; A, B = hat(K, f); n = max(length(f), length(K.l1)+1); g = pad(f, n)+A*pad(K.l1, n)+B*pad(tm(K.l1), n); t = tm(g); T[BB(K.om, g, K.c), BB(K.om, t, K.c), BB(K.om, tm(t), K.c), BB(K.v0, g, K.c), BB(K.v0, t, K.c)]; end
d2(a, b) = (a[1]*b[2]-a[2]*b[1])/sqrt(sum(abs2, a)*sum(abs2, b))
"vectors E of the basis elements, their J and t images"
tabE(K) = (; J1=EE(K, Jp(K.l1)), a=EE(K, K.ba), g=EE(K, K.bg), t=EE(K, K.bt), Ja=EE(K, Jp(K.ba)), Jg=EE(K, Jp(K.bg)), Jt=EE(K, Jp(K.bt)), ta=EE(K, tm(K.ba)), tg=EE(K, tm(K.bg)), tt=EE(K, tm(K.bt)))
"cubic for y2 (coefficients, y2 ascending): det of the first three components of E(J l1), E(J l2), E((t-y2) l2), l2 = ba+y2 bt"
function cub2(W); T = eltype(W.a); g(y) = dt(T[W.J1[1:3]'/sqrt(sum(abs2, W.J1)); (W.Ja+y*W.Jt)[1:3]'; (W.ta+y*(W.tt-W.a)-y^2*W.t)[1:3]']); p = T[-1,0,1,2]; solv(T[x^k for x in p, k in 0:3], reshape(T[g(x) for x in p], 4, 1))[:,1]; end
"four equations (scaled) and everything that does not depend on y1.  The vectors are projected onto the complement of M3 = <E(J l1), E(J l2), E((t-y2) l2)>; parallel modulo M3 = 5 x 5 determinant"
function eqs2(W, y2)
    T = typeof(y2+W.a[1]); dot2(a, b) = sum(a[i]*b[i] for i in eachindex(a)); nr(v) = v/sqrt(dot2(v, v)); e2 = W.a+y2*W.t; V = [nr(W.J1), nr(W.Ja+y2*W.Jt), nr(W.ta+y2*W.tt-y2*e2)]; C3 = dt(T[V[i][j] for i in 1:3, j in 1:3])
    O = Vector{T}[]; for v in V; for _ in 1:2, q in O; v = v-dot2(q, v)*q; end; push!(O, nr(v)); end; P(v) = (for _ in 1:2, q in O; v = v-dot2(q, v)*q; end; v); si(a, b) = dt(T[v[j] for v in (O[1], O[2], O[3], nr(a), nr(b)), j in 1:5])
    a, b = P(W.Jg-e2), P(W.Jt); h = -dot2(a, b)/dot2(b, b); e3 = W.g+h*W.t; q3 = P(e3); p3 = P(W.tg+h*W.tt-h*e2); y3 = dot2(p3, q3)/dot2(q3, q3); a43 = dot2(b, q3)/dot2(q3, q3)          # r1(l3) = 0: a42 = 0, e42 = 1
    w, z = P(W.tt-e2), P(W.t); g11, g12, g22 = dot2(z, z), dot2(z, q3), dot2(q3, q3); dd = g11*g22-g12^2; w1, w2 = dot2(w, z), dot2(w, q3); y4 = (w1*g22-w2*g12)/dd; e43 = (g11*w2-g12*w1)/dd; R = w-y4*z-e43*q3
    u = T[0,0,0]; for (i, k) in ((1,2), (1,3), (2,3)); t = kerv(T[V[q][j] for q in (i, k), j in 1:3]); dot2(val.(t), val.(t)) > dot2(val.(u), val.(u)) && (u = t); end; u = nr(u); r4 = nr(kerv(T[V[q][j] for q in 1:3, j in (1,2,4,5)]))
    (; eq=T[C3, si(a, b), si(p3, q3), si(b, q3)], u, r4, h, y2, y3, y4, a43, e43, res=R)
end
"left part S'' (unit d): x, s of the five live stages -> nodes y5 (real zeros of a quartic) of a stage 22 of order 10"
function quart5(x::Vector{T}, s::Vector{T}) where T
    p = T[0,1]; for a in x; p = sh(p, a); end; Ti = T[0; solv(T[a^k for a in x, k in 1:5], reshape(s, 5, 1))[:,1]]; g = [Jp(Ti), Jp(p), Jp(tm(p)), Jp(tm(tm(p))), Jp(tm(tm(tm(p))))]; G = T[ev(f, a) for a in x, f in g]; w = solv(G, hcat(x.*s, s)); n = 12; ga = pad(lc(w[:,1], g), n); gb = pad(lc(w[:,2], g), n); Q = ga-pad(tm(gb)[1:n], n)
    q = Q[3:end]; for a in x; m = length(q); r = zeros(T, m-1); c = q[m]; for i in m-1:-1:1; r[i] = c; c = q[i]+a*c; end; q = r; end; (; q, p, Ti, gb, w)
end
"basis of La for the node y5 (unit d); s6 = value of t at stage 22"
function La5(x::Vector{T}, s::Vector{T}, y5::T, R=quart5(x, s)) where T; s6 = ev(R.gb, y5); q = sh(R.p, y5); mu = (s6-ev(R.Ti, y5))/ev(R.p, y5); [pad(R.Ti, 10)+mu*pad(R.p, 10), pad(q, 10), pad(tm(q), 10), pad(tm(tm(q)), 10)], s6; end
scl(f::Vector{T}, d) where T = (g = T[f[i]/d^(i-1) for i in eachindex(f)]; g/l2(g))       # f(t/d), normalized
