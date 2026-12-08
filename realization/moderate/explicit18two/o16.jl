# Order 16, 32 stages: left part type (8,2) with 15 stages, three stages of orders (8,8), right part I alpha with 14 reflected stages.  See NOTES.md.
# Visible unknowns v[1:15] = x, w, al, w3, w4, a4, w5, a5, b5, c, D, w1, w2, X, ka (w1, w2: nodes of 12', 13' in units of c; X: node of 14' in units of c);
# hidden h[1:6] = r2, r3, x6/c, x8/c, x10/c, th.   Generic arithmetic (Float64, dual numbers, BigFloat).
using LinearAlgebra, ForwardDiff, Random, Printf
const FB = [factorial(big(i))*factorial(big(j))//factorial(big(i+j+1)) for i in 0:17, j in 0:17]
const BEF = Float64.(FB)
const BEC = Dict{Any,Any}()
BE(::Type{Float64}) = BEF
BE(::Type{BigFloat}) = get!(()->BigFloat.(FB), BEC, precision(BigFloat))
BE(::Type{ForwardDiff.Dual{G,V,M}}) where {G,V,M} = BE(V)
val(x::Real) = x; val(x::ForwardDiff.Dual) = val(ForwardDiff.value(x))
const XI = (("1.31007100004995390632",1), ("1.02538122293959",2))
"ratio y/x of the opening, case 1 or 2, from the polynomial of degree 14"
function ratio(::Type{T}, cs) where T
    co = [250000, -2720000, 13914000, -44001000, 95712800, -151248000, 179000760, -161240040, 111164817, -58423320, 23060256, -6634368, 1316160, -161280, 9216]
    setprecision(BigFloat, 2400) do
        x = parse(BigFloat, XI[cs][1]); for _ in 1:12; x -= evalpoly(x, co)/evalpoly(x, [co[i+1]*i for i in 1:14]); end
        k = x*(x-1)*(4x-5)/(6x^2-15x+10); a = k^3*(6k^2-15k+10); dF(t,i) = (2+i)*t^(1+i)*(t-x)^2+2*t^(2+i)*(t-x); l0 = dF(k,0)-a*dF(big(1),0); l1 = dF(k,1)-a*dF(big(1),1)
        (x, k, l1/l0)
    end
end
const RAT = [ratio(BigFloat, 1), ratio(BigFloat, 2)]
bt(::Type{T}) where T = T; bt(::Type{ForwardDiff.Dual{G,V,M}}) where {G,V,M} = bt(V)
rho(::Type{T}, cs) where T = bt(T)(RAT[cs][3]/RAT[cs][1])
pmul(a::Vector{T}, b::Vector{T}) where T = (r = zeros(T, length(a)+length(b)-1); for i in eachindex(a), j in eachindex(b); r[i+j-1] += a[i]*b[j]; end; r)
Jp(f::Vector{T}) where T = T[zero(T); [f[i]/i for i in eachindex(f)]]
ev(f, x) = evalpoly(x, f)
sh(f::Vector{T}, x) where T = pmul(T[-x, one(T)], f)
pad(f::Vector{T}, n) where T = T[i <= length(f) ? f[i] : zero(T) for i in 1:n]
function pair(g::Vector{T}, f::Vector{T}) where T
    B = BE(T); s = zero(T); for i in eachindex(g), j in eachindex(f); s += g[i]*f[j]*B[i,j]; end; s
end
"M x = R, partial pivoting by value after row scaling; overdetermined consistent systems allowed"
function gsolve(M0::Matrix{T}, R0::Matrix{T}) where T
    m, n = size(M0); A = hcat(M0, R0); nc = size(A, 2)
    for i in 1:m; s = maximum(abs(val(M0[i,k])) for k in 1:n); s > 0 && (for k in 1:nc; A[i,k] /= s; end); end
    for k in 1:n
        p = k; for i in k+1:m; abs(val(A[i,k])) > abs(val(A[p,k])) && (p = i); end
        val(A[p,k]) == 0 && throw(SingularException(k))
        p != k && (for c in 1:nc; A[k,c], A[p,c] = A[p,c], A[k,c]; end)
        q = inv(A[k,k]); for c in k:nc; A[k,c] *= q; end
        for i in 1:m; i == k && continue; f = A[i,k]; val(f) == 0 && f == 0 && continue; for c in k:nc; A[i,c] -= f*A[k,c]; end; end
    end
    A[1:n, n+1:nc]
end
"live stages x, y, w, w3, w4, w5: nodes and the two defects of degree 7"
function leftlive(u::Vector{T}, cs) where T
    x, w, al, w3, w4, a4 = u; o = one(T); z = zero(T); y = rho(T, cs)*x
    a = pmul(T[-x,o], T[-y,o]); F5 = Jp(pmul(T[z,z,o], pmul(a,a))); be = (ev(F5,w)-al*ev(F5,x))/ev(F5,y)
    ze(f) = (F = Jp(f); ev(F,w)-al*ev(F,x)-be*ev(F,y))
    b0 = pmul(pmul(T[z,o], a), T[-w,o]); f = [b0, T[z;b0], T[z;z;b0]]; zz = ze.(f); f = pad.(f, 7)
    p = argmax(abs.(val.(zz))); q = [i for i in 1:3 if i != p]; B = [zz[p]*f[i]-zz[i]*f[p] for i in q]; A1, A2 = Jp(B[1]), Jp(B[2])
    s = gsolve(T[ev(A1,x) ev(A1,y); ev(A2,x) ev(A2,y)], reshape(T[ev(A1,w3), ev(A2,w3)], 2, 1)); a3, b3 = s[1], s[2]
    A6 = Jp(ev(B[2],w3)*B[1]-ev(B[1],w3)*B[2]); b4 = (ev(A6,w4)-a4*ev(A6,x))/ev(A6,y)
    nod = T[x,y,w,w3,w4]; P = T[o,z,al,a3,a4]; Q = T[z,o,be,b3,b4]
    for k in 7:3:length(u); push!(nod, u[k]); push!(P, u[k+1]); push!(Q, u[k+2]); end
    nod, P, Q
end
"basis of U_7 of the left part (coefficient vectors of length 8)"
function U7(nod::Vector{T}, P, Q) where T
    k = length(nod)-2; M = T[nod[i+2]^j-P[i+2]*nod[1]^j-Q[i+2]*nod[2]^j for i in 1:k, j in 1:7]; piv = Int[]
    for r in 1:k
        s = maximum(abs(val(M[r,j])) for j in 1:7); j = argmax([abs(val(M[r,j])) for j in 1:7]); (isfinite(s) && s > 0 && !(j in piv)) || throw(SingularException(r)); push!(piv, j); q = inv(M[r,j]); for c in 1:7; M[r,c] *= q; end
        for i in 1:k; i == r && continue; g = M[i,j]; for c in 1:7; M[i,c] -= g*M[r,c]; end; end
    end
    out = Vector{T}[]
    for l in 1:7; l in piv && continue; v = zeros(T, 8); v[l+1] = 1; for r in 1:k; v[piv[r]+1] = -M[r,l]; end; push!(out, v); end
    out
end
"v0 and om = Jv0 in the variable s/c"
function vom(D::T) where T
    e = -12*(D+1); v0 = T[0, 1, 0, e/6, -e/6, e/20]; v0, Jp(v0)
end
sc(g::Vector{T}, c) where T = T[g[i]/c^(i-1) for i in eachindex(g)]
function rightR(r::Vector{T}) where T
    c, D, w1, w2, X, ka = r; v0, om = vom(D); [sc(Jp(om), c), sc(sh(om, X), c), sc(pad(sh(sh(v0, w1), w2), 8)+ka*pad(om, 8), c)]
end
struct Join{T}; L::Vector{Vector{T}}; j::Matrix{T}; m::Matrix{T}; i::Int; k::Int; end
function joinmats(v::Vector{T}, cs) where T
    nod, P, Q = leftlive(v[1:9], cs); L = U7(nod, P, Q); R = rightR(v[10:15])
    R = [g/maximum(abs(val(a)) for a in g) for g in R]
    P0 = T[pair(g, l) for g in R, l in L]; PJ = T[pair(Jp(g), l) for g in R, l in L]; PT = T[pair(g, l)-pair(T[0;g], l) for g in R, l in L]
    s = gsolve(P0, hcat(PJ, PT)); j = s[:,1:3]; m = s[:,4:6]; j2 = val.(j*j); q = argmax(abs.(j2)); (nod, P, Q), Join{T}(L, j, m, q[1], q[2])
end
"six equations: j nilpotent, j and m triangular in a common flag (traces do not depend on the bases; scaled with the typical size 0.1 of j)"
function lineq(v::Vector{T}, cs) where T
    _, G = joinmats(v, cs); j, m = 10*G.j, G.m; j2 = j*j; a = j2[G.i,G.k]
    T[tr(j), tr(j2), tr(j2*j), tr(j2*m), tr(j*m), dot(j2[G.i,:], m*j[:,G.k])/a]
end
# ---------- rows of the right part ----------
mutable struct Half{T}; c::Vector{T}; ord::Vector{Int}; rows::Vector{Vector{T}}; fun::Vector{Vector{T}}; A::Vector{Vector{T}}; res::Float64; end
const TOPK = 9
const JORD = Ref(0.0)
Ev(x::T) where T = T[x^k for k in 0:TOPK]
Iv(x::T) where T = T[x^(k+1)/(k+1) for k in 0:TOPK]
Dv(x::T, i) where T = T[k < i ? zero(T) : T(factorial(k)÷factorial(k-i))*x^(k-i) for k in 0:TOPK]
D0(::Type{T}, i) where T = T[k == i ? T(factorial(i)) : zero(T) for k in 0:TOPK]
function comb(H::Half{T}, k, targets...) where T
    R = [i for i in eachindex(H.ord) if H.ord[i] >= k]; M = T[H.fun[r][i] for i in 1:k+1, r in R]; b = T[t[i] for i in 1:k+1, t in targets]; s = gsolve(M, b); n = length(H.c)
    e = M*s-b; H.res = max(H.res, Float64(maximum(abs.(val.(e)))/maximum(abs.(val.(b)))))
    [T[sum(s[l,q]*(i <= length(H.rows[r]) ? H.rows[r][i] : zero(T)) for (l, r) in enumerate(R)) for i in 1:n] for q in eachindex(targets)]
end
"Lemma A: stage of order k, node x, functional nu; full: also the row of A"
function add!(H::Half{T}, k, x, nu::Vector{T}, full=false; tol=1e-9) where T
    n = length(H.c); t1 = T[nu[i+1]-x*nu[i] for i in 1:k]
    if full; t2 = T[nu[i+1]/i for i in 1:k]; sig, g = comb(H, k-1, t1, t2); else; sig, = comb(H, k-1, t1); end
    tau = T[abs(val(x-H.c[i])) < tol ? zero(T) : sig[i]/(x-H.c[i]) for i in 1:n]; ze = nu[1]+sum(tau)
    js = maximum([abs(val(sig[i]))/maximum(abs.(val.(sig))) for i in 1:n if abs(val(x-H.c[i])) < tol], init=0.0); JORD[] = Float64(js)      # entry of sigma at an earlier stage with the same node: must be 0
    if full; push!(H.A, T[(g[i]+sum((tau[j]*H.A[j][i] for j in i+1:n), init=zero(T)))/ze for i in 1:n]); end
    push!(H.c, x); push!(H.ord, k); push!(H.rows, T[-tau; ze]); push!(H.fun, nu); H
end
partner(D, x) = (1-x)/(1-(1+D)*x)
"functionals on P_7 (variable s/c) with prescribed values on om, Jom, s om, v0, s v0, s^2 v0, s^7"
function dualbasis(D::T) where T
    v0, om = vom(D); z = zero(T); B = [om, Jp(om), T[z;om], v0, T[z;v0], T[z;z;v0], T[0,0,0,0,0,0,0,1]]; M = T[(i+1 <= length(b) ? b[i+1] : z) for b in B, i in 1:7]; gsolve(M, Matrix{T}(I, 7, 7))
end
function rightopen(r2::T, r3::T, full) where T
    a, b, o, z = r2, r3, one(T), zero(T); g = 6a*b-4(a+b)+3; b2 = (2b-1)/(12a*(b-a)*(1-a)); b3 = (1-2a)/(12b*(b-a)*(1-b)); b4 = g/(12*(1-a)*(1-b)); r5 = T[1-b2-b3-b4, b2, b3, b4]
    a32 = b*(b-a)/(2a*(1-2a)); a42 = (1-a)*(a+b-1-(2b-1)^2)/(2a*(b-a)*g); a43 = (1-2a)*(1-a)*(1-b)/(b*(b-a)*g)
    Half{T}(T[z,a,b,o,o], [99,4,3], [T[o,z,z,z,z], T[z,z,z,z,o], T[r5;z]], [T[k == 0 ? o : z for k in 0:TOPK], Ev(o), Iv(o)], full ? [T[], T[a], T[b-a32,a32], T[1-a42-a43,a42,a43], r5] : Vector{T}[], 0.0)
end
"right part, 17 reflected stages, in the variable s/c (nodes must be multiplied by c)"
function righthalf(v::Vector{T}, h::Vector{T}, G::Join{T}, full=false) where T
    c, D, w1, w2, X, ka = v[10:15]; r2, r3, x6, x8, x10 = h[1:5]; H = rightopen(r2, r3, full); o = one(T); d1, d2, d3 = Dv(o,1), Dv(o,2), Dv(o,3); o1, o2, o3 = D0(T,1), D0(T,2), D0(T,3); g = 12D*(D+1)
    x7, x9, x11 = partner(D, x6), partner(D, x8), partner(D, x10)
    add!(H, 4, x6, d1+(1-x6)/x6*o1, full); add!(H, 5, x7, d1+D*o1, full); add!(H, 5, x8, (1-x9)*d2-x9*D*o2, full); add!(H, 6, x9, d2+D*o2, full)
    add!(H, 6, x10, (1-x11)*d3-x11*D*o3-x11*g*o1, full); add!(H, 7, x11, d3+D*o3+g*o1, full); S = dualbasis(D)
    fn(y) = (q = S*y; T[k == 0 || k > 7 ? zero(T) : q[k] for k in 0:TOPK]); z = zero(T)
    for w in (w1, w2); add!(H, 7, w, fn(T[z,z,z,o,w,w^2,z]), full); end
    add!(H, 7, X, fn(T[o,z,X,z,z,-ka,z]), full)
    j, m, i, k = G.j, G.m, G.i, G.k; j2 = j*j; e = T[q == k for q in 1:3]; f = T[q == i for q in 1:3]; V = [j2*e, j*e, e]; U = [f, j'*f, j2'*f]
    for q in 1:3
        mu = dot(U[q], m*V[q])/dot(U[q], V[q]); hh = sum(V[q][l]*G.L[l] for l in 1:3); hh = hh/maximum(abs.(val.(hh))); nu = T[pair(T[l == a ? one(T) : zero(T) for l in 0:a], hh)/c^a for a in 0:TOPK]
        add!(H, 8, (1-mu)/c, nu, full)
    end
    H
end
"tree equations: terms of sum b t_p y for p = 1, 2 and y in F_8; returns residuals (10) and scales"
function trees(v::Vector{T}, h::Vector{T}, cs; all=false) where T
    (nod, P, Q), G = joinmats(v, cs); H = righthalf(v, h, G); c = v[10]; th = h[6]; nr = 17; u = inv(1-th)
    R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (q = pad(H.rows[r], nr); a = q[4]-th*u*q[5]; b = u*q[5]; q[4] = a; q[5] = b; q)
    M = T[H.fun[r][k+1]*c^k for r in R, k in 0:7]; W = permutedims(reduce(hcat, [rw(r) for r in R])); F = gsolve(M, W)      # F[l+1, i]: coefficients of f_i
    B = BE(T); mo = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:8]; y = T[1-c*q for q in H.c]; nd = T[zero(T); nod]; N = 7
    V = T[n^k for k in 0:N-1, n in nd]; rhs = hcat(T[mo[i,k+1]-y[i]*mo[i,k] for k in 1:N, i in 1:nr], T[one(T)/k-sum(mo[i,k] for i in 1:nr) for k in 1:N]); X = gsolve(V, rhs)
    ro = T[X[a,i]/(nd[a]-y[i]) for i in 1:nr, a in 1:N]; b1 = T[X[a,nr+1]+sum(ro[i,a] for i in 1:nr) for a in 1:N]; eta = T[mo[i,1]-sum(ro[i,a] for a in 1:N) for i in 1:nr]
    z = zero(T); t = [T[z;P], T[z;Q]]; TT = [-(ro*q) for q in t]
    ys = [t[1], t[2], nd.*t[1], nd.*t[2], T[a == 6 for a in 1:N], T[a == 7 for a in 1:N]]; YY = [-(ro*q) for q in ys]
    prs = ((1,1),(1,2),(2,2),(1,3),(1,4),(2,4),(1,5),(2,5),(1,6),(2,6)); res = T[]; scl = Float64[]
    for (p, q) in prs
        te = T[b1.*t[p].*ys[q]; TT[p].*YY[q]./eta]; push!(res, sum(te)); push!(scl, Float64(sum(abs.(val.(te)))))
    end
    all ? (res, scl, (b1=b1, eta=eta, y=y, nd=nd, H=H, t=t, TT=TT, G=G)) : (res, scl)
end
