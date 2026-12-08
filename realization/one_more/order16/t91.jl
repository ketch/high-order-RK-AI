# Tree equations for a left part of type (9,1) (one live defect t of degree 7) with 31 or 32 stages
include("half91.jl")
"""NS = 32: visible v[1:13] = x, xi, z1, W1, w3, w4, t4, c, D, w', w'', X, ka, six join equations; NS = 31: v[1:9], nine join equations (o91.jl)"""
nleft(v) = length(v) == 13 ? 7 : 5
function join32(v::Vector{T}) where T
    nod, t, O = left91(v[1:7]); L = U7t(nod, t); length(L) == 3 || throw(SingularException(3)); R = rightR(v[8:13]); R = [g/maximum(abs(val(a)) for a in g) for g in R]
    P0 = T[pair(g, l) for g in R, l in L]; PJ = T[pair(Jp(g), l) for g in R, l in L]; PT = T[pair(g, l)-pair(T[0;g], l) for g in R, l in L]; s = gsolve(P0, hcat(PJ, PT)); j = s[:,1:3]; m = s[:,4:6]; j2 = val.(j*j); q = argmax(abs.(j2)); (nod, t, O), Join{T}(L, j, m, q[1], q[2])
end
function eq32(v::Vector{T}) where T
    _, G = join32(v); j, m = 10*G.j, G.m; j2 = j*j; a = j2[G.i,G.k]; T[tr(j), tr(j2), tr(j2*j), tr(j2*m), tr(j*m), dot(j2[G.i,:], m*j[:,G.k])/a]
end
eqs(v) = length(v) == 13 ? eq32(v) : eq31(v)
function joined(v::Vector{T}) where T
    if length(v) == 13; l, G = join32(v); e = T[q == G.i for q in 1:3]; C, mu = mids(G, e); return l, G, C, mu, v[8:13]; end
    l, G, o = join31(v); C, mu = mids(G, o); l, G, C, mu, v[6:9]
end
"right part with 17 reflected stages, in the variable s/c"
function right17(v::Vector{T}, h::Vector{T}, J, full=false) where T
    l, G, C, mu, r = J; c, D, w1, w2 = r[1:4]; r2, r3, x6, x8, x10 = h[1:5]; H = rightopen(r2, r3, full); o = one(T); z = zero(T); d1, d2, d3 = Dv(o,1), Dv(o,2), Dv(o,3); o1, o2, o3 = D0(T,1), D0(T,2), D0(T,3); g = 12D*(D+1)
    x7, x9, x11 = partner(D, x6), partner(D, x8), partner(D, x10)
    add!(H, 4, x6, d1+(1-x6)/x6*o1, full); add!(H, 5, x7, d1+D*o1, full); add!(H, 5, x8, (1-x9)*d2-x9*D*o2, full); add!(H, 6, x9, d2+D*o2, full)
    add!(H, 6, x10, (1-x11)*d3-x11*D*o3-x11*g*o1, full); add!(H, 7, x11, d3+D*o3+g*o1, full); S = dualbasis(D); fn(y) = (q = S*y; T[k == 0 || k > 7 ? z : q[k] for k in 0:TOPK])
    for w in (w1, w2); add!(H, 7, w, fn(T[z,z,z,o,w,w^2,z]), full); end
    length(r) == 6 && add!(H, 7, r[5], fn(T[o,z,r[5],z,z,-r[6],z]), full)
    for q in eachindex(C); hh = sum(C[q][l]*G.L[l] for l in eachindex(G.L)); hh = hh/maximum(abs.(val.(hh))); add!(H, 8, (1-mu[q])/c, T[pair(T[l == a ? o : z for l in 0:a], hh)/c^a for a in 0:TOPK], full); end
    length(H.c) == 17 || error("stages"); H
end
function trees91(v::Vector{T}, h::Vector{T}; all=false) where T
    J = joined(v); (nod, t, O), G, C, mu, r = J; H = right17(v, h, J); c = r[1]; th = h[6]; nr = 17; u = inv(1-th)
    R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (q = pad(H.rows[r], nr); a = q[4]-th*u*q[5]; b = u*q[5]; q[4] = a; q[5] = b; q)
    M = T[H.fun[r][k+1]*c^k for r in R, k in 0:7]; W = permutedims(reduce(hcat, [rw(r) for r in R])); F = gsolve(M, W); B = BE(T); mo = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:8]; y = T[1-c*q for q in H.c]; nd = T[zero(T); nod]; N = length(nd)
    V = T[n^k for k in 0:N-1, n in nd]; rhs = hcat(T[mo[i,k+1]-y[i]*mo[i,k] for k in 1:N, i in 1:nr], T[one(T)/k-sum(mo[i,k] for i in 1:nr) for k in 1:N]); X = gsolve(V, rhs)
    ro = T[X[a,i]/(nd[a]-y[i]) for i in 1:nr, a in 1:N]; b1 = T[X[a,nr+1]+sum(ro[i,a] for i in 1:nr) for a in 1:N]; eta = T[mo[i,1]-sum(ro[i,a] for a in 1:N) for i in 1:nr]
    tt = T[zero(T); t]; TT = -(ro*tt); ys = vcat([tt, nd.*tt], [T[a == q for a in 1:N] for q in 4:N]); res = T[]; scl = Float64[]
    for q in ys; te = T[b1.*tt.*q; -TT.*(ro*q)./eta]; push!(res, sum(te)); push!(scl, Float64(sum(abs.(val.(te))))); end
    all ? (res, scl, (b1=b1, eta=eta, y=y, nd=nd, H=H, t=tt, TT=TT)) : (res, scl)
end
