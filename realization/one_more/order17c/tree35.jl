# tree35.jl: the seven tree equations in the original unknowns r2, r3, x6, x8, x10, w', w'' (from ../order17b/nl35.jl); needs z35.jl
hid8(h7::Vector{T}, th) where T = T[h7[1:5]; th; h7[6:7]]
function hpn(f, x; it=40, tol=big(10.)^(-45))
    for k in 1:it; r = f(x); all(isfinite, r) || return nothing; w = max.(big(.1), abs.(x)); M = ForwardDiff.jacobian(f, x).*w'; q = [sqrt(sum(abs2, M[i,:])) for i in eachindex(r)]; all(q .> 0) || return nothing; M = M./q; d = M'*(lu(M*M')\(r./q)); m = norm(d); m > 3 && return nothing; x -= w.*d; m < tol && return x; end; nothing
end
"sums S_pq (live p, q), (t(1'), X), de, scales, columns.  X = sum_i delta_i b_i (T_t-t)_i^2 - delta_4' S_tt over the right stages, T_t: degree 7; delta: defect A c - c^2/2 of the reflected method; X = 0 is b C A t^2 = 0 if S = 0 after the mixing of 4', 5'"
function data7(G, h7::Vector{T}, th=zero(T)) where T
    nod, P, t, c, D, X, lv = G; h = hid8(h7, th); q = cols35(T.(nod), T.(P), T(c), T(D), T(X), h); S = T[sum(q.b.*q.t[a,:].*q.t[b,:]) for a in lv, b in lv]; de = T[q.t[p,13]-q.t[p,14] for p in lv]; sc = T[sqrt(sum(abs.(q.b).*q.t[p,:].^2)) for p in lv]
    TP = Tpol(nod, P); Tt = sum(t[p]*TP[p] for p in lv); Pi = eltype(nod)[0,1]; for i in [lv; 5:8]; Pi = pmul(eltype(nod)[-nod[i],1], Pi); end; Tt = (Tt-Tt[9]*Pi)[1:8]; tr = T[sum(T(t[p])*q.t[p,9+i] for p in lv) for i in 1:17]; y = q.n[10:26]; ta = T[ev(Tt, y[i]) for i in 1:17]-tr; br = q.b[10:26]; H = right31(T[zeros(T, 6); T(c); T(D); T(X)], hid8(h7, zero(T)), (nothing, lift(G[8], T)...), true); de2 = T[sum((H.A[i][j]*H.c[j] for j in 1:i-1), init=zero(T))-H.c[i]^2/2 for i in 1:17]
    Stt = sum(T(t[lv[i]])*T(t[lv[j]])*S[i,j] for i in 1:3, j in 1:3); x = de2.*br.*ta.^2; Xt = (sum(x)-de2[4]*Stt)/(h7[1]*(1-2h7[2])); s2 = sum(T(t[lv[i]])^2*sc[i]^2 for i in 1:3); S, T[tr[1], Xt/s2], de, sc, q
end
"constants of a linear solution"
function linG(v, de); nod, P, t, = left35(v, de); (nod, P, t, v[11], v[12], v[13], [k for k in 1:4 if k != de], midL(nz.(Tpol(nod, P)), v[11], v[12])); end
function eqs(G, h7, sc, k)
    S, tt, de, _, _ = data7(G, h7); e = de./sc; e = e/sqrt(sum(abs2, val.(e))); R = [S[i,j]/(sc[i]*sc[j]) for i in 1:3, j in 1:3]; i1, i2 = [i for i in 1:3 if i != k]; E(i, q) = e[k]*R[i,q]-e[i]*R[k,q]; [E(i1,i1), E(i1,k), E(i2,i2), E(i2,k), E(i1,i2), tt[1], tt[2]]
end
