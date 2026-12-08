# Reduced form of the eight tree equations: T_p = value of t_p at the last stage (p = 1, 2), D_pq = sum b (c-y4) t_p t_q, y4 = 1-c the node of 4', 5' (no th), S_pq = S0_pq + g(th) de_p de_q
include("nl31.jl")
"T (2), D (3), S0 (3), de (2): th is eliminated by replacing the stages 4', 5' by their sum"
function parts(v, h::Vector{T}, G0) where T
    v = Vector{T}(v); G = lift(G0, T); H = right31(v, h, G); nod, P, Q = G[1]; c = v[7]; th = h[6]; nr = 17; u = inv(1-th); R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (q = pad(H.rows[r], nr); a = q[4]-th*u*q[5]; b = u*q[5]; q[4] = a; q[5] = b; q)
    F = gsolve(T[H.fun[r][k+1]*c^k for r in R, k in 0:7], permutedims(reduce(hcat, [rw(r) for r in R]))); B = BE(T); mo = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:8]; y = T[1-c*q for q in H.c]; nd = T[zero(T); nod]; N = length(nd)
    X = gsolve(T[n^k for k in 0:N-1, n in nd], hcat(T[mo[i,k+1]-y[i]*mo[i,k] for k in 1:N, i in 1:nr], T[one(T)/k-sum(mo[i,k] for i in 1:nr) for k in 1:N])); ro = T[X[a,i]/(nd[a]-y[i]) for i in 1:nr, a in 1:N]; b1 = T[X[a,nr+1]+sum(ro[i,a] for i in 1:nr) for a in 1:N]; eta = T[mo[i,1]-sum(ro[i,a] for a in 1:N) for i in 1:nr]
    t = [T[zero(T);P], T[zero(T);Q]]; TT = [-(ro*q) for q in t]; pq = ((1,1),(1,2),(2,2)); rest = [i for i in 1:nr if !(i in (4,5))]; y4 = y[4]; e45 = eta[4]+eta[5]; s45 = [q[4]+q[5] for q in TT]
    D = [T[b1.*t[p].*t[q].*(nd.-y4); TT[p][rest].*TT[q][rest]./eta[rest].*(y[rest].-y4)] for (p, q) in pq]; S = [T[b1.*t[p].*t[q]; TT[p][rest].*TT[q][rest]./eta[rest]; s45[p]*s45[q]/e45] for (p, q) in pq]; de = [q[4]/eta[4]-q[5]/eta[5] for q in TT]
    (T=T[TT[1][1], TT[2][1]], D=D, S=S, de=de, g=eta[4]*eta[5]/e45, eta=eta, b1=b1, y=y, E1=TT)
end
