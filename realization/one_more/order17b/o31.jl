# 31 stages: left type (8,2) with 14 stages, right end I alpha with 17 reflected stages, g = J om (NOTES.md, Section 7).
# v[1:9] = x, w, al, w3, w4, a4, c, D, X (X, the node of 17', in the variable s): nine join equations.
# hidden h[1:8] = r2, r3, x6/c, x8/c, x10/c, th, w', w'' (units of c): eight tree equations
include("o16.jl"); include("lm.jl")
rowsR(c::T, D) where T = (o = vom(D)[2]; z = zero(T); [sc(f, c) for f in (o, T[z;o], T[z;z;o], Jp(o))])
nz(f) = f/maximum(abs.(val.(f)))
function eq9(v::Vector{T}, cs) where T
    nod, P, Q = leftlive(v[1:6], cs); L = nz.(U7(nod, P, Q)); length(L) == 4 || throw(SingularException(4)); c, D, X = v[7:9]; A = rowsR(c, D); g = A[4]; a = nz(Jp(g)); b = nz(T[0;g]-X*[g;zero(T)])
    M = T[pair(f, l) for f in A, l in L]; n = [sqrt(sum(abs2, val.(M[i,:]))) for i in 1:4]; M = M./n
    d = zero(T); for (p, s) in (((1,2,3,4),1),((1,2,4,3),-1),((1,3,2,4),-1),((1,3,4,2),1),((1,4,2,3),1),((1,4,3,2),-1),((2,1,3,4),-1),((2,1,4,3),1),((2,3,1,4),1),((2,3,4,1),-1),((2,4,1,3),-1),((2,4,3,1),1),((3,1,2,4),1),((3,1,4,2),-1),((3,2,1,4),-1),((3,2,4,1),1),((3,4,1,2),1),((3,4,2,1),-1),((4,1,2,3),-1),((4,1,3,2),1),((4,2,1,3),1),((4,2,3,1),-1),((4,3,1,2),-1),((4,3,2,1),1)); d += s*M[1,p[1]]*M[2,p[2]]*M[3,p[3]]*M[4,p[4]]; end
    T[[pair(a, l) for l in L]; [pair(b, l) for l in L]; d]
end
"middle stages: elements of L and nodes a, a' (variable s); nothing if they are not real.  hs: kills om, s om, J om"
function mid31(v::Vector{T}, cs) where T
    nod, P, Q = leftlive(v[1:6], cs); L = nz.(U7(nod, P, Q)); c, D, X = v[7:9]; A = rowsR(c, D); M = T[pair(f, l) for f in A, l in L]; M = T[M[i,k]/maximum(abs.(val.(M[i,:]))) for i in 1:4, k in 1:4]; S = [maximum(abs(val(pair(f, l))) for l in L) for f in A]
    # null vector of rows 1, 2, 4 : free column chosen by pivoting
    R = M[[1,2,4],:]; mn = [abs(val(det(R[:,[q for q in 1:4 if q != k]]))) for k in 1:4]; k = argmax(mn); q = [i for i in 1:4 if i != k]; s = gsolve(R[:,q], hcat(-R[:,k:k], Matrix{T}(I,3,3))); el(x, f) = (u = zero(L[1]); for i in 1:3; u += x[i]*L[q[i]]; end; u+f*L[k]); hs = el(s[:,1], one(T))
    u1, u2, u4 = [el(s[:,i+1], zero(T))*inv(T(S[(1,2,4)[i]])) for i in 1:3]                 # dual to om, s om, J om
    p0 = pair(A[3], u1); p1 = pair(A[3], u2); di = p1^2+4p0; val(di) > 0 || return nothing; r = sqrt(di); a, b = (p1+r)/2, (p1-r)/2          # s^2 om = p1 s om + p0 om on the kernel of J om
    (nod, P, Q), hs, (u1+a*u2, u1+b*u2), u4, c*a, c*b
end
function right31(v::Vector{T}, h::Vector{T}, G, full=false) where T
    _, hs, ha, h17, a, b = G; c, D, X = v[7:9]; r2, r3, x6, x8, x10 = h[1:5]; w1, w2 = h[7:8]; H = rightopen(r2, r3, full); o = one(T); z = zero(T); d1, d2, d3 = Dv(o,1), Dv(o,2), Dv(o,3); o1, o2, o3 = D0(T,1), D0(T,2), D0(T,3); g = 12D*(D+1); x7, x9, x11 = partner(D, x6), partner(D, x8), partner(D, x10)
    add!(H, 4, x6, d1+(1-x6)/x6*o1, full); add!(H, 5, x7, d1+D*o1, full); add!(H, 5, x8, (1-x9)*d2-x9*D*o2, full); add!(H, 6, x9, d2+D*o2, full); add!(H, 6, x10, (1-x11)*d3-x11*D*o3-x11*g*o1, full); add!(H, 7, x11, d3+D*o3+g*o1, full); S = dualbasis(D)
    for w in (w1, w2); q = S*T[z,z,z,o,w,w^2,z]; add!(H, 7, w, T[k == 0 || k > 7 ? z : q[k] for k in 0:TOPK], full); end
    fn(x) = (x = nz(x); T[pair(T[l == a ? o : z for l in 0:a], x)/c^a for a in 0:TOPK]); ap(n, f) = sum(n[i]*f[i] for i in eachindex(f)); y = sh(sh(vom(D)[1], w1), w2); ns = fn(hs)
    add!(H, 8, ap(ns, T[z;y])/ap(ns, y), ns, full); add!(H, 8, a/c, fn(ha[1]), full); add!(H, 8, b/c, fn(ha[2]), full); add!(H, 8, X/c, fn(h17), full); H
end
function trees31(v::Vector{T}, h::Vector{T}, G; all=false) where T
    H = right31(v, h, G); nod, P, Q = G[1]; c = v[7]; th = h[6]; nr = 17; u = inv(1-th); R = [i for i in eachindex(H.ord) if H.ord[i] >= 7]; rw(r) = (q = pad(H.rows[r], nr); a = q[4]-th*u*q[5]; b = u*q[5]; q[4] = a; q[5] = b; q)
    M = T[H.fun[r][k+1]*c^k for r in R, k in 0:7]; F = gsolve(M, permutedims(reduce(hcat, [rw(r) for r in R]))); B = BE(T); mo = T[sum(F[l,i]*B[l,k] for l in 1:8) for i in 1:nr, k in 1:8]; y = T[1-c*q for q in H.c]; nd = T[zero(T); nod]; N = length(nd)
    V = T[n^k for k in 0:N-1, n in nd]; X = gsolve(V, hcat(T[mo[i,k+1]-y[i]*mo[i,k] for k in 1:N, i in 1:nr], T[one(T)/k-sum(mo[i,k] for i in 1:nr) for k in 1:N])); ro = T[X[a,i]/(nd[a]-y[i]) for i in 1:nr, a in 1:N]; b1 = T[X[a,nr+1]+sum(ro[i,a] for i in 1:nr) for a in 1:N]; eta = T[mo[i,1]-sum(ro[i,a] for a in 1:N) for i in 1:nr]
    t = [T[zero(T);P], T[zero(T);Q]]; ys = [t[1], t[2], nd.*t[1], nd.*t[2], T[a == N for a in 1:N]]; res = T[]; scl = Float64[]
    for (p, q) in ((1,1),(1,2),(2,2),(1,3),(1,4),(2,4),(1,5),(2,5)); te = T[b1.*t[p].*ys[q]; (ro*t[p]).*(ro*ys[q])./eta]; push!(res, sum(te)); push!(scl, Float64(sum(abs.(val.(te))))); end
    all ? (res, scl, (b=[b1;eta], n=[nd;y], H=H)) : (res, scl)
end
lift(x::Number, ::Type{T}) where T = T(x); lift(x::Vector, ::Type{T}) where T = [lift(a, T) for a in x]; lift(x::Tuple, ::Type{T}) where T = map(a->lift(a, T), x)
"tree equations as a function of the hidden parameters only (v, G in base arithmetic)"
tree8(v, h::Vector{T}, G; all=false) where T = trees31(Vector{T}(v), h, lift(G, T); all=all)
readl(fn) = [(q = split(l); (parse(Int, q[1]), parse.(BigFloat, q[2:end]))) for l in eachline(fn)]
