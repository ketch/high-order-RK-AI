# elim.jl: live system after elimination (NOTES.md, Section 4).  Left: p = t prod(t-x_i) (4 live nodes: order 18, 39 stages; 5: order 19, 43 stages); right: I alpha with c, D.
# For given x, c, D:  p1 = p*cubic from three linear equations, roots y2, y3, y4 (permutation pm);  y1 = root number ir of a cubic determinant;  X', a_ij, q by formulas.
# TWO equations remain: e5 = phi(J^3 p2) = 0 and fin = v4(r4) = 0.
isdefined(Main, :pmul) || include("pol.jl")
isdefined(Main, :GN) || include("live39.jl")
const PERMS = [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]]
"real roots of a polynomial (coefficients co), polished in the arithmetic of co; trivial: list of values to leave out"
function rroots(co::Vector{T}) where T
    v = Float64.(val.(co)); all(isfinite, v) || return T[]; n = length(v)-1; while n > 1 && abs(v[n+1]) < 1e-13*maximum(abs.(v)); n -= 1; end; C = zeros(n, n); for i in 1:n; C[i,n] = -v[i]/v[n+1]; i > 1 && (C[i,i-1] = 1); end; all(isfinite, C) || return T[]
    e = eigvals(C); r = sort([real(z) for z in e if abs(imag(z)) < 1e-9*(1+abs(z))]); dc = T[i*co[i+1] for i in 1:length(co)-1]; T[(y = T(z); for _ in 1:(typeof(val(co[1])) === Float64 ? 2 : 9); y -= ev(co, y)/ev(dc, y); end; y) for z in r]
end
"nonzero vector in the kernel of a k x (k+1) matrix (minors)"
kerv(M::Matrix{T}) where T = (n = size(M, 2); T[(-1)^j*dt(M[:,[i for i in 1:n if i != j]]) for j in 1:n])
function dt(A::Matrix{T}) where T                       # determinant, partial pivoting by value
    A = copy(A); n = size(A, 1); d = one(T); for k in 1:n; p = k; for i in k+1:n; abs(val(A[i,k])) > abs(val(A[p,k])) && (p = i); end; val(A[p,k]) == 0 && return zero(T)*A[p,k]; if p != k; for j in 1:n; A[k,j], A[p,j] = A[p,j], A[k,j]; end; d = -d; end; d *= A[k,k]; for i in k+1:n; f = A[i,k]/A[k,k]; for j in k:n; A[i,j] -= f*A[k,j]; end; end; end; d
end
struct Bas{T}; x::Vector{T}; c::T; D::T; v0::Vector{T}; om::Vector{T}; p::Vector{T}; ys::Vector{T}; B6::Vector{Vector{T}}; end
function base(x::Vector{T}, c::T, D::T) where T
    v0, om = vom(D); om = om/l2(T[om[i]/c^(i-1) for i in eachindex(om)]); p = T[0,1]; for a in x; p = sh(p, a); end; p = p/l2(p); phi(f) = BB(om, f, c); J2(f) = Jp(Jp(f)); b = [p, tm(p), tm(tm(p)), tm(tm(tm(p)))]
    A = reduce(vcat, [permutedims(T[g(q) for q in b]) for g in (q->phi(J2(q)), q->phi(Jp(J2(q))), q->phi(J2(tm(q))))]); s = kerv(A); (isfinite(Float64(val(s[4]))) && val(s[4]) != 0) || return nothing; ys = rroots(s/s[4]); length(ys) == 3 || return nothing
    Bas{T}(x, c, D, v0, om, p, ys, gs([pad(T[f[i]/c^(i-1) for i in eachindex(f)], 10) for f in (om, tm(om), Jp(om), tm(tm(om)), v0, tm(v0))]))
end
"e5, list of candidates (y1, q, fin, ...)"
function solve2(S::Bas{T}, pm) where T
    y2, y3, y4 = S.ys[PERMS[pm]]; om, c = S.om, S.c; phi(f) = BB(om, f, c); p4 = S.p; p3 = sh(p4, y4); p2 = sh(p3, y3); p1 = sh(p2, y2); o = one(T); p3, p2, p1 = p3/l2(p3), p2/l2(p2), p1/l2(p1)
    J2(f) = Jp(Jp(f)); J3(f) = Jp(J2(f)); e5 = phi(J3(p2))/l2(J3(p2)); m0, m1, m2 = phi(Jp(p1)), phi(Jp(tm(p1))), phi(Jp(tm(tm(p1)))); De = m0*m2-m1^2; P = (p1, p2, p3, p4); N = 14; pd(f) = pad(f, N)
    al = T[phi(J2(f)) for f in P]; ga = T[phi(J3(f)) for f in P]; b0 = T[phi(Jp(f)) for f in P]; b1 = T[phi(Jp(tm(f))) for f in P]; d0 = T[phi(Jp(Jp(f))) for f in P]; d1 = T[phi(Jp(tm(Jp(f)))) for f in P]
    R(f) = T[BB(b, f, o) for b in S.B6]      # six pairings; Y1(u,v) = (u X' - v)/beta1 = (u(m2-y1 m1) - v(m1-y1 m0))/De
    rp = [R(f) for f in P]; rJ = [R(Jp(f)) for f in P]; rt = R(tm(p1)); a32 = ga[3]/al[2]
    Yl(u, v) = (T(u*m2-v*m1)/De, T(-u*m1+v*m0)/De)      # value at y1 = first + y1*second
    k21 = Yl(d0[2], d1[2]); k31 = Yl(d0[3]-a32*b0[2], d1[3]-a32*b1[2]); row(y) = (rt-y*rp[1], rJ[1], rJ[2]-(k21[1]+y*k21[2])*rp[1], rJ[3]-a32*rp[2]-(k31[1]+y*k31[2])*rp[1]); M4(y) = (r = row(y); T[r[i][j] for i in 1:4, j in 1:6])
    pt = T[-1, 0, 1, 2]; dv = T[dt(M4(y)[:,1:4]) for y in pt]; V = T[y^k for y in pt, k in 0:3]; co = V\dv; out = NamedTuple[]
    for y1 in rroots(co/maximum(abs.(val.(co))))
        M = M4(y1); Q = M[1:3,1:4]; r3 = kerv(Q); for tr in ([1,2,4],[1,3,4],[2,3,4]); w = kerv(M[tr,1:4]); (sum(abs2, val.(w)) > sum(abs2, val.(r3))) && (r3 = w); end; r3 = nrm(r3)           # common kernel on the first four
        a42(q) = (ga[4]-q*al[3])/al[2]; a41(q) = (a = a42(q); k = Yl(d0[4]-a*b0[2]-q*b0[3], d1[4]-a*b1[2]-q*b1[3]); k[1]+y1*k[2]); r(q) = rJ[4]-q*rp[3]-a42(q)*rp[2]-a41(q)*rp[1]; g(q) = sum(r(q)[i]*r3[i] for i in 1:4); g0, g1 = g(zero(T)), g(o); q = g0/(g0-g1)
        j = argmax(abs.(val.(r3))); cl = [i for i in 1:6 if i != j]; W = nothing; for tr in ([1,2,3,4],); W = kerv(M[tr,cl]); end; W = nrm(W); r4 = T[q*0 for _ in 1:6]; for (i, k) in enumerate(cl); r4[k] = W[i]; end
        rq = r(q); fin = sum(rq[i]*r4[i] for i in 1:6)/sqrt(sum(abs2, rq)); Xp = (m2-y1*m1)/(m1-y1*m0); push!(out, (; y1, q, fin, Xp, r3, r4, a21=k21[1]+y1*k21[2], a31=k31[1]+y1*k31[2], a32, a41=a41(q), a42=a42(q), y=T[y1,y2,y3,y4], P))
    end; e5, out
end
"nodes of 15', 16': r3 = combination of om, z om, Jom, z^2 om (z = s/c)"
function anodes(S::Bas{T}, K) where T
    o = one(T); Bs = [pad(T[f[i]/S.c^(i-1) for i in eachindex(f)], 10) for f in (S.om, tm(S.om), Jp(S.om), tm(tm(S.om)))]; f = sum(K.r3[i]*S.B6[i] for i in 1:4); s = reduce(hcat, Bs)\f; e = s/s[4]; di = e[2]^2-4e[1]; di, e, di > 0 ? T[(-e[2]+sqrt(di))/2, (-e[2]-sqrt(di))/2] : T[]
end
