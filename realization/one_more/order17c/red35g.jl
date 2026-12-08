# red35g.jl: the good branch of the linear part (NOTES.md, Section 2): r1 = B(J^2 om, .) lies in <nu5, nu6, nu7>.  Unknowns q[1:9] as in red35.jl.
# 3 left equations; r1 = 0 on J L2 (2), r1(t .) proportional to r1 on L2 (1), r1(P7) = r1(t P7) = 0 (2, one of the five is redundant); then X, y8 from a quadratic equation, and the equation E5
include("red35.jl")
ip(f, g) = sum(GW[i]*ev(f, GX[i])*ev(g, GX[i]) for i in eachindex(GX))
function core5(L, d::T, c, D, de) where T
    nod, P, U, = L; M = moms(c, D); r1 = M[1]; f1, f2 = [us(T.(g), d) for g in U]; f1 = f1/sqrt(ip(f1, f1)); n = max(length(f1), length(f2)); f1 = pad(f1, n); f2 = pad(f2, n); f2 = f2-ip(f1, f2)*f1; f2 = f2/sqrt(ip(f2, f2))
    f = (f1, f2); a = T[ap8(r1, g) for g in f]; A = T[ap8(r1, Jp(g)) for g in f]; ta = T[ap8(r1, T[0;g]) for g in f]; na = vn(a); y7 = dot(a, ta)/na^2; P7 = T[0, 1]; for i in 1:6; i == de && continue; P7 = pmul(T[-nod[i]*d, 1], P7); end; P7 = pmul(T[-y7, 1], P7); g1 = Jp(rowsR(val(c), val(D))[4]); s1 = sum(GW[i]*abs(ev(g1, 1-GX[i])*val(ev(P7, GX[i]))) for i in eachindex(GX))
    T[10A[1]/na, 10A[2]/na, cr(a, ta)/na^2, ap8(r1, P7)/s1, ap8(r1, T[0;P7])/s1], a, y7, P7, f, M
end
"X' = 1-X and y8: roots of a quadratic equation; sg chooses the order"
function xy8(K, sg)
    r, a, y7, P7, f, M = K; T = eltype(a); jo = M[3]; f0 = a[2]*f[1]-a[1]*f[2]; mo(g) = (ap8(jo, g), ap8(jo, T[0;g]), ap8(jo, T[0;g])-ap8(M[2], T[0;g])); G = mo(f0); H = mo(P7)      # J om on g, t g, t^2 g  (s = 1-t)
    dt = -G[2]*H[1]+G[1]*H[2]; s = (-G[3]*H[1]+G[1]*H[3])/dt; p = (G[2]*H[3]-H[2]*G[3])/dt; di = s^2-4p; s, p, di
end
function E5g(L, d::T, c, D, de, sg) where T
    K = core5(L, d, c, D, de); s, p, di = xy8(K, sg); val(di) > 0 || throw(DomainError(0)); h = sqrt(di); Xp = (s+sg*h)/2; y8 = (s-sg*h)/2; M = K[6]; r2 = M[2]-(1-Xp)*M[3]; nod, P = L[1], L[2]; nu(i) = T[(nod[i]*d)^k-sum(P[l,i]*(nod[l]*d)^k for l in 1:4) for k in 1:8]
    K[1], last1([x/vn(x) for x in (nu(5), nu(6), M[1], r2, M[3], M[4], M[5], M[6])]), 1-Xp, K[3], y8
end
eqA(q::Vector{T}, de) where T = (L = left2(q[1:6], de); T[3*L[4]; core5(L, q[7], q[8], q[9], de)[1]])
eqB(q::Vector{T}, de, sg) where T = (L = left2(q[1:6], de); e = E5g(L, q[7], q[8], q[9], de, sg); T[3*L[4]; e[1]; e[2]])
