# red35.jl: linear part with 35 stages, reduced.  The functionals of the stages 17, 18 (order 8) span the same space as r1 = B(J^2 om, .), r2 = B((s-X) J om, .) modulo those of the stages 15, 16.
# Unknowns q[1:9] = xi, z1, W1, w3, y5, y6 (unit d) | d, c, D.  X from tr j = 0.   Equations: 3 (left: stages 15, 16) + det j, tr(jm), r1(Pi), r2(Pi), det8 = 8
include("z35.jl"); BLAS.set_num_threads(1)
cr(a, b) = a[1]*b[2]-a[2]*b[1]
"stages 15, 16 in the unit d: nodes x, W1, W2, w3, y5, y6, values P (4 x 6), basis of L2, residuals"
function left2(u::Vector{T}, de) where T
    xi, z1, W1, w3, y5, y6 = u; w, t, O = left91(T[xi, xi, z1, W1, w3]); U = nz.(U7t(w, t)); lv = [i for i in 1:4 if i != de]; P = Matrix{T}(I, 4, 4); nod = copy(w); rs = T[]
    for y in (y5, y6)
        F = [Jp(f) for f in U]; M = vcat(permutedims(T[(w[p]-y)*t[p] for p in lv]), T[ev(f, w[p]) for f in F, p in lv]); b = T[zero(T); [ev(f, y) for f in F]]; q = y^2*prod(y-w[p] for p in lv); x = zeros(T, 4)
        s = gsolve(M[1:3,:], reshape(b[1:3], 3, 1)); x[lv] = s[:,1]; for i in 4:length(b); push!(rs, (b[i]-sum(M[i,k]*s[k] for k in 1:3))/q/(length(nod) == 5 ? y-nod[5] : one(T))); end
        P = hcat(P, x); push!(nod, y); e = [ev(g, y)-sum(x[p]*ev(g, w[p]) for p in lv) for g in U]; k = argmax(abs.(val.(e))); U = nz.([U[i]-e[i]/e[k]*U[k] for i in eachindex(U) if i != k])
    end
    nod, P, U, rs, t
end
us(f::Vector{T}, d) where T = T[f[i]/d^(i-1) for i in eachindex(f)]
vn(v) = sqrt(sum(abs2, v))
"moments (degrees 1..8) of J^2 om, s J om, J om, om, s om, s^2 om as functionals of t"
function moms(c::T, D) where T
    A = rowsR(c, D); g = A[4]; [T[pair(f, T[i == k ? 1 : 0 for i in 0:k]) for k in 1:8] for f in (Jp(g), T[0;g], g, A[1], A[2], A[3])]
end
ap8(m, f) = sum(m[i-1]*f[i] for i in 2:length(f))
"the five right equations for a given left part; also X, y7+y8, y7 y8"
function right5(L, d::T, c, D, de) where T
    nod, P, U, = L; M = moms(c, D); f = [us(T.(g), d) for g in U]; F = Jp.(f); tf = [T[0;g] for g in f]; a = [ap8(M[1], g) for g in f]; A = [ap8(M[1], g) for g in F]; e = [ap8(M[3], g) for g in f]; b = [ap8(M[2], g) for g in f]; B = [ap8(M[2], g) for g in F]
    X = (cr(a, B)+cr(A, b))/cr(A, e); r2 = M[2]-X*M[3]; b2 = b-X*e; B2 = B-X*a; ta = [ap8(M[1], g) for g in tf]; tb = [ap8(r2, g) for g in tf]; dt = cr(a, b2); iv(x, y) = T[(b2[2]*x[1]-a[2]*y[1])/dt (b2[2]*x[2]-a[2]*y[2])/dt; (a[1]*y[1]-b2[1]*x[1])/dt (a[1]*y[2]-b2[1]*x[2])/dt]
    # rows: functional r1, r2; columns f1, f2.  j acts on L2: r(J f_k) = sum_l r(f_l) j_lk
    S = T[a[1] a[2]; b2[1] b2[2]]; j = S\T[A[1] A[2]; B2[1] B2[2]]; m = S\T[ta[1] ta[2]; tb[1] tb[2]]; s = m[1,1]+m[2,2]; p = m[1,1]*m[2,2]-m[1,2]*m[2,1]
    Pi = T[0, 1]; for i in 1:6; i == de && continue; Pi = pmul(T[-nod[i]*d, 1], Pi); end; Pi = pmul(T[p, -s, 1], Pi); vPi = [abs(val(ev(Pi, x))) for x in GX]; g1, g2 = Jp(rowsR(val(c), val(D))[4]), rowsR(val(c), val(D))[4]; s1 = sum(GW[i]*abs(ev(g1, 1-GX[i]))*vPi[i] for i in eachindex(GX)); s2 = sum(GW[i]*abs(ev(g2, 1-GX[i])*(1-GX[i]-val(X)))*vPi[i] for i in eachindex(GX)); p8(r) = sum(r[i]*Pi[i+1] for i in 1:8)
    nu(i) = T[(nod[i]*d)^k-sum(P[l,i]*(nod[l]*d)^k for l in 1:4) for k in 1:8]; Q = [x/vn(x) for x in (nu(5), nu(6), M[1], r2, M[3], M[4], M[5], M[6])]
    E5 = last1(Q); r = T[100*(j[1,1]*j[2,2]-j[1,2]*j[2,1]), 10*tr(j*m), p8(M[1])/s1, p8(r2)/s2, E5]; (r, X, s, p, j, m)
end
"Gram-Schmidt: signed component of the last of 8 vectors orthogonal to the first 7, relative to its component orthogonal to the first 4"
function last1(Q::Vector{Vector{T}}) where T
    e = Vector{T}[]; for q in Q[1:7]; for _ in 1:2, x in e; q = q-dot(x, q)*x; end; push!(e, q/vn(q)); end; q = Q[8]; for x in e[1:4]; q = q-dot(x, q)*x; end; s = q; for _ in 1:2, x in e; q = q-dot(x, q)*x; end; i = argmax(abs.(val.(q))); n = T[i == k for k in 1:8]; for _ in 1:2, x in e; n = n-dot(x, n)*x; end; dot(n, q)/(vn(n)*vn(s))*sg8(e, n)
end
"orientation, so that the sign is continuous"
sg8(e, n) = sign(det(Float64.(val.(hcat(e..., n)))))
function gaussl(n); b = [k/sqrt(4k^2-1) for k in 1:n-1]; F = eigen(SymTridiagonal(zeros(n), b)); (F.values .+ 1)/2, F.vectors[1,:].^2; end
const GX, GW = gaussl(24)
function eq8(q::Vector{T}, de) where T; L = left2(q[1:6], de); T[3*L[4]; right5(L, q[7], q[8], q[9], de)[1]]; end
