# red31.jl SEED SECONDS OUT: 31 stages, join equations without the opening, reduced to 4 equations in 6 unknowns u = c, D, w', w'', x3, la.
# The stages 14', 15' are found as roots of cubic polynomials (branches), 16' has the node x3 (all nodes in units of c), see NOTES.md.
include("rel31.jl")
const KP = let M = [big(factorial(big(i))*factorial(big(j)))//factorial(big(i+j+1)) for i in 1:7, j in 1:8]; s = M[:,1:7]\(-M[:,8]); Float64.([s; 1//1]); end       # K: B(t^i, K) = 0, i <= 7
const LG = [1. 0 0; -1 2 0; 1 -6 6]
co(f::Vector{T}) where T = T[i+1 <= length(f) ? f[i+1] : zero(T) for i in 1:8]
"null vector of an (n-1) x n matrix by elimination with complete pivoting (values)"
function nullv(A0::Matrix{T}) where T
    A = copy(A0); m, n = size(A); piv = Int[]; used = falses(m)
    for k in 1:m
        b = -1.; pi_ = pj = 0; for i in 1:m; used[i] && continue; for j in 1:n; j in piv && continue; s = sz(A[i,j]); s > b && (b = s; pi_ = i; pj = j); end; end; b > 0 || throw(Sing()); used[pi_] = true; push!(piv, pj); q = inv(A[pi_,pj]); for c in 1:n; A[pi_,c] *= q; end
        for i in 1:m; i == pi_ && continue; f = A[i,pj]; for c in 1:n; A[i,c] -= f*A[pi_,c]; end; end
        A[[k,pi_],:] = A[[pi_,k],:]; used[pi_] = used[k] ; used[k] = true
    end
    fr = only([j for j in 1:n if !(j in piv)]); v = zeros(T, n); v[fr] = 1; for k in 1:m; v[piv[k]] = -A[k,fr]; end; v
end
function dete(A0::Matrix{T}) where T
    A = copy(A0); n = size(A, 1); d = one(T)
    for k in 1:n; p = k; for i in k+1:n; sz(A[i,k]) > sz(A[p,k]) && (p = i); end; sz(A[p,k]) == 0 && return zero(T); if p != k; for c in 1:n; A[k,c], A[p,c] = A[p,c], A[k,c]; end; d = -d; end; d *= A[k,k]; for i in k+1:n; f = A[i,k]/A[k,k]; for c in k:n; A[i,c] -= f*A[k,c]; end; end; end
    d
end
nrm(v) = v/sqrt(sum(sz, v))
const CH = [.5+.9*cos(pi*(2k-1)/8) for k in 1:4]; const VI = inv([x^k for x in CH, k in 0:3])
"coefficients of det(M0 + x M1), a cubic polynomial"
cubic(M0::Matrix{T}, M1) where T = (d = T[dete(M0+x*M1) for x in CH]; T[sum(VI[i,k]*d[k] for k in 1:4) for i in 1:4])
function rroots(p); any(!isfinite, p) && throw(Sing()); abs(p[4]) < 1e-13*maximum(abs, p) && throw(Sing()); r = eigvals([0. 0. -p[1]/p[4]; 1. 0. -p[2]/p[4]; 0. 1. -p[3]/p[4]]); sort(real.(r[abs.(imag.(r)) .< 1e-9*max.(1, abs.(r))])); end
fl(A) = Float64.(vv.(A))
"simple root near x0, with derivatives"
function root(p::Vector{T}, x0) where T; f = fl(p); x = x0; for k in 1:4; x -= (f[1]+x*(f[2]+x*(f[3]+x*f[4])))/(f[2]+x*(2f[3]+3x*f[4])); end; isfinite(x) || throw(Sing()); x-(p[1]+x*(p[2]+x*(p[3]+x*p[4])))/(f[2]+x*(2f[3]+3x*f[4])); end
"right part up to 16'.  br = nothing: all branches; else the approximate node of 15'.  The determinant for 14' has the roots w', w'' (useless) and one more"
function chain(u::Vector{T}, br) where T
    c, D, w1, w2, x3 = u[1:5]; o = one(T); z = zero(T); e = -12*(D+1); v0 = T[z,o,z,e/6,-e/6,e/20]; om = J(v0); y = pm(T[w1*w2,-w1-w2,o], v0); S(f) = T[z;f]; Kc = T[KP[k]*c^k for k in 1:8]; Kc = nrm(Kc)
    z8 = zeros(T, 8); rw(L) = permutedims(reduce(hcat, L)); R = [om, J(om), S(om), y]
    M0 = rw([Kc, co(J(R[2])), co(R[2]), co(J(R[3])), co(J(y)), co(S(om)), co(S(S(om))), co(S(y))]); M1 = rw([z8, z8, z8, z8, z8, -co(om), -co(S(om)), -co(y)]); out = Any[]
    pl = cubic(M0, M1); p = -pl[3]/pl[4]-w1-w2
    begin
        n14 = nrm(nullv2(M0+p*M1)); r = [dot_(n14, co(f)) for f in R]; k = argmax(sz.(r)); R2 = [r[k]*pd(R[i], 8)-r[i]*pd(R[k], 8) for i in 1:4 if i != k]; R2 = nrm.(R2)
        N0 = rw([Kc, co(J(R2[1])), co(J(R2[2])), co(J(R2[3])), co(S(R2[1])), co(S(R2[2])), co(S(R2[3])), nrm(co(R[k]))]); N1 = rw([z8, z8, z8, z8, -co(R2[1]), -co(R2[2]), -co(R2[3]), z8])
        pl = cubic(N0, N1); rr = rroots(fl(pl)); for x2 in (br === nothing ? rr : (rr[argmin(abs.(rr.-br))],))
            q = root(pl, x2); B = N0+q*N1; n15 = nrm(nullv2(B)); r2 = [dot_(n15, co(f)) for f in R2]; k2 = argmax(sz.(r2)); R3 = [nrm(r2[k2]*R2[i]-r2[i]*R2[k2]) for i in 1:3 if i != k2]
            W = rw([Kc, co(J(R3[1])), co(J(R3[2])), co(S(R3[1]))-x3*co(R3[1]), co(S(R3[2]))-x3*co(R3[2]), nrm(co(R[k])), nrm(co(R2[k2]))]); n16 = nrm(nullv(W)); a, b = dot_(n16, co(R3[1])), dot_(n16, co(R3[2])); g = nrm(b*R3[1]-a*R3[2])
            U = nrm.([Kc, co(g), co(J(g)), co(S(g))]); qv = nrm(nullv(rw([U; [n14, n15, n16]]))); push!(out, (vv(p), vv(q), g, qv, p, q))      # q: orthogonal to the others inside the kernel of 14', 15', 16'
        end
    end
    out
end
dot_(a, b) = sum(a[i]*b[i] for i in eachindex(a))
"null vector of a square matrix that is singular: drop the row that is most dependent"
nullv2(A::Matrix{T}) where T = (U = svd(fl(A)); i = argmax(abs.(U.U[:,end])); nullv(A[[k for k in 1:size(A,1) if k != i], :]))
"four conditions (six numbers) for the polynomial of the live nodes; e(la) = ea + la eb"
function cond6(u::Vector{T}, b) where T
    c = u[1]; g, qv = b[3], b[4]; mom(f8) = T[sum(f8[i]/c^i*CB[i+1,k+1] for i in 1:8) for k in 1:7]; H(m) = LG*T[m[i+j-1] for j in 1:3, i in 1:5]; mg = mom(co(g)); HJ = H(nrm(mom(co(J(g))))); Hg = H(mg); Hs = H(nrm(mom(co(T[0;g])))); Hq = H(nrm(mom(qv))); Hg = H(nrm(mg))
    s = gs!(hcat(HJ[:,1:3], HJ[:,4:5]), 3); la = u[6]; e = T[-s[1,1]*la-s[1,2]; -s[2,1]*la-s[2,2]; -s[3,1]*la-s[3,2]; la; 1]; A, B, Q = Hs*e, Hg*e, Hq*e; n(a) = sqrt(sum(sz, a)); i = argmax(sz.(B)); j = [k for k in 1:3 if k != i]; T[(A[j]-A[i]/B[i]*B[j])/n(A); (Q[j]-Q[i]/B[i]*B[j])/n(Q)], e, (A, B, Q)
end
G6(u, br) = cond6(u, chain(u, br)[1])[1]
