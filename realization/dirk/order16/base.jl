# Tools: polynomials in t*P in the basis phi_k = t p_k(t), p_k orthonormal for the weight t(1-t) on [0,1] (copied from ../order15/core.jl).
# <f(1-t) g(t)> = sum (-1)^(k-1) f_k g_k.  Functionals nu with nu(1) = 0: values on phi_k.  t*P_{j-1} = first j coordinates.
using LinearAlgebra, ForwardDiff
const N = 12
function tables()
    setprecision(BigFloat, 1600) do
        B = BigFloat; ip(f,g) = sum(f[i]*g[k]*(B(1)/(i+k)-B(1)/(i+k+1)) for i in 1:length(f), k in 1:length(g))
        P = Vector{Vector{B}}()
        for n in 1:N+1
            v = zeros(B,N+1); v[n] = 1
            for _ in 1:2, b in P; v -= ip(v,b)*b; end
            push!(P, v/sqrt(ip(v,v)))
        end
        co(f) = [ip(f,b) for b in P]
        T = zeros(B,N+1,N); Jm = zeros(B,N+1,N); I0 = zeros(B,N); I1 = zeros(B,N); Mo = zeros(B,N,N)
        for k in 1:N
            f = P[k]; T[:,k] = co([B(0); f[1:N]]); Jm[:,k] = co([B(0); [f[i]/(i+1) for i in 1:N]])
            I0[k] = sum(f[i]/(i+1) for i in 1:N); I1[k] = sum(f[i]*(B(1)/(i+1)-B(1)/(i+2)) for i in 1:N); Mo[:,k] = f[1:N]
        end
        (T, Jm, I0, I1, Mo)
    end
end
const TB = tables()
const CACHE = Dict{Any,Any}()
tab(::Type{T}) where T = get!(CACHE, (T, T==BigFloat ? precision(BigFloat) : 0)) do; map(x->T.(x), TB); end
basetype(::Type{T}) where T = T
basetype(::Type{ForwardDiff.Dual{G,V,M}}) where {G,V,M} = basetype(V)
"orthonormal basis of the complement of the columns of A (Householder)"
function compl(A0::AbstractMatrix{S}) where S
    A = Matrix(A0); n, k = size(A); Q = Matrix{S}(I, n, n)
    for j in 1:min(k,n)
        s = sqrt(sum(abs2, @view A[j:n,j])); a = A[j,j]; al = a > 0 ? -s : s
        v = A[j:n,j]; v[1] -= al; vv = sum(abs2, v); vv == 0 && continue
        for c in j:k; d = 2*dot(v, @view A[j:n,c])/vv; for i in j:n; A[i,c] -= d*v[i-j+1]; end; end
        for c in 1:n; d = zero(S); for i in j:n; d += Q[c,i]*v[i-j+1]; end; d = 2d/vv; for i in j:n; Q[c,i] -= d*v[i-j+1]; end; end
    end
    Q[:, k+1:n]
end
"least squares solution (Householder), several right sides"
function lsq(A0::AbstractMatrix{S}, b0::AbstractMatrix{S}) where S
    A = Matrix(A0); b = Matrix(b0); n, k = size(A)
    for j in 1:min(k,n-1)
        s = sqrt(sum(abs2, @view A[j:n,j])); a = A[j,j]; al = a > 0 ? -s : s
        v = A[j:n,j]; v[1] -= al; vv = sum(abs2, v)
        if vv != 0
            for c in j:k; d = 2*dot(v, @view A[j:n,c])/vv; for i in j:n; A[i,c] -= d*v[i-j+1]; end; end
            for c in 1:size(b,2); d = 2*dot(v, @view b[j:n,c])/vv; for i in j:n; b[i,c] -= d*v[i-j+1]; end; end
        end
    end
    for c in 1:size(b,2), j in k:-1:1
        for l in j+1:k; b[j,c] -= A[j,l]*b[l,c]; end
        b[j,c] /= A[j,j]
    end
    b[1:k,:]
end
lsqv(A, b) = vec(lsq(A, reshape(b,:,1)))
hc(vs) = reduce(hcat, vs)
ker(nus, j) = compl(hc([v[1:j] for v in nus]))                         # common kernel in tP_{j-1}
function evp(x::S, n) where S
    Mo = tab(basetype(S))[5]; pw = [x^i for i in 1:n]; [sum(Mo[i,k]*pw[i] for i in 1:k) for k in 1:n]
end
unit(v) = v/sqrt(sum(abs2,v))
normcols(M) = hc([unit(M[:,c]) for c in 1:size(M,2)])
Jmat(S) = tab(basetype(S))[2]
Tmat(S) = tab(basetype(S))[1]
JJ(U::AbstractMatrix{S}) where S = (j = size(U,1); Jmat(S)[1:j+1,1:j]*U)
TT(U::AbstractMatrix{S}) where S = (j = size(U,1); Tmat(S)[1:j+1,1:j]*U)
Jv(u::AbstractVector{S}) where S = (j = length(u); Jmat(S)[1:j+1,1:j]*u)
Tv(u::AbstractVector{S}) where S = (j = length(u); Tmat(S)[1:j+1,1:j]*u)
shift(R, U, z) = (Q = copy(R); Q[1:size(U,1),:] .-= z*U; Q)
compJ(v::AbstractVector{S}) where S = (j = length(v); Jmat(S)[1:j,1:j-1]'*v)      # functional f -> v(Jf) on tP_{j-2}
compT(v::AbstractVector{S}) where S = (j = length(v); Tmat(S)[1:j,1:j-1]'*v)
function lm(f, q; maxit=200, tol=1e-11, stepmax=.5)
    r = f(q); n = norm(r); la = 1e-2
    for it in 1:maxit
        n < tol && return q, n, it
        J = ForwardDiff.jacobian(f, q); all(isfinite, J) || return q, Inf, it
        F = svd(J); g = F.U'*r; ok = false
        for _ in 1:12
            d = -F.V*((F.S./(F.S.^2 .+la^2)).*g); nd = norm(d); nd > stepmax && (d *= stepmax/nd)
            q2 = q+d; r2 = f(q2); n2 = norm(r2)
            if isfinite(n2) && n2 < n; q, r, n = q2, r2, n2; la *= .2; ok = true; break; end
            la = max(la,1e-12)*5
        end
        ok || return q, n, it
    end
    q, n, maxit
end
