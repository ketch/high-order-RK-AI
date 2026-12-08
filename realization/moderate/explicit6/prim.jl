# In-place operations on subspaces (orthonormal columns), tridiagonal products, projections and least squares, for any number type; used by fast.jl and fastfp.jl
mutable struct Sub{S}; A::Matrix{S}; n::Int; d::Int; end                      # columns 1:n, rows 1:d (degree <= d-1)
@inline function cdot(U::Sub{S}, k, f) where S; s = zero(S); A = U.A; @inbounds for i in 1:U.d; s += A[i, k]*f[i]; end; s; end
"U := elements of U killed by f (Householder step); values of f on U in h"
function fcut!(U::Sub{S}, f, h::Vector{S}, H::Vector{S}) where S
    n = U.n; A = U.A; d = U.d; n <= 1 && (U.n = 0; return); s = zero(S); @inbounds for k in 1:n; h[k] = cdot(U, k, f); s += h[k]*h[k]; end
    s = 1/sqrt(s); p = 1; @inbounds for k in 1:n; h[k] *= s; abs(val(h[k])) > abs(val(h[p])) && (p = k); end; @inbounds h[p] += val(h[p]) >= 0 ? 1 : -1
    b = zero(S); @inbounds for k in 1:n; b += h[k]*h[k]; end; b = 2/b; @inbounds for i in 1:d; t = zero(S); for k in 1:n; t += A[i, k]*h[k]; end; H[i] = b*t; end
    q = 0; @inbounds for k in 1:n; k == p && continue; q += 1; z = h[k]; for i in 1:d; A[i, q] = A[i, k]-z*H[i]; end; end; U.n = n-1; return
end
"y = M x or M' x for a tridiagonal M, entries 1:m"
@inline function tri!(y, M, x, m, n); @inbounds for i in 1:m; s = zero(eltype(y)); for j in max(1, i-1):min(n, i+1); s += M[i, j]*x[j]; end; y[i] = s; end; y; end
@inline function trit!(y, M, x, m, n); @inbounds for i in 1:m; s = zero(eltype(y)); for j in max(1, i-1):min(n, i+1); s += M[j, i]*x[j]; end; y[i] = s; end; y; end
"modified Gram-Schmidt on the first nc columns of C (rows 1:m), applied to the vectors g as well; two passes; returns nothing. C is overwritten"
function gsproj!(g, C, m, nc, tol=1e-9)
    @inbounds for k in 1:nc
        s = zero(eltype(C)); for i in 1:m; s += C[i, k]^2; end; n = sqrt(s); if val(n) <= tol; for i in 1:m; C[i, k] = zero(eltype(C)); end; continue; end; n = 1/n; for i in 1:m; C[i, k] *= n; end
        for j in k+1:nc; s = zero(eltype(C)); for i in 1:m; s += C[i, k]*C[i, j]; end; for i in 1:m; C[i, j] -= s*C[i, k]; end; end
    end
    @inbounds for pass in 1:2, k in 1:nc; s = zero(eltype(C)); for i in 1:m; s += C[i, k]*g[i]; end; for i in 1:m; g[i] -= s*C[i, k]; end; end
end
"least squares min |M a + b|: a; b is replaced by the residual; M (m x n) is overwritten"
function lsq!(a, M, b, m, n, R)
    @inbounds for k in 1:n
        s = zero(eltype(M)); for i in 1:m; s += M[i, k]^2; end; s = sqrt(s); R[k, k] = s; s = 1/s; for i in 1:m; M[i, k] *= s; end
        for j in k+1:n; s = zero(eltype(M)); for i in 1:m; s += M[i, k]*M[i, j]; end; R[k, j] = s; for i in 1:m; M[i, j] -= s*M[i, k]; end; end
        s = zero(eltype(M)); for i in 1:m; s += M[i, k]*b[i]; end; a[k] = -s; for i in 1:m; b[i] -= s*M[i, k]; end
    end
    @inbounds for k in n:-1:1; s = a[k]; for j in k+1:n; s -= R[k, j]*a[j]; end; a[k] = s/R[k, k]; end
end
@inline function dt(a, b, n); z = zero(promote_type(eltype(a), eltype(b))); @inbounds for l in 1:n; z += a[l]*b[l]; end; z; end
function nrmf(q::AbstractVector{S}, n, N1) where S; z = 1/sqrt(dt(q, q, n)); o = zeros(S, N1); @inbounds for a in 1:n; o[a] = z*q[a]; end; o; end
"least norm solution a (length n) of C' a + b = 0, C: n x m with m < n; C is overwritten"
function minnorm!(a, C, b, n, m, R)
    @inbounds for k in 1:m
        s = zero(eltype(C)); for i in 1:n; s += C[i, k]^2; end; s = sqrt(s); R[k, k] = s; s = 1/s; for i in 1:n; C[i, k] *= s; end
        for j in k+1:m; s = zero(eltype(C)); for i in 1:n; s += C[i, k]*C[i, j]; end; R[k, j] = s; for i in 1:n; C[i, j] -= s*C[i, k]; end; end
    end
    @inbounds for i in 1:n; a[i] = zero(eltype(a)); end; @inbounds for k in 1:m; s = -b[k]; for j in 1:k-1; s -= R[j, k]*b[j]; end; b[k] = s/R[k, k]; for i in 1:n; a[i] += b[k]*C[i, k]; end; end
end
