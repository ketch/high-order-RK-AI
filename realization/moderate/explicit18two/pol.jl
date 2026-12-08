# pol.jl: polynomials as coefficient vectors (index i+1 = power i), functionals on V_n = <t,...,t^n> by elimination; works with dual numbers
using LinearAlgebra, ForwardDiff, Random, Printf
val(x::Real) = x; val(x::ForwardDiff.Dual) = val(ForwardDiff.value(x))
pmul(a::Vector{T}, b::Vector{T}) where T = (r = zeros(T, length(a)+length(b)-1); for i in eachindex(a), j in eachindex(b); r[i+j-1] += a[i]*b[j]; end; r)
Jp(f::Vector{T}) where T = T[zero(T); [f[i]/i for i in eachindex(f)]]
ev(f, x) = evalpoly(x, f)
sh(f::Vector{T}, x) where T = pmul(T[-x, one(T)], f)
pad(f::Vector{T}, n) where T = T[i <= length(f) ? f[i] : zero(T) for i in 1:n]
nrm(f) = f/sqrt(sum(abs2, f))
"functional (length n, on t^1..t^n) that kills the given polynomials of V_n; second value: leftover after n-1 pivots (zero if the functional exists)"
function kill(vs::Vector{Vector{T}}, n) where T
    m = length(vs); A = zeros(T, m, n); for i in 1:m; v = vs[i]; s = sqrt(sum(abs2, v)); for j in 1:n; j+1 <= length(v) && (A[i,j] = v[j+1]/s); end; end
    pc = Int[]; pr = Int[]
    for k in 1:n-1
        b = -1.0; p = q = 0; for i in 1:m, j in 1:n; (i in pr || j in pc) && continue; a = Float64(abs(val(A[i,j]))); a > b && (b = a; p = i; q = j); end
        (b > 0 && isfinite(b)) || throw(SingularException(k)); push!(pr, p); push!(pc, q); z = inv(A[p,q]); for j in 1:n; A[p,j] *= z; end
        for i in 1:m; i == p && continue; f = A[i,q]; for j in 1:n; A[i,j] -= f*A[p,j]; end; end
    end
    l = only(setdiff(1:n, pc)); nu = zeros(T, n); nu[l] = 1; for k in 1:n-1; nu[pc[k]] = -A[pr[k],l]; end
    nrm(nu), T[A[i,l] for i in 1:m if !(i in pr)]
end
"basis of the common kernel in V_n of functionals (vectors of length >= n)"
function ker(fs::Vector{Vector{T}}, n) where T
    m = length(fs); A = T[fs[i][j] for i in 1:m, j in 1:n]; pc = Int[]
    for k in 1:m
        s = [maximum(abs(val(A[i,j])) for j in 1:n) for i in k:m]; b = -1.0; p = q = 0; for i in k:m, j in 1:n; j in pc && continue; a = Float64(abs(val(A[i,j]))/s[i-k+1]); a > b && (b = a; p = i; q = j); end
        (b > 0 && isfinite(b)) || throw(SingularException(k)); for j in 1:n; A[k,j], A[p,j] = A[p,j], A[k,j]; end; push!(pc, q); z = inv(A[k,q]); for j in 1:n; A[k,j] *= z; end
        for i in 1:m; i == k && continue; f = A[i,q]; for j in 1:n; A[i,j] -= f*A[k,j]; end; end
    end
    out = Vector{T}[]; for l in 1:n; l in pc && continue; v = zeros(T, n+1); v[l+1] = 1; for k in 1:m; v[pc[k]+1] = -A[k,l]; end; push!(out, nrm(v)); end; out
end
ap(nu, f::Vector{T}) where T = sum(nu[j]*f[j+1] for j in 1:min(length(nu), length(f)-1))
Ev(x::T, n) where T = T[x^k for k in 1:n]
Iv(x::T, n) where T = T[x^(k+1)/(k+1) for k in 1:n]
"Gauss-Newton with pseudo-inverse of given rank and damping by the simplified correction"
function newt(f, x; rk, it=40, tol=1e-12, mx=0.5)
    r = f(x); l = 1.0
    for k in 1:it
        M = ForwardDiff.jacobian(f, x); all(isfinite, M) || return x, Inf, zeros(1); S = svd(M); p(r) = -(S.V[:,1:rk]*((S.U[:,1:rk]'*r)./S.S[1:rk])); d = p(r); n = norm(d); n < tol && return x+d, n, S.S; l = min(1.0, 4l, mx/n); ok = false
        for _ in 1:12
            y = x+l*d; g = try f(y) catch; nothing end
            if g !== nothing && all(isfinite, g) && norm(p(g)) < (1-l/4)*n; x = y; r = g; ok = true; break; end; l /= 2
        end
        ok || return x, n, S.S
    end
    x, Inf, zeros(1)
end
