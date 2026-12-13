# Shared mod-p routines for checker B of branch 2 (no code from cgpt/ is used).
using Nemo

const KC = [1, -27, 225, -825, 1485, -1287, 429]   # K = sum KC[j] t^j

# ---------- reading the exact polynomials written by regular.jl ----------
# each line: terms "ek,ex:num/den" separated by ';'
struct QTerms
    t::Vector{Tuple{Int,Int,BigInt,BigInt}}
end
function readqpolys(file)
    out = QTerms[]
    for line in eachline(file)
        ts = Tuple{Int,Int,BigInt,BigInt}[]
        isempty(strip(line)) && (push!(out, QTerms(ts)); continue)
        for term in split(line, ';')
            e, c = split(term, ':')
            ek, ex = parse.(Int, split(e, ','))
            nu, de = parse.(BigInt, split(c, '/'))
            push!(ts, (ek, ex, nu, de))
        end
        push!(out, QTerms(ts))
    end
    out
end
# coefficient matrix mod p: M[i+1, j+1] = coefficient of k^i x^j
function modmat(q::QTerms, p::Int)
    dk = maximum([t[1] for t in q.t]; init=0); dx = maximum([t[2] for t in q.t]; init=0)
    M = zeros(Int, dk + 1, dx + 1)
    for (ek, ex, nu, de) in q.t
        d = mod(de, p); @assert d != 0 "denominator divisible by p"
        M[ek+1, ex+1] = mod(mod(nu, p) * invmod(d, p), p)
    end
    M
end

# evaluate in k at an element k0 of a field F: returns coefficient vector in x (Vector of F elems)
function evalk(M::Matrix{Int}, k0)
    F = parent(k0)
    pw = [one(F)]
    for i in 2:size(M, 1); push!(pw, pw[end] * k0); end
    [sum(F(M[i, j]) * pw[i] for i in 1:size(M, 1) if M[i, j] != 0; init=zero(F)) for j in 1:size(M, 2)]
end
# Int version (prime field), k0 in 0..p-1
function evalk_int(M::Matrix{Int}, k0::Int, p::Int)
    nk, nx = size(M)
    out = zeros(Int, nx)
    for j in 1:nx
        acc = 0
        for i in nk:-1:1
            acc = (acc * k0 + M[i, j]) % p
        end
        out[j] = acc
    end
    out
end
horner_int(c::Vector{Int}, x0::Int, p::Int) = (acc = 0; for i in length(c):-1:1; acc = (acc * x0 + c[i]) % p; end; acc)

# ---------- determinants mod p (Int) ----------
function detmod!(A::Matrix{Int}, p::Int)
    n = size(A, 1)
    d = 1
    @inbounds for c in 1:n
        piv = 0
        for r in c:n
            if A[r, c] != 0; piv = r; break; end
        end
        piv == 0 && return 0
        if piv != c
            for cc in 1:n; A[c, cc], A[piv, cc] = A[piv, cc], A[c, cc]; end
            d = p - d
        end
        d = (d * A[c, c]) % p
        iv = invmod(A[c, c], p)
        for r in c+1:n
            if A[r, c] != 0
                fct = (A[r, c] * iv) % p
                for cc in c:n
                    A[r, cc] = mod(A[r, cc] - fct * A[c, cc], p)
                end
            end
        end
    end
    d
end

# the 7x6 coefficient matrix of Q_2(f) = [f, t f, t^2 f, J f, t J f, J^2 f], rows t^1..t^7,
# f = sum_{i=1}^5 fv[i] t^i; generic over a ring element type via a "div" function
function q2matrix(fv::Vector{T}, inv_int) where T
    z = zero(fv[1])
    g(i) = (1 <= i <= 5) ? fv[i] : z
    Mx = Matrix{T}(undef, 7, 6)
    for r in 1:7
        Mx[r, 1] = g(r)
        Mx[r, 2] = g(r - 1)
        Mx[r, 3] = g(r - 2)
        Mx[r, 4] = g(r - 1) * inv_int(r)                 # J f: coefficient of t^r is f_{r-1}/r
        Mx[r, 5] = g(r - 2) * inv_int(r - 1)             # t J f
        Mx[r, 6] = g(r - 2) * inv_int((r - 1) * r)       # J^2 f
    end
    Mx
end

# signed cofactors m_0..m_6 (delete row j+1, sign (-1)^j), Int version
function cofactors_int(fv::Vector{Int}, p::Int)
    Mx = q2matrix(fv, i -> (i == 0 ? 0 : invmod(i, p)))
    Mx = mod.(Mx, p)
    m = zeros(Int, 7)
    for j in 1:7
        A = Mx[[r for r in 1:7 if r != j], :]
        d = detmod!(copy(A), p)
        m[j] = isodd(j - 1) ? mod(-d, p) : d
    end
    m
end
# field version
function cofactors_F(fv::Vector)
    F = parent(fv[1])
    Mx = q2matrix(fv, i -> (i == 0 ? zero(F) : inv(F(i))))
    m = Vector{typeof(fv[1])}(undef, 7)
    for j in 1:7
        A = matrix(F, Mx[[r for r in 1:7 if r != j], :])
        m[j] = (-1)^(j - 1) * det(A)
    end
    m
end

# discriminant of a polynomial of formal degree n with coefficients a[1..n+1] (ascending), Int mod p,
# requires a[n+1] != 0: disc = (-1)^(n(n-1)/2) Res(f, f') / a_n via Sylvester determinant
function disc_int(a::Vector{Int}, p::Int)
    n = length(a) - 1
    @assert a[end] != 0
    da = [mod(i * a[i+1], p) for i in 1:n]           # derivative coefficients, degree n-1
    N = 2n - 1
    S = zeros(Int, N, N)
    for r in 1:(n-1)                                   # n-1 rows of f
        for (i, c) in enumerate(reverse(a)); S[r, r+i-1] = c; end
    end
    for r in 1:n                                       # n rows of f'
        for (i, c) in enumerate(reverse(da)); S[n-1+r, r+i-1] = c; end
    end
    res = detmod!(S, p)
    s = iseven(div(n * (n - 1), 2)) ? 1 : p - 1
    mod(s * res % p * invmod(a[end], p), p)
end
