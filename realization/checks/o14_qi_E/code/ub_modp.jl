# Own computation (no resultant routine) of u_b mod p, where over Z
#   r   = det Syl_Y(D, R1)  with formal Y-degrees (3, 18),
#   u_b = det Syl_c(W, r)   with formal c-degrees (21, 228),
# by evaluation at b0 = 0..5418, c0 = 0..228 and interpolation (proved bounds: deg_c r <= 228, deg_b u_b <= 5418,
# weighted-degree argument in weights.jl).  Then: the coefficient of b^5418 mod p, comparison with FLINT's
# resultant, and gcd(lc_c(W), u_b) mod p (own Euclid).
include("parse.jl")
const p = parse(Int, ARGS[1])
@assert p < 2^31
mulm(a::Int, b::Int) = (a * b) % p
addm(a::Int, b::Int) = (a + b) % p
subm(a::Int, b::Int) = (a - b + p) % p
powm(a::Int, n::Int) = powermod(a, n, p)
invm(a::Int) = (a % p == 0 && error("not invertible"); powermod(a, p - 2, p))

function detm!(M::Matrix{Int})
    n = size(M, 1); d = 1
    @inbounds for col in 1:n
        piv = 0
        for i in col:n
            if M[i, col] != 0; piv = i; break; end
        end
        piv == 0 && return 0
        if piv != col
            for j in 1:n; M[col, j], M[piv, j] = M[piv, j], M[col, j]; end
            d = p - d
        end
        d = mulm(d, M[col, col])
        iv = invm(M[col, col])
        for i in col+1:n
            f = M[i, col]
            f == 0 && continue
            f = mulm(f, iv)
            for j in col:n
                M[i, j] = subm(M[i, j], mulm(f, M[col, j]))
            end
        end
    end
    d % p
end

# Sylvester matrix of f (formal degree m) and g (formal degree n); coefficient vectors ascending (length m+1, n+1)
function sylv(f::Vector{Int}, g::Vector{Int}, m::Int, n::Int)
    N = m + n; S = zeros(Int, N, N)
    for i in 1:n, k in 0:m
        S[i, i + m - k] = f[k + 1]          # row i: x^(n-i) f, columns = powers N-1 .. 0
    end
    for i in 1:m, k in 0:n
        S[n + i, i + n - k] = g[k + 1]
    end
    S
end

# Newton interpolation at nodes 0..n
function interp(vals::Vector{Int})
    n = length(vals); a = copy(vals)
    for j in 1:n-1, i in n:-1:j+1
        a[i] = mulm(subm(a[i], a[i-1]), invm(j))       # nodes x_k = k-1, x_i - x_{i-j} = j
    end
    # convert Newton form sum a_i prod_{k<i}(x - x_k) to monomial coefficients
    coef = zeros(Int, n)
    for i in n:-1:1
        # coef = coef * (x - x_{i-1}) + a_i   (x_{i-1} = i-1)
        newc = zeros(Int, n)
        for k in 1:n-1
            newc[k+1] = addm(newc[k+1], coef[k])
            newc[k] = subm(newc[k], mulm(coef[k], i - 1))
        end
        newc[1] = addm(newc[1], a[i])
        coef = newc
    end
    coef
end

const V = ["Y", "c", "b"]
R, (Y, c, b) = polynomial_ring(ZZ, V; internal_ordering=:degrevlex)
P = read_b1(R, "../in/b1_polys.txt", V)
W, D = P["W"], P["Ds"]
R1 = to_poly(R, read("../in/R1_Q.txt", String), V)
terms(f) = [(Int(mod(BigInt(cc), p)), Int.(e)) for (cc, e) in zip(coefficients(f), exponent_vectors(f))]
tW, tD, tR1 = terms(W), terms(D), terms(R1)
@assert degree(D, 1) == 3 && degree(R1, 1) == 18 && degree(W, 2) == 21 && degree(W, 1) <= 0
# specialize b = b0: array [iY+1, jc+1]
function spec(tf, b0, dy, dc)
    A = zeros(Int, dy + 1, dc + 1)
    for (cf, e) in tf
        A[e[1]+1, e[2]+1] = addm(A[e[1]+1, e[2]+1], mulm(cf, powm(b0, e[3])))
    end
    A
end
horner(v::AbstractVector{Int}, x::Int) = (s = 0; for k in length(v):-1:1; s = addm(mulm(s, x), v[k]); end; s)
const NC = 228; const NB = 5418
t0 = time()
ubvals = zeros(Int, NB + 1)
for b0 in 0:NB
    Ds = spec(tD, b0, 3, 6); Rs = spec(tR1, b0, 18, 40); Ws = spec(tW, b0, 0, 21)
    rv = zeros(Int, NC + 1)
    for c0 in 0:NC
        dY = [horner(view(Ds, i, :), c0) for i in 1:4]
        rY = [horner(view(Rs, i, :), c0) for i in 1:19]
        rv[c0 + 1] = detm!(sylv(dY, rY, 3, 18))
    end
    rc = interp(rv)                         # r(b0, c), ascending in c
    ubvals[b0 + 1] = detm!(sylv(vec(Ws[1, :]), rc, 21, NC))
    if b0 % 500 == 0
        println("b0 = $b0, ", round(time() - t0, digits=1), " s"); flush(stdout)
    end
end
ub = interp(ubvals)
println("u_b mod p: coefficient of b^5418 = ", ub[end], " (nonzero: ", ub[end] != 0, ")")
open("../out/ub_mod_$(p).txt", "w") do io; println(io, join(ub, " ")); end
# comparison with FLINT
Fp = Native.GF(ZZ(p))
Rp, _ = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
uf = resultant(red(W), resultant(red(D), red(R1), 1), 2)
ufl = [Int(lift(coeff(uf, [0, 0, k]))) for k in 0:NB]
println("FLINT u_b equals own u_b up to sign: ", ufl == ub || ufl == [(p - x) % p for x in ub])
# gcd(lc_c(W), u_b) mod p by Euclid
lcW = zeros(Int, 22)
for (cf, e) in tW
    e[2] == 21 && (lcW[e[3] + 1] = addm(lcW[e[3] + 1], cf))
end
trim(v) = (while length(v) > 1 && v[end] == 0; pop!(v); end; v)
function prem(a::Vector{Int}, bb::Vector{Int})
    a = copy(a); bb = trim(copy(bb)); db = length(bb) - 1; ib = invm(bb[end])
    while length(trim(a)) - 1 >= db && !(length(a) == 1 && a[1] == 0)
        da = length(a) - 1; f = mulm(a[end], ib)
        for k in 0:db; a[da - db + k + 1] = subm(a[da - db + k + 1], mulm(f, bb[k + 1])); end
        trim(a)
    end
    a
end
function gcdm(a, bb)
    a = trim(copy(a)); bb = trim(copy(bb))
    while !(length(bb) == 1 && bb[1] == 0)
        a, bb = bb, prem(a, bb)
    end
    a
end
g = gcdm(ub, lcW)
println("lc_c(W) = coefficient of c^21 in W, degree ", length(trim(copy(lcW))) - 1, "; gcd(lc_c(W), u_b) mod p has degree ", length(g) - 1)
println("total ", round(time() - t0, digits=1), " s")
