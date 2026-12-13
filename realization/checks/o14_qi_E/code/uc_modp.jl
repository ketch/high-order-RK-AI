# Own computation (no resultant routine) of u_c mod p at one prime, as a cross-check of FLINT's resultant:
#   r   = det Syl_Y(D, R1; 3, 18),   u_c = det Syl_b(W, r; 21, 258),
# by evaluation at c0 = 0..10206, b0 = 0..258 and interpolation (proved bounds deg_b r <= 258,
# deg_c u_c <= 10206 in weights.jl).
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
@assert degree(D, 1) == 3 && degree(R1, 1) == 18 && degree(W, 3) == 21 && degree(W, 1) <= 0
# specialize c = c0: array [iY+1, kb+1]
function specc(tf, c0, dy, db)
    A = zeros(Int, dy + 1, db + 1)
    for (cf, e) in tf
        A[e[1]+1, e[3]+1] = addm(A[e[1]+1, e[3]+1], mulm(cf, powm(c0, e[2])))
    end
    A
end
horner(v::AbstractVector{Int}, x::Int) = (s = 0; for k in length(v):-1:1; s = addm(mulm(s, x), v[k]); end; s)
const NBr = 258; const NCu = 10206      # deg_b r <= 258, deg_c u_c <= 10206 (weights.jl)
t0 = time()
ucvals = zeros(Int, NCu + 1)
for c0 in 0:NCu
    Ds = specc(tD, c0, 3, 9); Rs = specc(tR1, c0, 18, 44); Ws = specc(tW, c0, 0, 21)
    rv = zeros(Int, NBr + 1)
    for b0 in 0:NBr
        dY = [horner(view(Ds, i, :), b0) for i in 1:4]
        rY = [horner(view(Rs, i, :), b0) for i in 1:19]
        rv[b0 + 1] = detm!(sylv(dY, rY, 3, 18))
    end
    rb = interp(rv)                         # r(b, c0), ascending in b
    ucvals[c0 + 1] = detm!(sylv(vec(Ws[1, :]), rb, 21, NBr))
    if c0 % 1000 == 0
        println("c0 = $c0, ", round(time() - t0, digits=1), " s"); flush(stdout)
    end
end
uc = interp(ucvals)
top = findlast(!=(0), uc) - 1
println("own u_c mod p: degree ", top, ", coefficient of c^7396 = ", uc[7397])
Fp = Native.GF(ZZ(p))
Rp, _ = polynomial_ring(Fp, V; internal_ordering=:degrevlex)
red(f) = map_coefficients(x -> Fp(x), f; parent=Rp)
uf = resultant(red(W), resultant(red(D), red(R1), 1), 3)
ufl = [Int(lift(coeff(uf, [0, k, 0]))) for k in 0:NCu]
println("FLINT u_c equals own u_c up to sign: ", ufl == uc || ufl == [(p - x) % p for x in uc])
println("total ", round(time() - t0, digits=1), " s")
