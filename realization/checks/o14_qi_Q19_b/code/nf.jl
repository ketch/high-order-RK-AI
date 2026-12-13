# Number-field utilities (absolute fields only, Nemo without Hecke):
# factoring over a number field (Yun squarefree decomposition + Trager's norm method) and
# adjoining a root of an irreducible polynomial (primitive element by Trager's shift).
using Nemo
const Fld = Union{QQField, AbsSimpleNumField}

absdeg(K::QQField) = 1
absdeg(K::AbsSimpleNumField) = degree(K)

# representation of an element as a rational polynomial in the generator
qrep(c::AbsSimpleNumFieldElem) = parent(defining_polynomial(parent(c)))(c)

# map an element of K into K2, given the image of gen(K) in K2 (nothing when K = QQ)
mapel(c::QQFieldElem, K2, img) = K2(c)
function mapel(c::AbsSimpleNumFieldElem, K2, img)
    p = qrep(c)
    r = zero(K2)
    for i in degree(p):-1:0
        r = r * img + K2(coeff(p, i))
    end
    r
end
function mappoly(P, R2, img)
    R2([mapel(coeff(P, i), base_ring(R2), img) for i in 0:degree(P)])
end

# Yun: squarefree decomposition over a field of characteristic 0; returns [(g_i, i)]
function yun(f)
    f = divexact(f, leading_coefficient(f))
    out = Tuple{typeof(f), Int}[]
    df = derivative(f)
    a = gcd(f, df)
    b = divexact(f, a); c = divexact(df, a); d = c - derivative(b)
    i = 1
    while degree(b) > 0
        g = gcd(b, d)
        g = divexact(g, leading_coefficient(g))
        degree(g) > 0 && push!(out, (g, i))
        b = divexact(b, g); c = divexact(d, g); d = c - derivative(b)
        i += 1
    end
    out
end

# norm of psi(Z - c*theta) over Q, by interpolation (psi squarefree over K, monic)
function trager_norm(psi, c::Int)
    K = base_ring(parent(psi)); th = gen(K); n = degree(K); d = degree(psi)
    Qz, Z = polynomial_ring(QQ, "Z")
    xs = QQFieldElem[]; ys = QQFieldElem[]
    for z0 in 0:n*d
        push!(xs, QQ(z0)); push!(ys, norm(evaluate(psi, K(z0) - c * th)))
    end
    N = interpolate(Qz, xs, ys)
    @assert degree(N) == n * d
    N
end

# irreducible factors of a squarefree monic psi over K
function trager_factor_sqfree(psi)
    K = base_ring(parent(psi))
    K isa QQField && return [g for (g, e) in factor(psi)]
    degree(psi) == 1 && return [psi]
    th = gen(K)
    for c in [0, 1, -1, 2, -2, 3, -3, 4, 5, 7, 11]
        N = trager_norm(psi, c)
        degree(gcd(N, derivative(N))) == 0 || continue
        out = typeof(psi)[]
        Kz = parent(psi)
        for (Ni, e) in factor(N)
            @assert e == 1
            # N_i(Z + c theta) as a polynomial over K
            sh = Kz([K(0)]); Zg = gen(Kz)
            for i in degree(Ni):-1:0
                sh = sh * (Zg + c * th) + K(coeff(Ni, i))
            end
            g = gcd(psi, sh)
            g = divexact(g, leading_coefficient(g))
            degree(g) > 0 && push!(out, g)
        end
        @assert sum(degree(g) for g in out) == degree(psi)
        return out
    end
    error("no squarefree Trager shift found")
end

# all irreducible factors with multiplicities (monic) over K
function factor_over(psi)
    K = base_ring(parent(psi))
    if K isa QQField
        return [(divexact(g, leading_coefficient(g)), e) for (g, e) in factor(psi) if degree(g) > 0]
    end
    out = Tuple{typeof(psi), Int}[]
    for (g, e) in yun(psi)
        for h in trager_factor_sqfree(g)
            push!(out, (h, e))
        end
    end
    out
end

# adjoin a root xi of the irreducible monic psi over K. Returns (K2, img, xi):
# img = image of gen(K) in K2 (nothing if K = QQ), xi in K2 with psi(xi) = 0.
function extend(psi)
    K = base_ring(parent(psi))
    if degree(psi) == 1
        return (K, K isa QQField ? nothing : gen(K), -coeff(psi, 0) // coeff(psi, 1))
    end
    if K isa QQField
        K2, a = number_field(psi, "a"; cached = false)
        return (K2, nothing, a)
    end
    th = gen(K); m = defining_polynomial(K); n = degree(K); d = degree(psi)
    Kz = parent(psi); Zv = gen(Kz)
    psim = divexact(psi, leading_coefficient(psi))
    for c in [1, -1, 2, -2, 3, -3, 5, 7, 11, 13]
        N = trager_norm(psi, c)
        degree(gcd(N, derivative(N))) == 0 || continue
        K2, eta = number_field(divexact(N, leading_coefficient(N)), "b"; cached = false)
        # theta as a polynomial in eta, by linear algebra in the tower K[Z]/(psi), basis theta^a Z^b:
        # coordinates of eta^i = (Z + c theta)^i, i < n d; solve for the coordinates of theta.
        nd = n * d
        coords(p) = begin           # p in K[Z] reduced mod psim -> vector of length n*d over Q
            vec = [zero(QQ) for _ in 1:nd]
            for b in 0:d-1
                cb = coeff(p, b); iszero(cb) && continue
                q = qrep(cb)
                for a in 0:n-1; vec[b*n + a + 1] = coeff(q, a); end
            end
            vec
        end
        etaT = Zv + c * th
        M = zero_matrix(QQ, nd, nd)
        pw = one(Kz)
        for i in 0:nd-1
            cv = coords(pw)
            for r in 1:nd; M[r, i+1] = cv[r]; end
            pw = rem(pw * etaT, psim)
        end
        rhs = zero_matrix(QQ, nd, 1); rhs[2, 1] = one(QQ)      # theta = theta^1 Z^0 (requires n >= 2)
        sol = solve(M, rhs; side = :right)
        img = sum(sol[i+1, 1] * eta^i for i in 0:nd-1)
        xi = eta - c * img
        # checks: m(img) = 0, psi(xi) = 0 in K2
        @assert iszero(sum(K2(coeff(m, i)) * img^i for i in 0:degree(m)))
        @assert iszero(sum(mapel(coeff(psi, l), K2, img) * xi^l for l in 0:degree(psi)))
        return (K2, img, xi)
    end
    error("no primitive element shift found")
end
