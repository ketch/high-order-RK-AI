# Exact rational Newton-Puiseux expansions (Duval's substitution) over number fields, own code.
# Fields: Nemo AbsSimpleNumField. Roots of polynomials over a field K are adjoined with a
# Trager-type construction done by linear algebra: in the Q-algebra B = K[Y]/(phi) (phi squarefree)
# the element z = Y + c*theta has a squarefree characteristic polynomial N for suitable integer c;
# then B = Q[z]/(N), the irreducible factors N_i of N over Q are the fields K[Y]/(phi_i), and
# theta, Y are polynomials in z (solved from the power basis of z).
using Nemo

const QX, QXv = polynomial_ring(QQ, "X")

# image of a in K' given the image of gen(K)
function embed(a, img)
    K2 = parent(img)
    K = parent(a)
    r = zero(K2)
    for i in degree(K)-1:-1:0
        r = r * img + K2(coeff(a, i))
    end
    return r
end

coords(a, n) = [coeff(a, i) for i in 0:n-1]

# phi: Vector of K elements (coefficients of Y^0..Y^d), squarefree over K, d >= 1.
# returns list of (K', img of gen(K), root xi in K')
function adjoin_roots(phi::Vector)
    K = parent(phi[1])
    n = degree(K)
    d = length(phi) - 1
    @assert !iszero(phi[end])
    if d == 1
        return [(K, gen(K), -phi[1] // phi[2])]
    end
    lcinv = inv(phi[end])
    mon = [c * lcinv for c in phi]           # monic
    th = gen(K)
    N = n * d
    # element of B: Vector of d K-elements; coordinate vector of length N (index a + n*b for theta^a Y^b)
    tovec(e) = vcat([coords(e[b+1], n) for b in 0:d-1]...)
    function mulY(e)   # multiply by Y modulo the monic phi
        top = e[d]
        out = Vector{typeof(th)}(undef, d)
        out[1] = -top * mon[1]
        for b in 2:d
            out[b] = e[b-1] - top * mon[b]
        end
        return out
    end
    for c in 1:200
        mulz(e) = (y = mulY(e); [y[b] + c * th * e[b] for b in 1:d])
        # powers of z applied to 1, used both for the charpoly (Krylov) and to express theta, Y
        one_e = [b == 1 ? one(K) : zero(K) for b in 1:d]
        P = zero_matrix(QQ, N, N)
        e = one_e
        for j in 1:N
            vj = tovec(e)
            for i in 1:N
                P[i, j] = vj[i]
            end
            e = mulz(e)
        end
        # z^N 1 in coordinates; if P invertible, 1 is cyclic and the minimal = char polynomial
        if rank(P) < N
            continue
        end
        zN = tovec(e)
        rhs = matrix(QQ, N, 1, zN)
        sol = solve(P, rhs; side = :right)   # z^N = sum sol_j z^(j-1)
        Npoly = QXv^N - sum(sol[j, 1] * QXv^(j - 1) for j in 1:N)
        if degree(gcd(Npoly, derivative(Npoly))) > 0
            continue
        end
        tvec = matrix(QQ, N, 1, tovec([b == 1 ? th : zero(K) for b in 1:d]))
        yvec = matrix(QQ, N, 1, tovec([b == 2 ? one(K) : zero(K) for b in 1:d]))
        st = solve(P, tvec; side = :right)
        sy = solve(P, yvec; side = :right)
        Rt = sum(st[j, 1] * QXv^(j - 1) for j in 1:N)
        Ry = sum(sy[j, 1] * QXv^(j - 1) for j in 1:N)
        out = []
        for (fac, ex) in factor(Npoly)
            @assert ex == 1
            Kn, z = number_field(fac, "z"; cached = false)
            img = Rt(z)
            xi = Ry(z)
            # verify: xi is a root of phi mapped to Kn, and img satisfies the minimal polynomial of theta
            @assert iszero(defining_polynomial(K)(img))
            @assert iszero(sum(embed(phi[b+1], img) * xi^b for b in 0:d))
            push!(out, (Kn, img, xi))
        end
        @assert sum(degree(o[1]) for o in out) == N
        return out
    end
    error("no separating c found")
end

# ---- polynomials over K as coefficient vectors; gcd, squarefree decomposition ----
function polyK(v::Vector)
    K = parent(v[1])
    R, Y = polynomial_ring(K, "Y"; cached = false)
    return R(v)
end
vecK(p) = [coeff(p, i) for i in 0:degree(p)]

function sqfree_decomp(p)   # Yun; returns Dict multiplicity => squarefree factor (as polys over K)
    out = Dict{Int,typeof(p)}()
    a = p; b = derivative(p)
    c = gcd(a, b)
    w = divexact(a, c)
    y = divexact(b, c)
    z = y - derivative(w)
    i = 1
    while degree(w) > 0
        g = gcd(w, z)
        if degree(g) > 0
            out[i] = g
        end
        w = divexact(w, g)
        y = divexact(z, g)
        z = y - derivative(w)
        i += 1
    end
    @assert sum(k * degree(g) for (k, g) in out) == degree(p)
    return out
end

# ---- dense bivariate arrays F[i+1, j+1] = coeff of s^i y^j ----
embed_arr(F, img) = map(a -> embed(a, img), F)

ords(F) = [begin
    i = findfirst(!iszero, F[:, j]); i === nothing ? typemax(Int) : i - 1
end for j in 1:size(F, 2)]

# lower convex hull of points (j, o_j), j = 0..m, o_m = 0
function lower_hull(o::Vector{Int}, m::Int)
    pts = [(j, o[j+1]) for j in 0:m if o[j+1] < typemax(Int)]
    @assert pts[1][1] == 0 "y = 0 is an exact root (F(s,0) = 0)"
    hull = [pts[1]]
    for pnt in pts[2:end]
        while length(hull) >= 2
            (x1, y1), (x2, y2) = hull[end-1], hull[end]
            # remove hull[end] if it lies on or above the segment hull[end-1] -> pnt
            if (y2 - y1) * (pnt[1] - x1) >= (pnt[2] - y1) * (x2 - x1)
                pop!(hull)
            else
                break
            end
        end
        push!(hull, pnt)
    end
    return hull
end

# substitution s = xi^v S^q, y = xi^u S^p (1 + Y), divided by S^l
function duval_subst(F, p, q, u, v, xi, l)
    K = parent(xi)
    ns, ny = size(F)
    maxS = (ns - 1) * q + (ny - 1) * p - l
    G = [zero(K) for _ in 1:maxS+1, _ in 1:ny]
    binom = [binomial(big(j), big(t)) for j in 0:ny-1, t in 0:ny-1]
    xiinv = inv(xi)
    xpow(e) = e >= 0 ? xi^e : xiinv^(-e)
    for i in 0:ns-1, j in 0:ny-1
        a = F[i+1, j+1]
        iszero(a) && continue
        e = q * i + p * j - l
        @assert e >= 0
        c = a * xpow(v * i + u * j)
        for t in 0:j
            G[e+1, t+1] += c * binom[j+1, t+1]
        end
    end
    # trim trailing zero rows
    last = findlast(i -> any(!iszero, G[i, :]), 1:size(G, 1))
    return G[1:last, :]
end

# ---- truncated power series in S over K (Vector, length P) ----
function smul(a, b, P)
    K = parent(a[1])
    c = [zero(K) for _ in 1:P]
    for i in 1:min(P, length(a))
        iszero(a[i]) && continue
        for j in 1:min(P - i + 1, length(b))
            c[i+j-1] += a[i] * b[j]
        end
    end
    return c
end
function sinv(a, P)
    K = parent(a[1])
    @assert !iszero(a[1])
    b = [zero(K) for _ in 1:P]
    b[1] = inv(a[1])
    for n in 2:P
        s = zero(K)
        for i in 2:min(n, length(a))
            s += a[i] * b[n-i+1]
        end
        b[n] = -s * b[1]
    end
    return b
end
sord(a) = (i = findfirst(!iszero, a); i === nothing ? typemax(Int) : i - 1)

# evaluate G(S, Y(S)) and dG/dY(S, Y(S)) mod S^P (Horner)
function evalG(G, Y, P)
    K = parent(Y[1])
    ny = size(G, 2)
    col(j) = [i <= size(G, 1) ? G[i, j] : zero(K) for i in 1:P]
    val = col(ny)
    der = [zero(K) for _ in 1:P]
    for j in ny-1:-1:1
        der = [x + y for (x, y) in zip(smul(der, Y, P), val)]
        val = [x + y for (x, y) in zip(smul(val, Y, P), col(j))]
    end
    return val, der
end

# root Y(S) with Y(0) = 0 of G(S, Y) = 0, G_Y(0,0) != 0, mod S^P (Newton with doubling); verified
function leaf_root(G, P)
    K = parent(G[1, 1])
    @assert iszero(G[1, 1]) && !iszero(G[1, 2])
    Y = [zero(K) for _ in 1:P]
    prec = 1
    while prec < P
        prec = min(2 * prec, P)
        val, der = evalG(G, Y, prec)
        corr = smul(val, sinv(der, prec), prec)
        for i in 1:prec
            Y[i] -= corr[i]
        end
    end
    val, _ = evalG(G, Y, P)
    @assert all(iszero, val)
    return Y
end
