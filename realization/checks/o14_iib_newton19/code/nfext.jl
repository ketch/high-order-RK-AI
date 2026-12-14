# Number-field utilities on top of Nemo (which has no factorization over number fields):
#  - factor a squarefree polynomial over L = Q(a) by Trager's norm method;
#  - adjoin a root of an irreducible factor: absolute field L' = Q(w), w = root + lambda*a, with the embedding of L.
# Fields are represented as (K, gen) with K an AbsSimpleNumField, or QQ itself.
using Nemo

const QQx, QQxv = polynomial_ring(QQ, "x")

isQQ(K) = K === QQ

# coefficients of an element of K as a rational polynomial in the generator
elt_poly(K, z) = isQQ(K) ? QQx(z) : QQx(QQFieldElem[coeff(z, i) for i in 0:degree(K)-1])

# norm of g(y - lam*a) over Q, g in K[y]
function norm_shift(K, g, lam)
    if isQQ(K)
        Qy, yy = polynomial_ring(QQ, "y")
        return Qy([coeff(g, i) for i in 0:degree(g)])(yy + 0 * lam), yy
    end
    m = defining_polynomial(K)
    Qy, yy = polynomial_ring(QQ, "y")
    Qyx, xx = polynomial_ring(Qy, "x")
    # G(x, y) = g with a -> x, evaluated at y - lam*x
    G = zero(Qyx)
    for i in 0:degree(g)
        ci = elt_poly(K, coeff(g, i))
        cix = sum(coeff(ci, e) * xx^e for e in 0:degree(ci); init = zero(Qyx))
        G += cix * (Qyx(yy) - lam * xx)^i
    end
    M = sum(coeff(m, e) * xx^e for e in 0:degree(m))
    resultant(M, G), yy
end

# factor squarefree g in K[y] (K = QQ or number field) into irreducibles over K
function factor_over(K, g)
    if isQQ(K)
        return [f for (f, e) in factor(g)]
    end
    Ky = parent(g)
    y = gen(Ky); a = gen(K)
    for lam in 0:20
        N, yy = norm_shift(K, g, lam)
        if degree(gcd(N, derivative(N))) == 0
            out = typeof(g)[]
            for (Ni, e) in factor(N)
                # gcd over K of g(y - lam a) and Ni(y); then shift back
                gs = g(y - lam * a)
                Nk = Ky(typeof(zero(K))[K(coeff(Ni, i)) for i in 0:degree(Ni)])
                h = gcd(gs, Nk)
                degree(h) == 0 && continue
                push!(out, divexact(h(y + lam * a), leading_coefficient(h)))
            end
            @assert sum(degree.(out)) == degree(g)
            return out
        end
    end
    error("no squarefree norm")
end

# adjoin a root of irreducible g (deg >= 2) over K: returns (K2, phi, root) with phi: K -> K2 embedding
function adjoin_root(K, g)
    degree(g) == 1 && return (K, x -> x, -coeff(g, 0) // coeff(g, 1))
    if isQQ(K)
        gm = divexact(g, leading_coefficient(g))
        K2, w = number_field(QQx([coeff(gm, i) for i in 0:degree(gm)]), "w")
        return (K2, x -> K2(x), w)
    end
    a = gen(K)
    for lam in 1:30
        N, yy = norm_shift(K, g, lam)
        degree(gcd(N, derivative(N))) == 0 || continue
        fN = factor(N)
        @assert length(fN) == 1 "norm of an irreducible polynomial should be a power of an irreducible"
        K2, w = number_field(QQx([coeff(N, i) for i in 0:degree(N)]) * inv(leading_coefficient(N)), "w")
        # a in K2: gcd over K2 of m(x) and g(x, w - lam x)
        K2x, xx = polynomial_ring(K2, "x")
        m = defining_polynomial(K)
        M = K2x(typeof(zero(K2))[K2(coeff(m, i)) for i in 0:degree(m)])
        Gx = zero(K2x)
        for i in 0:degree(g)
            ci = elt_poly(K, coeff(g, i))
            Gx += K2x(typeof(zero(K2))[K2(coeff(ci, e)) for e in 0:degree(ci)]) * (K2(w) - lam * xx)^i
        end
        h = gcd(M, Gx)
        @assert degree(h) == 1
        theta = -coeff(h, 0) // coeff(h, 1)
        phi = x -> begin
            p = elt_poly(K, x)
            sum(K2(coeff(p, e)) * theta^e for e in 0:degree(p); init = zero(K2))
        end
        root = w - lam * theta
        # check
        @assert iszero(sum(phi(coeff(g, i)) * root^i for i in 0:degree(g)))
        return (K2, phi, root)
    end
    error("adjoin_root failed")
end
