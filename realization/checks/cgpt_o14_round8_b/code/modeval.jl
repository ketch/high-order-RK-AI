# Check B, round 8: evaluation of H'(k0, X0) = Res_D(E, Res_c(P, Q)) modulo a prime p < 2^31 (own code).
# E, P, Q from setup.jl, scaled to primitive integer polynomials.
include(joinpath(@__DIR__, "setup.jl"))

# integer-primitive version of a QQ mpoly
function zprim(p)
    d = reduce(lcm, [denominator(c) for c in coefficients(p)])
    q = p * d
    g = reduce(gcd, [numerator(c) for c in coefficients(q)])
    divexact(q, QQ(g))
end

# table of a polynomial in (k, X, D, c): Dict (dD, dc) => matrix of integer coefficients [k^i X^j]
function table(p)
    tb = Dict{Tuple{Int,Int},Matrix{BigInt}}()
    dk, dX = degree(p, 1), degree(p, 2)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        key = (ex[3], ex[4])
        m = get!(tb, key, zeros(BigInt, dk + 1, dX + 1))
        m[ex[1]+1, ex[2]+1] += BigInt(numerator(cf))
        denominator(cf) == 1 || error("non-integral")
    end
    tb
end

struct Curve
    E::Dict{Tuple{Int,Int},Matrix{BigInt}}
    P::Dict{Tuple{Int,Int},Matrix{BigInt}}
    Q::Dict{Tuple{Int,Int},Matrix{BigInt}}
end

function make_curve()
    S = build()
    E = zprim(divexact(S.E, S.gE)); P = zprim(S.P); Q = zprim(S.Q)
    Curve(table(E), table(P), table(Q)), S, E, P, Q
end

@inline mulm(a::Int, b::Int, p::Int) = (a * b) % p
@inline addm(a::Int, b::Int, p::Int) = (s = a + b; s >= p ? s - p : s)
@inline subm(a::Int, b::Int, p::Int) = (s = a - b; s < 0 ? s + p : s)
function powm(a::Int, e::Int, p::Int)
    r = 1; a = mod(a, p)
    while e > 0
        if e & 1 == 1; r = mulm(r, a, p); end
        a = mulm(a, a, p); e >>= 1
    end
    r
end
invm(a::Int, p::Int) = (a == 0 && error("inverse of 0"); powm(a, p - 2, p))

# reduce a table at k = k0 mod p: Dict key => Vector{Int} (coefficients in X)
function at_k(tb, k0::Int, p::Int)
    out = Dict{Tuple{Int,Int},Vector{Int}}()
    for (key, m) in tb
        dk, dX = size(m)
        v = zeros(Int, dX)
        for j in 1:dX
            acc = 0
            for i in dk:-1:1
                acc = addm(mulm(acc, k0, p), Int(mod(m[i, j], p)), p)
            end
            v[j] = acc
        end
        out[key] = v
    end
    out
end
function hornerX(v::Vector{Int}, x::Int, p::Int)
    acc = 0
    for j in length(v):-1:1
        acc = addm(mulm(acc, x, p), v[j], p)
    end
    acc
end

# --- algebra A = F_p[D]/(D^3 + m2 D^2 + m1 D + m0): elements NTuple{3,Int} (a0, a1, a2)
struct Alg
    m0::Int; m1::Int; m2::Int; p::Int
end
function amul(A::Alg, a::NTuple{3,Int}, b::NTuple{3,Int})
    p = A.p
    c0 = mulm(a[1], b[1], p)
    c1 = addm(mulm(a[1], b[2], p), mulm(a[2], b[1], p), p)
    c2 = addm(addm(mulm(a[1], b[3], p), mulm(a[2], b[2], p), p), mulm(a[3], b[1], p), p)
    c3 = addm(mulm(a[2], b[3], p), mulm(a[3], b[2], p), p)
    c4 = mulm(a[3], b[3], p)
    # D^4 = D * D^3 = D*(-m2 D^2 - m1 D - m0); reduce c4 D^4 then c3 D^3
    # D^3 = -m2 D^2 - m1 D - m0
    c3 = subm(c3, mulm(c4, A.m2, p), p); c2 = subm(c2, mulm(c4, A.m1, p), p); c1 = subm(c1, mulm(c4, A.m0, p), p)
    c2 = subm(c2, mulm(c3, A.m2, p), p); c1 = subm(c1, mulm(c3, A.m1, p), p); c0 = subm(c0, mulm(c3, A.m0, p), p)
    (c0, c1, c2)
end
aadd(A::Alg, a, b) = (addm(a[1], b[1], A.p), addm(a[2], b[2], A.p), addm(a[3], b[3], A.p))
asub(A::Alg, a, b) = (subm(a[1], b[1], A.p), subm(a[2], b[2], A.p), subm(a[3], b[3], A.p))
aiszero(a) = a[1] == 0 && a[2] == 0 && a[3] == 0
# multiplication matrix columns: a, a*D, a*D^2
function amat(A::Alg, a)
    c1 = a; c2 = amul(A, a, (0, 1, 0)); c3 = amul(A, c2, (0, 1, 0))
    [c1[1] c2[1] c3[1]; c1[2] c2[2] c3[2]; c1[3] c2[3] c3[3]]
end
function det3m(M, p)
    t1 = mulm(M[1, 1], subm(mulm(M[2, 2], M[3, 3], p), mulm(M[2, 3], M[3, 2], p), p), p)
    t2 = mulm(M[1, 2], subm(mulm(M[2, 1], M[3, 3], p), mulm(M[2, 3], M[3, 1], p), p), p)
    t3 = mulm(M[1, 3], subm(mulm(M[2, 1], M[3, 2], p), mulm(M[2, 2], M[3, 1], p), p), p)
    addm(subm(t1, t2, p), t3, p)
end
anorm(A::Alg, a) = det3m(amat(A, a), A.p)
# inverse via adjugate: x = M^{-1} e1
function ainv(A::Alg, a)
    p = A.p
    M = amat(A, a)
    d = det3m(M, p)
    d == 0 && return nothing
    id = invm(d, p)
    # first column of adjugate: cofactors C11, C21, C31 (adj[i,1] = C_{1i})
    x0 = subm(mulm(M[2, 2], M[3, 3], p), mulm(M[2, 3], M[3, 2], p), p)
    x1 = subm(mulm(M[2, 3], M[3, 1], p), mulm(M[2, 1], M[3, 3], p), p)
    x2 = subm(mulm(M[2, 1], M[3, 2], p), mulm(M[2, 2], M[3, 1], p), p)
    (mulm(x0, id, p), mulm(x1, id, p), mulm(x2, id, p))
end
apow(A::Alg, a, e::Int) = (r = (1, 0, 0); for _ in 1:e; r = amul(A, r, a); end; r)

# resultant Res(B, Avec) over the algebra, actual degrees, unit leading coefficients required.
# Res(B, A) = lc(B)^(deg A - deg r) Res(B, r);  Res(B, r) = (-1)^(deg B deg r) Res(r, B);  Res(B, const a) = a^deg B
function ares(Al::Alg, B::Vector{NTuple{3,Int}}, Av::Vector{NTuple{3,Int}})
    p = Al.p
    B = copy(B); Av = copy(Av)
    while length(B) > 0 && aiszero(B[end]); pop!(B); end
    while length(Av) > 0 && aiszero(Av[end]); pop!(Av); end
    (isempty(B) || isempty(Av)) && return (0, 0, 0)
    acc = (1, 0, 0)
    while true
        dB = length(B) - 1; dA = length(Av) - 1
        if dB == 0
            return amul(Al, acc, apow(Al, B[1], dA))
        end
        if dA == 0
            return amul(Al, acc, apow(Al, Av[1], dB))
        end
        if dA < dB
            # Res(B, A) = (-1)^(dA dB) Res(A, B)
            if isodd(dA * dB); acc = asub(Al, (0, 0, 0), acc); end
            B, Av = Av, B
            continue
        end
        lb = B[end]
        il = ainv(Al, lb)
        il === nothing && return nothing
        r = copy(Av)
        while length(r) - 1 >= dB
            q = amul(Al, r[end], il)
            sh = length(r) - 1 - dB
            for i in 0:dB
                r[sh+i+1] = asub(Al, r[sh+i+1], amul(Al, q, B[i+1]))
            end
            pop!(r)
            while length(r) > 0 && aiszero(r[end]); pop!(r); end
            length(r) == 0 && break
        end
        isempty(r) && return (0, 0, 0)
        dr = length(r) - 1
        acc = amul(Al, acc, apow(Al, lb, dA - dr))
        # now Res(B, r) = (-1)^(dB dr) Res(r, B)
        if isodd(dB * dr); acc = asub(Al, (0, 0, 0), acc); end
        Av = B; B = r
    end
end

# H'(k0, X0) = Res_D(E, Res_c(P, Q)) with formal degrees (E: 3 in D, P: 6 in c, Q: 7 in c, R: 39 in D)
# returns nothing if a required leading coefficient is not a unit
function Hval(Ek, Pk, Qk, X0::Int, p::Int)
    e = [hornerX(get(Ek, (d, 0), Int[]), X0, p) for d in 0:3]
    e[4] == 0 && return nothing
    il = invm(e[4], p)
    Al = Alg(mulm(e[1], il, p), mulm(e[2], il, p), mulm(e[3], il, p), p)
    Pc = Vector{NTuple{3,Int}}(undef, 7); Qc = Vector{NTuple{3,Int}}(undef, 8)
    for j in 0:6
        v = [hornerX(get(Pk, (d, j), Int[]), X0, p) for d in 0:3]
        Pc[j+1] = aadd(Al, (v[1], v[2], v[3]), amul(Al, (v[4], 0, 0), (0, 0, 0)) )
        Pc[j+1] = reduce_cubic(Al, v)
    end
    for j in 0:7
        v = [hornerX(get(Qk, (d, j), Int[]), X0, p) for d in 0:3]
        Qc[j+1] = reduce_cubic(Al, v)
    end
    ainv(Al, Pc[7]) === nothing && return nothing
    ainv(Al, Qc[8]) === nothing && return nothing
    # Res_c(P, Q) with P as first argument: Res(P, Q)
    R = ares(Al, Pc, Qc)
    R === nothing && return nothing
    mulm(powm(e[4], 39, p), anorm(Al, R), p)
end
# v0 + v1 D + v2 D^2 + v3 D^3 reduced
function reduce_cubic(Al::Alg, v)
    p = Al.p
    (subm(v[1], mulm(v[4], Al.m0, p), p), subm(v[2], mulm(v[4], Al.m1, p), p), subm(v[3], mulm(v[4], Al.m2, p), p))
end

# Lagrange-free interpolation: Newton divided differences mod p, returns coefficient vector (ascending)
function interp(xs::Vector{Int}, ys::Vector{Int}, p::Int)
    n = length(xs)
    c = copy(ys)
    for j in 2:n
        for i in n:-1:j
            c[i] = mulm(subm(c[i], c[i-1], p), invm(subm(xs[i], xs[i-j+1], p), p), p)
        end
    end
    # convert Newton form to monomial
    poly = zeros(Int, n)
    poly[1] = c[n]
    deg = 0
    for i in n-1:-1:1
        # poly = poly * (X - xs[i]) + c[i]
        newp = zeros(Int, n)
        for d in 0:deg
            newp[d+2] = addm(newp[d+2], poly[d+1], p)
            newp[d+1] = subm(newp[d+1], mulm(poly[d+1], xs[i], p), p)
        end
        newp[1] = addm(newp[1], c[i], p)
        poly = newp; deg += 1
    end
    poly
end
