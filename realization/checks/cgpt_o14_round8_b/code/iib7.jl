# Checker B, round 7: ordinary II-beta source (own code), generic over commutative rings.
# Reuses our round-5/6 checker code core.jl (pairing B, K, D_z, six-moment inverse, local identity,
# reflected plane, L, S, tau) and iibtest.jl (II-beta opening tests).
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "iibtest.jl"))
include(joinpath(@__DIR__, "dual.jl"))
include(joinpath(@__DIR__, "ps.jl"))

# II-beta opening moments at unit scale, from the opening definition (cgpt/order14-24/README.md Section 3 [Q]):
#   N((t - X) t^i) = lam F(t^i), F(h) = h(k) - k^3 (6k^2 - 15k + 10) h(1), i = 1..5,
#   N(J^2 q) = 0, q = t (t-1) (t-1/2) (t-k)  <=>  4 n_6 - (9+6k) n_5 + (5+15k) n_4 - 10k n_3 = 0.
# Write n = n_1 a + lam b (a_1 = 1, b_1 = 0); L(n) = 0 gives the projective solution n = (L b) a - (L a) b.
# (This is k(k-1) times the primitive normalization of the round-7 README; the scale is immaterial.)
function iib_moments(k, X)
    R = parent(k)
    phi = 6 * k^2 - 15 * k + 10
    a = [one(R)]
    b = [zero(R)]
    for i in 1:5
        Fi = k^i - k^3 * phi
        push!(a, X * a[i])
        push!(b, X * b[i] + Fi)
    end
    Lf(v) = 4 * v[6] - (9 + 6 * k) * v[5] + (5 + 15 * k) * v[4] - 10 * k * v[3]
    La, Lb = Lf(a), Lf(b)
    n = Dict{Int,typeof(k)}()
    for j in 1:6
        n[j] = a[j] * Lb - b[j] * La
    end
    return n, La, Lb
end

detm3(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
           M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])

# rows j = 4,5,6 of the local recurrence, linear in (T, s, beta):
#   j(j-1) D T n_{j-2} + j (D s - (j+1)(D+T)) n_{j-1} + ((j+1)(j+2-s) - beta) n_j = 0
function rows456(Dv, n)
    M = Matrix{typeof(Dv)}(undef, 3, 3)
    rhs = Vector{typeof(Dv)}(undef, 3)
    for (r, j) in enumerate(4:6)
        M[r, 1] = j * (j - 1) * Dv * n[j-2] - j * (j + 1) * n[j-1]
        M[r, 2] = j * Dv * n[j-1] - (j + 1) * n[j]
        M[r, 3] = -n[j]
        rhs[r] = j * (j + 1) * Dv * n[j-1] - (j + 1) * (j + 2) * n[j]
    end
    M, rhs
end
function solve_Tsb(Dv, n)
    M, rhs = rows456(Dv, n)
    d = detm3(M)
    id = inv(d)
    sol = typeof(Dv)[]
    for col in 1:3
        Mk = copy(M)
        Mk[:, col] = rhs
        push!(sol, detm3(Mk) * id)
    end
    sol[1], sol[2], sol[3], d
end

# The source system at a point (k, X, D, T, s, beta, c): returns the local-identity residual polynomial
# E = (D_y + 1)(D_z f + s f) - beta f (coefficients of t^0..t^7) with f the polynomial with moments
# B(Jf, t^j) = c^j n_j(k, X), together with f, u and the reflected data.
function source_point(k, X, Dv, Tv, s, be, c, md; want_op = true)
    n, La, Lb = iib_moments(k, X)
    f = f_from(c, n, md)
    y = 1 - c * Dv
    z = 1 - c * Tv
    u, E = local_identity_residual(f, s, be, y, z)
    op = want_op ? opposite(f, u) : nothing
    return (n = n, La = La, Lb = Lb, f = f, u = u, E = E, op = op)
end

# 7 equations (E coefficients of t^1..t^6, tau) as a vector
function system7(k, X, Dv, Tv, s, be, c, md)
    sp = source_point(k, X, Dv, Tv, s, be, c, md)
    [sp.E[2:7]; sp.op.tau], sp
end

# Jacobian of system7 in (k, X, D, T, s, beta, c) at a point over a ring A, by dual numbers
function jacobian7(vals, md)
    A = parent(vals[1])
    DR = DualRing(A)
    J = Matrix{typeof(vals[1])}(undef, 7, 7)
    for i in 1:7
        dv = [Dual(vals[m], m == i ? one(A) : zero(A), DR) for m in 1:7]
        eqs, _ = system7(dv..., md)
        for r in 1:7
            J[r, i] = eqs[r].b
        end
    end
    J
end

# determinant over a ring with unit pivots only (Gaussian elimination); errors if a column has no unit pivot
function det_unitpivots(Ain::Matrix)
    A = copy(Ain)
    n = size(A, 1)
    d = one(parent(A[1, 1]))
    for kk in 1:n
        piv = findfirst(i -> is_unit(A[i, kk]), kk:n)
        piv === nothing && error("no unit pivot in column $kk")
        piv += kk - 1
        if piv != kk
            A[kk, :], A[piv, :] = A[piv, :], A[kk, :]
            d = -d
        end
        d *= A[kk, kk]
        il = inv(A[kk, kk])
        for i in kk+1:n
            fct = A[i, kk] * il
            iszero(fct) && continue
            for j in kk:n
                A[i, j] -= fct * A[kk, j]
            end
        end
    end
    d
end

# ---- polynomials in an auxiliary variable over a ring (coefficient vectors, index = degree + 1) ----
function vtrim(a)
    b = copy(a)
    while length(b) > 1 && iszero(b[end])
        pop!(b)
    end
    b
end
function vadd(a, b)
    n = max(length(a), length(b))
    z = zero(parent(a[1]))
    [(i <= length(a) ? a[i] : z) + (i <= length(b) ? b[i] : z) for i in 1:n]
end
vneg(a) = [-x for x in a]
vsub(a, b) = vadd(a, vneg(b))
vscal(x, a) = [x * y for y in a]
function vmul(a, b)
    R = parent(a[1])
    c = [zero(R) for _ in 1:(length(a)+length(b)-1)]
    for i in eachindex(a), j in eachindex(b)
        c[i+j-1] += a[i] * b[j]
    end
    c
end
# remainder modulo b with unit leading coefficient
function vrem(a, b)
    a = vtrim(copy(a))
    b = vtrim(b)
    db = length(b) - 1
    il = inv(b[end])
    while length(a) - 1 >= db
        q = a[end] * il
        sh = length(a) - 1 - db
        for kk in 0:db
            a[sh+kk+1] -= q * b[kk+1]
        end
        pop!(a)
        isempty(a) && return [zero(parent(b[1]))]
    end
    a
end

# ChatGPT's II-beta generators r (cubic) and q in the opposite node X (README round 5 Section 3), whose
# vanishing on every II-beta opening we verified symbolically (o14_round5_b/code/iib_rq_derive.py).
# Over a product of fields: a unit X^3 coefficient of r and a unit resultant (= lc^deg q * det of the
# multiplication by q on A[X]/(r)) mean that r and q have no common root on any factor.
function rq_over_ring(m)
    R = parent(m[1])
    h = [[m[j+1], -m[j]] for j in 1:5]          # h_j = m_{j+1} - X m_j
    Dh = vsub(vmul(h[1], h[3]), vmul(h[2], h[2]))
    Sv = vsub(vmul(h[1], h[4]), vmul(h[2], h[3]))
    Pv = vsub(vmul(h[2], h[4]), vmul(h[3], h[3]))
    r = vadd(vsub(vmul(Dh, h[5]), vmul(Sv, h[4])), vmul(Pv, h[3]))
    Av = vsub(vscal(R(6), vmul(Dh, h[5])), vscal(R(10), vmul(Pv, h[3])))
    Bv = vadd(vscal(R(-15), vmul(Dh, h[4])), vscal(R(10), vmul(Sv, h[3])))
    Gv = vadd(vsub(vscal(4 * m[6], Dh), vscal(6 * m[5], Sv)), vscal(10 * m[4], Pv))
    Ev = vsub(vadd(vscal(-3 * m[5], Dh), vscal(5 * m[4], Sv)), vscal(10 * m[3], Pv))
    q = vsub(vmul(Av, Ev), vmul(Bv, Gv))
    length(r) == 4 || error("r has unexpected length")
    lc_unit = is_unit(r[4])
    res = nothing
    if lc_unit
        qb = vrem(q, r)
        while length(qb) < 3
            push!(qb, zero(R))
        end
        Mq = Matrix{typeof(m[1])}(undef, 3, 3)
        col = qb
        for i in 1:3
            for j in 1:3
                Mq[j, i] = col[j]
            end
            col = vrem([zero(R); col], r)
            while length(col) < 3
                push!(col, zero(R))
            end
        end
        res = detm3(Mq)
    end
    return (r = r, q = q, lc_unit = lc_unit, normq = res)
end
