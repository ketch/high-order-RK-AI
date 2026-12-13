# Check B, round 8: own derivation of the moving plane curve equations (k, X, D, c) over Q.
# Moments: II-beta opening moments (opening definition, as in our round-7 iib7.jl), made primitive.
# Rows j = 1..6 of the local recurrence (derived independently in our round-7 d2_derive.py):
#   rho_j = j D r_{j-1} - (j+1) r_j - beta n_j,  r_j = j T n_{j-1} + (s-2-j) n_j (j >= 1),
#   r_0 = c T Jf(1) + (s-2) theta + (1 - c T) f_1/56,  n_0 = theta = sum w0_j c^j n_j.
# Rows 4..6 are linear in (T, s, beta) given D: Cramer cofactors (t, sg, bb, u), T = t/u etc.
# E = u rho_3 (cubic in D), P = u rho_2 (degree 6 in c), Q = u rho_1 (degree 7 in c), each made primitive.
using Nemo
include(joinpath(@__DIR__, "core.jl"))

const RR, (kk, XX, DD, cc) = polynomial_ring(QQ, ["k", "X", "D", "c"])

function content_in(p, vars)   # gcd of the coefficients w.r.t. the given variables (indices)
    g = zero(RR)
    terms = Dict{Vector{Int},typeof(p)}()
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        key = ex[vars]
        e2 = copy(ex); e2[vars] .= 0
        terms[key] = get(terms, key, zero(RR)) + cf * prod(gens(RR)[i]^e2[i] for i in 1:4)
    end
    for v in values(terms)
        g = gcd(g, v)
    end
    g
end

function build()
    k, X, D, c = kk, XX, DD, cc
    phi = 6 * k^2 - 15 * k + 10
    a = [one(RR)]; b = [zero(RR)]
    for i in 1:5
        Fi = k^i - k^3 * phi
        push!(a, X * a[i]); push!(b, X * b[i] + Fi)
    end
    Lf(v) = 4 * v[6] - (9 + 6 * k) * v[5] + (5 + 15 * k) * v[4] - 10 * k * v[3]
    La, Lb = Lf(a), Lf(b)
    n = [a[j] * Lb - b[j] * La for j in 1:6]
    gn = reduce(gcd, n)
    n = [divexact(x, gn) for x in n]
    M = Matrix{typeof(k)}(undef, 3, 3); rhs = Vector{typeof(k)}(undef, 3)
    for (r, j) in enumerate(4:6)
        M[r, 1] = j * (j - 1) * D * n[j-2] - j * (j + 1) * n[j-1]
        M[r, 2] = j * D * n[j-1] - (j + 1) * n[j]
        M[r, 3] = -n[j]
        rhs[r] = j * (j + 1) * D * n[j-1] - (j + 1) * (j + 2) * n[j]
    end
    u = detm3(M)
    cof = typeof(k)[]
    for col in 1:3
        Mk = copy(M); Mk[:, col] = rhs
        push!(cof, detm3(Mk))
    end
    t, sg, bb = cof
    gc = gcd(gcd(t, sg), gcd(bb, u))
    t, sg, bb, u = divexact(t, gc), divexact(sg, gc), divexact(bb, gc), divexact(u, gc)
    _, _, w0, wJ, wf1 = moment_data()
    th = sum(RR(w0[j]) * c^j * n[j] for j in 1:6)
    J1 = sum(RR(wJ[j]) * c^j * n[j] for j in 1:6)
    f1 = sum(RR(wf1[j]) * c^j * n[j] for j in 1:6)
    E = 6 * D * t * n[1] + 3 * (D * sg - 4 * D * u - 4 * t) * n[2] + (20 * u - 4 * sg - bb) * n[3]
    P = 2 * D * (t * th + (sg - 3 * u) * n[1]) - 3 * (2 * t * n[1] + (sg - 4 * u) * n[2]) - bb * n[2]
    ur0 = c * t * J1 + (sg - 2 * u) * th + (u - c * t) * f1 * QQ(1, 56)
    Q = D * ur0 - 2 * (t * th + (sg - 3 * u) * n[1]) - bb * n[1]
    gE = content_in(E, [3]); gP = content_in(P, [3, 4]); gQ = content_in(Q, [3, 4])
    return (n = n, gn = gn, La = La, Lb = Lb, t = t, sg = sg, bb = bb, u = u, gc = gc, E = E, P = P, Q = Q,
            gE = gE, gP = gP, gQ = gQ, w0 = w0)
end

detm3(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
           M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
degs(p) = [degree(p, i) for i in 1:4]
