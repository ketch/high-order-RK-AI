# Branch 2 (A1 with neither endpoint), one-end test, own implementation from the README definitions
# (interior/README.md "Branch 2"; parent README Section 6 "Excluding the ten orbits by the openings").
#
# Shape f = (f_1..f_5) (normalized quintic, coefficients of t^1..t^5).
# Q(f) = [f, t f, t^2 f, 60 J f, 60 t J f, 420 J^2 f] (7 x 6, rows t^1..t^7; constant column scalings),
# M_j = (-1)^(j-1) det(Q without row j), Phi(c) = sum_j K_j M_j c^(j-1).
# A1: the physical scale c is a repeated root of Phi. psi_j = M_j c^(j-1), u in x'P_5 with
# B(x^j, u) = psi_j (j = 1..6), B(x^i, x'^j) = i! j!/(i+j+1)!; partner g = du/dx' (u_1 = 0 at a repeated root).
# Opposite prefix: the eight opening systems (I/II, alpha/beta, F2/F4) for v = g in its own physical time with
# unknown projective nodes (c:c0), (Y:Y0), (X:X0); F2 extra row B(J^2 h, J f_phys), f_phys,i = f_i c^(5-i).
# Emptiness over the algebraic closure of the residue field: Macaulay matrices of full column rank.
using Nemo

const KC = [1, -27, 225, -825, 1485, -1287, 429]

# ---------------------------------------------------------------- shape level (generic commutative ring)
function Qmat(f::Vector{T}) where T
    R = parent(f[1])
    Q = [zero(R) for _ in 1:7, _ in 1:6]
    for i in 1:5
        Q[i, 1] = f[i]                       # f
        Q[i+1, 2] = f[i]                     # t f
        Q[i+2, 3] = f[i]                     # t^2 f
        Q[i+1, 4] = f[i] * div(60, i + 1)    # 60 J f
        Q[i+2, 5] = f[i] * div(60, i + 1)    # 60 t J f
        Q[i+2, 6] = f[i] * div(420, (i + 1) * (i + 2))   # 420 J^2 f
    end
    Q
end

function det_lap(M)
    n = size(M, 1)
    n == 1 && return M[1, 1]
    n == 2 && return M[1, 1] * M[2, 2] - M[1, 2] * M[2, 1]
    tot = zero(M[1, 1])
    for j in 1:n
        iszero(M[1, j]) && continue
        t = M[1, j] * det_lap(M[2:n, [k for k in 1:n if k != j]])
        tot += isodd(j) ? t : -t
    end
    tot
end

function signedM(f)
    Q = Qmat(f)
    [(isodd(j) ? 1 : -1) * det_lap(Q[[i for i in 1:7 if i != j], :]) for j in 1:7]
end

# 6x6 pairing P[j, i] = B(x^j, x'^i), its inverse over QQ
Bm(i, j) = QQ(factorial(big(i)) * factorial(big(j)), factorial(big(i + j + 1)))
const PAIR = matrix(QQ, [Bm(j, i) for j in 1:6, i in 1:6])
const PINV = inv(PAIR)

redQ(F, x::QQFieldElem) = F(numerator(x)) * inv(F(denominator(x)))

# ---------------------------------------------------------------- residue-field level
# returns (status, candidates); candidates = vector of (c, g::Vector, fphys::Vector) over extension fields
function repeated_scales(F, f::Vector)
    all(iszero, f) && return (:zero_shape, [])
    M = signedM(f)
    all(iszero, M) && return (:rank_loss, [])
    a = [F(KC[j]) * M[j] for j in 1:7]          # a[j] = coefficient of c^(j-1)
    if iszero(a[7]) && iszero(a[6])
        return (:repeated_infinity, [])
    end
    if iszero(a[1]) && iszero(a[2])
        return (:repeated_zero, [])
    end
    Fc, c = polynomial_ring(F, "c")
    Phi = sum(a[j] * c^(j - 1) for j in 1:7)
    G = gcd(Phi, derivative(Phi))
    cands = Any[]
    degree(G) <= 0 && return (:no_repeated_scale, cands)
    for (P, e) in factor(G)
        if degree(P) == 1
            K = F; c0 = -coeff(P, 0) * inv(coeff(P, 1)); fK = f; MK = M
        else
            K, c0 = finite_field(P, "c")
            fK = [K(x) for x in f]; MK = [K(x) for x in M]
        end
        @assert !iszero(c0)
        psi = [MK[j] * c0^(j - 1) for j in 1:7]
        u = [sum(redQ(K, PINV[i, j]) * psi[j] for j in 1:6) for i in 1:6]
        @assert iszero(u[1])                 # u_1 = -56 (6 Phi - c Phi') = 0 at a repeated root
        g = [i * u[i] for i in 2:6]          # g = du/dx' : coefficients of x'^1..x'^5
        fphys = [fK[i] * c0^(5 - i) for i in 1:5]
        push!(cands, (c0, g, fphys, K))
    end
    (:candidates, cands)
end

# ---------------------------------------------------------------- the eight opening tests
# polynomials in t as vectors indexed by power 0..n over the node ring S
tmul(v) = vcat([zero(v[1])], v)
function Jint(v, K)
    out = [zero(v[1]) for _ in 1:length(v)+1]
    for (k, x) in enumerate(v)               # power k-1 -> k, divide by k
        out[k+1] = x * inv(K(k))
    end
    out
end
function pmul(a, b)
    out = [zero(a[1]) for _ in 1:length(a)+length(b)-1]
    for i in 1:length(a), j in 1:length(b)
        out[i+j-1] += a[i] * b[j]
    end
    out
end
padto(v, n) = vcat(v, [zero(v[1]) for _ in 1:max(0, n - length(v))])

function mdeg(p, blocks)
    # multidegree of a homogeneous polynomial in blocks of variable indices; nothing if not homogeneous
    ds = nothing
    for e in exponent_vectors(p)
        d = [sum(e[i] for i in b) for b in blocks]
        if ds === nothing
            ds = d
        elseif ds != d
            error("not multihomogeneous")
        end
    end
    ds
end

function opening_system(K, v::Vector, other::Vector, op::Symbol, lev::Symbol, flag::Symbol)
    S, (c, c0, Y, Y0, X, X0) = polynomial_ring(K, ["c", "c0", "Y", "Y0", "X", "X0"])
    o = one(S); z = zero(S)
    blocks = [[1, 2], [3, 4], [5, 6]]
    # q: coefficients of t^0..t^4
    if op == :I
        q = pmul(pmul([z, z, o], [-c, c0]), [-c, c0])                  # t^2 (c0 t - c)^2
    else
        q = pmul(pmul(pmul([z, o], [-c, c0]), [-c, 2 * c0]), [-Y, Y0])   # t (c0 t - c)(2 c0 t - c)(Y0 t - Y)
    end
    h = lev == :a ? Jint(q, K) : pmul([-X, X0], q)
    vS = vcat([z], [S(x) for x in v])                                # v: t^0..t^5
    col(p) = [i + 1 <= length(p) ? p[i+1] : z for i in 1:6]          # coefficients of t^1..t^6
    cols = [col(vS), col(tmul(vS)), col(Jint(vS, K)), col(h), col(tmul(h)), col(Jint(h, K))]
    lev == :b && push!(cols, col(Jint(Jint(q, K), K)))
    @assert all(iszero, padto(tmul(h), 8)[8:end]) && all(iszero, padto(Jint(h, K), 8)[8:end])
    gens = typeof(c)[]
    Mx(cs) = [cs[j][i] for i in 1:6, j in 1:length(cs)]
    function minors(cs, r)
        A = Mx(cs)
        out = typeof(c)[]
        for rows in Iterators.filter(R -> length(R) == r, [[i for i in 1:6 if (m >> (i - 1)) & 1 == 1] for m in 0:63])
            push!(out, det_lap(A[rows, :]))
        end
        out
    end
    if lev == :a
        push!(gens, det_lap(Mx(cols)))                                 # rank [v,tv,Jv,h,th,Jh] <= 5
    else
        for j in 1:7                                                   # all 6x6 minors of the 6 x 7 matrix
            push!(gens, det_lap(Mx(cols[[k for k in 1:7 if k != j]])))
        end
    end
    if flag == :F4
        append!(gens, minors([cols[1], cols[2], cols[3], cols[6]], 4))   # Jh in span(v, tv, Jv)
    else
        append!(gens, minors([cols[1], cols[2], cols[3], cols[4], cols[5]], 5))   # h, th dependent mod S_v
        J2h = Jint(Jint(h, K), K)                                            # t^0..t^7
        Jo = Jint(vcat([zero(K)], other), K)                              # J f_phys: t^0..t^6
        ex = z
        for i in 0:length(J2h)-1, j in 0:length(Jo)-1
            (iszero(J2h[i+1]) || iszero(Jo[j+1])) && continue
            ex += J2h[i+1] * S(Jo[j+1]) * S(redQ(K, Bm(i, j)))
        end
        push!(gens, ex)
    end
    if op == :II
        vY = sum(S(v[i]) * Y^i * Y0^(5 - i) for i in 1:5)
        vc = sum(S(v[i]) * c^i * c0^(5 - i) for i in 1:5)
        num = c0^2 * c^5 * vY - Y^3 * (6 * Y^2 * c0^2 - 15 * Y * Y0 * c * c0 + 10 * c^2 * Y0^2) * vc
        if !iszero(num)
            push!(gens, divexact(num, c * Y * (Y * c0 - c * Y0)))
        end
    end
    filter!(!iszero, gens)
    [(g, mdeg(g, blocks)) for g in gens], S
end

# full column rank of the Macaulay matrix at multidegree D => no common zero in P^1 x P^1 x P^1
function macaulay_full(gl, S, D)
    K = base_ring(S)
    vars = gens(S)
    mons(d) = vec([vars[1]^a * vars[2]^(d[1]-a) * vars[3]^b * vars[4]^(d[2]-b) * vars[5]^e * vars[6]^(d[3]-e)
                   for a in 0:d[1], b in 0:d[2], e in 0:d[3]])
    cols = mons(D)
    idx = Dict(m => i for (i, m) in enumerate(cols))
    rows = Vector{Vector{Tuple{Int,typeof(one(K))}}}()
    for (g, d) in gl
        all(D .>= d) || continue
        for m in mons(D .- d)
            p = g * m
            r = Tuple{Int,typeof(one(K))}[]
            for (cf, mm) in zip(coefficients(p), monomials(p))
                push!(r, (idx[mm], cf))
            end
            push!(rows, r)
        end
    end
    length(rows) < length(cols) && return false
    A = zero_matrix(K, length(rows), length(cols))
    for (i, r) in enumerate(rows), (j, cf) in r
        A[i, j] = cf
    end
    rank(A) == length(cols)
end

const OPENINGS = [(op, lev, fl) for op in (:I, :II) for lev in (:a, :b) for fl in (:F4, :F2)]

# returns vector of (opening, excluded::Bool, multidegree used)
function prefix_test(K, v::Vector, other::Vector; extra = 3)
    res = []
    for (op, lev, fl) in OPENINGS
        gs, S = opening_system(K, v, other, op, lev, fl)
        nb = [1, op == :II ? 1 : 0, lev == :b ? 1 : 0]
        dmax = [maximum(d[i] for (g, d) in gs) for i in 1:3]
        ok = false; Dused = nothing
        for k in 0:extra
            D = [nb[i] == 0 ? 0 : dmax[i] + k for i in 1:3]
            if macaulay_full(gs, S, D)
                ok = true; Dused = D; break
            end
        end
        push!(res, ((op, lev, fl), ok, Dused))
    end
    res
end
