# Moving fibre of the central curve at a node w0 in F_p, by a Groebner basis (checker B).
# Chart: f1 = g1 = 1 and u*f5*g5 = 1.  The ten constant sections (f_d, t^j) and (t^j, f_d)
# all have an outer coefficient zero, so they are outside this chart.  At a generic node the
# chart fibre consists of the 40 moving points, all simple.
using Nemo, Groebner

const CF = central_forms()

struct FibreRes
    status::Int          # 0 ok; 1 not zero-dim/deg!=40; 2 m not squarefree or Y not separating; 3 Jacobian singular
    m                    # monic degree-40 relation of Y (poly over F_p)
    coords               # vector of 10 polys (f1..f5, g1..g5) mod m
end

# standard monomials of a zero-dimensional Groebner basis (nothing if more than 1000)
function staircase(G, R, x)
    lms = [collect(exponent_vector(leading_monomial(q), 1)) for q in G]
    divisible(e) = any(all(e .>= l) for l in lms)
    n = length(x)
    seen = Set{Vector{Int}}()
    queue = [zeros(Int, n)]
    divisible(queue[1]) && return typeof(x[1])[]
    push!(seen, queue[1])
    out = Vector{Vector{Int}}()
    while !isempty(queue)
        e = popfirst!(queue)
        push!(out, e)
        length(out) > 1000 && return nothing
        for k in 1:n
            e2 = copy(e); e2[k] += 1
            (e2 in seen || divisible(e2)) && continue
            push!(seen, e2); push!(queue, e2)
        end
    end
    [prod(x[k]^e[k] for k in 1:n) for e in out]
end

function fibre(Fp, w0, yform)
    R, x = polynomial_ring(Fp, ["f2", "f3", "f4", "f5", "g2", "g3", "g4", "g5", "u"]; internal_ordering = :degrevlex)
    f = [one(R), x[1], x[2], x[3], x[4]]
    g = [one(R), x[5], x[6], x[7], x[8]]
    u = x[9]
    eqs = typeof(x[1])[]
    for (A0, A1) in CF
        e = zero(R)
        for i in 1:5, j in 1:5
            c = Fp(A0[i, j]) + w0 * Fp(A1[i, j])
            iszero(c) || (e += c * f[i] * g[j])
        end
        push!(eqs, e)
    end
    push!(eqs, u * f[5] * g[5] - 1)
    G = groebner(eqs)
    B = staircase(G, R, x)
    B === nothing && return FibreRes(1, nothing, nothing)
    length(B) == 40 || return FibreRes(1, nothing, nothing)
    # multiplication matrix by Y = yform . (f1..f5)  (chart normalization f1=1)
    Y = sum(Fp(yform[i]) * f[i] for i in 1:5)
    idx = Dict(B[k] => k for k in eachindex(B))
    function coordvec(pol)
        v = [zero(Fp) for _ in 1:40]
        for (c, mono) in zip(coefficients(pol), monomials(pol))
            v[idx[mono]] = c
        end
        v
    end
    NF = normalform(G, [Y * b for b in B])
    MY = matrix(Fp, hcat([coordvec(q) for q in NF]...))   # column k = Y*B[k]
    # Krylov on e = class of 1
    one_idx = idx[one(R)]
    e = zero_matrix(Fp, 40, 1); e[one_idx, 1] = one(Fp)
    K = zero_matrix(Fp, 40, 41)
    v = e
    for k in 1:41
        for r in 1:40
            K[r, k] = v[r, 1]
        end
        v = MY * v
    end
    Kb = K[:, 1:40]
    rank(Kb) == 40 || return FibreRes(2, nothing, nothing)
    Ry, yv = polynomial_ring(Fp, "Y")
    c = solve(Kb, K[:, 41:41]; side = :right)     # Y^40 e = sum c_k Y^k e
    m = yv^40 - sum(c[k, 1] * yv^(k - 1) for k in 1:40)
    # coordinates: x * e = Kb * coeffs  =>  x = sum coeffs_k Y^(k-1)
    NFx = normalform(G, vcat(f, g, [u]))
    coords = [begin
        cv = solve(Kb, matrix(Fp, 40, 1, coordvec(q)); side = :right)
        sum(cv[k, 1] * yv^(k - 1) for k in 1:40)
    end for q in NFx]
    # m squarefree (Y separating with distinct values; cyclic => separating)
    isone(gcd(m, derivative(m))) || return FibreRes(2, m, nothing)
    # Jacobian of the 9 equations in the 9 variables, evaluated in F_p[Y]/m, must be a unit
    Jm = [derivative(eqs[a], x[b]) for a in 1:9, b in 1:9]
    sub(pol) = begin
        # evaluate polynomial pol at x = coords (as polys in Y) mod m
        r = zero(Ry)
        for (cc, mono) in zip(coefficients(pol), monomials(pol))
            t = Ry(cc)
            for k in 1:9
                d = degree(mono, k)
                d > 0 && (t = mulmod(t, powermod(coords[k == 9 ? 11 : (k <= 4 ? k + 1 : k + 2)], d, m), m))
            end
            r += t
        end
        mod(r, m)
    end
    # sanity: equations vanish
    for q in eqs
        iszero(sub(q)) || error("equation does not vanish on recovered fibre")
    end
    Jy = matrix(Ry, [sub(Jm[a, b]) for a in 1:9, b in 1:9])
    dj = mod(det(Jy), m)
    isone(gcd(dj, m)) || return FibreRes(3, m, coords)
    return FibreRes(0, m, coords)
end
