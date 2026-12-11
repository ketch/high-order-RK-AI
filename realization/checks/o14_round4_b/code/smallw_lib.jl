# Shared: exact moving fibre over QQ at a rational node (checker B)
const CF = central_forms()
const HVEC = [1, 3, -4, 7, 13]
const YVEC = [5, -2, 9, 4, -7]

function staircase(G, R, x)
    lms = [collect(exponent_vector(leading_monomial(q), 1)) for q in G]
    divisible(e) = any(all(e .>= l) for l in lms)
    n = length(x)
    seen = Set{Vector{Int}}(); queue = [zeros(Int, n)]; push!(seen, queue[1])
    out = Vector{Vector{Int}}()
    while !isempty(queue)
        e = popfirst!(queue); push!(out, e)
        length(out) > 1000 && return nothing
        for k in 1:n
            e2 = copy(e); e2[k] += 1
            (e2 in seen || divisible(e2)) && continue
            push!(seen, e2); push!(queue, e2)
        end
    end
    [prod(x[k]^e[k] for k in 1:n) for e in out]
end

function exact_fibre(w0::QQFieldElem)
    R, x = polynomial_ring(QQ, ["f2", "f3", "f4", "f5", "g2", "g3", "g4", "g5", "u"]; internal_ordering = :degrevlex)
    f = [one(R), x[1], x[2], x[3], x[4]]; g = [one(R), x[5], x[6], x[7], x[8]]; u = x[9]
    eqs = typeof(x[1])[]
    for (A0, A1) in CF
        e = zero(R)
        for i in 1:5, j in 1:5
            c = QQ(A0[i, j]) + w0 * QQ(A1[i, j])
            iszero(c) || (e += c * f[i] * g[j])
        end
        push!(eqs, e)
    end
    push!(eqs, u * f[5] * g[5] - 1)
    G = groebner(eqs)
    B = staircase(G, R, x)
    length(B) == 40 || error("chart fibre has degree $(length(B)) at w=$w0")
    Y = sum(QQ(YVEC[i]) * f[i] for i in 1:5)
    idx = Dict(B[k] => k for k in eachindex(B))
    coordvec(pol) = (v = [zero(QQ) for _ in 1:40]; for (c, mono) in zip(coefficients(pol), monomials(pol)); v[idx[mono]] = c; end; v)
    NF = normalform(G, [Y * b for b in B])
    MY = matrix(QQ, hcat([coordvec(q) for q in NF]...))
    e = zero_matrix(QQ, 40, 1); e[idx[one(R)], 1] = one(QQ)
    K = zero_matrix(QQ, 40, 41); v = e
    for k in 1:41
        for r in 1:40; K[r, k] = v[r, 1]; end
        v = MY * v
    end
    Kb = K[:, 1:40]
    Ry, yv = polynomial_ring(QQ, "Y")
    c = solve(Kb, K[:, 41:41]; side = :right)
    m = yv^40 - sum(c[k, 1] * yv^(k - 1) for k in 1:40)
    isone(gcd(m, derivative(m))) || error("m not squarefree")
    NFx = normalform(G, vcat(f, g))
    coords = [begin
        cv = solve(Kb, matrix(QQ, 40, 1, coordvec(q)); side = :right)
        sum(cv[k, 1] * yv^(k - 1) for k in 1:40)
    end for q in NFx]
    return m, coords
end


# certified roots of m, Newton-refined at precision prec; returns 40 vectors (f1..f5,g1..g5) of Acb balls
function start_points(m, coords, prec)
    rts0 = roots(AcbField(256), m)
    length(rts0) == 40 || error("got $(length(rts0)) roots")
    CC = AcbField(prec)
    mC = [CC(coeff(m, i)) for i in 0:40]
    dmC = [i * mC[i + 1] for i in 1:40]
    hev(c, x) = (r = c[end]; for k in (length(c) - 1):-1:1; r = r * x + c[k]; end; r)
    out = Vector{Vector{AcbFieldElem}}()
    for r0 in rts0
        r = CC(midpoint(real(r0)), midpoint(imag(r0)))
        for it in 1:60
            rn = r - hev(mC, r) / hev(dmC, r)
            r = CC(midpoint(real(rn)), midpoint(imag(rn)))
        end
        push!(out, [evaluate(q, r) for q in coords])
    end
    out
end
string_mid(x) = midpoint(x)   # converted with BigFloat(.) by the caller
