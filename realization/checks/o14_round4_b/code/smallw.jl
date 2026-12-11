# Moving fibre at a small rational node w = eps over Q, and certified (ball-arithmetic) values of the
# normalized cuts Q~, I_L~, I_R~ on each of the 40 moving points (checker B, independent code).
# Usage: julia smallw.jl num den prec_bits outfile
# Method: Groebner basis over QQ of the chart system (f1=g1=1, u f5 g5 = 1), multiplication matrix of
# Y = y.f, exact characteristic polynomial m(Y) and exact parametrization x = r_x(Y) mod m, certified
# complex root isolation of m (Arb), and ball evaluation of the cuts.  Every point is also checked
# against the eight central equations in ball arithmetic.
using Nemo, Groebner
include(joinpath(@__DIR__, "defs.jl"))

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

# determinant with partial pivoting (largest midpoint modulus) for balls
function det_ball(A)
    A = copy(A); n = size(A, 1); d = one(A[1, 1])
    for c in 1:n
        best = c; bv = midpoint(abs(A[c, c]))
        for r in (c + 1):n
            v = midpoint(abs(A[r, c]))
            if v > bv; best = r; bv = v; end
        end
        if best != c
            for k in 1:n; A[c, k], A[best, k] = A[best, k], A[c, k]; end
            d = -d
        end
        d *= A[c, c]
        contains_zero(A[c, c]) && return d   # result then contains zero; caller sees it
        iv = inv(A[c, c])
        for r in (c + 1):n
            fct = A[r, c] * iv
            for k in c:n; A[r, k] -= fct * A[c, k]; end
        end
    end
    d
end

function log10abs(z)
    contains_zero(z) && return "nan"
    a = abs(z)
    return string(Float64(log(a) / log(parent(a)(10))))
end

function main()
    num = parse(Int, ARGS[1]); den = parse(Int, ARGS[2]); prec = parse(Int, ARGS[3]); out = ARGS[4]
    w0 = QQ(num, den)
    t = @elapsed (m, coords) = exact_fibre(w0)
    println("exact fibre at w=$w0 in $(round(t, digits=1)) s; max coefficient bits of m: ",
            maximum(nbits(numerator(coeff(m, i))) + nbits(denominator(coeff(m, i))) for i in 0:40))
    pb = maximum(maximum(nbits(numerator(coeff(q, i))) + nbits(denominator(coeff(q, i))) for i in 0:degree(q)) for q in coords)
    prec = max(prec, round(Int, 1.3 * pb) + 20000)
    println("parametrization coefficient bits $pb; working precision $prec bits"); flush(stdout)
    # certified isolation (Arb), then Newton refinement of each root at working precision prec
    rts0 = roots(AcbField(256), m)
    length(rts0) == 40 || error("got $(length(rts0)) roots")
    CC = AcbField(prec)
    mC = [CC(coeff(m, i)) for i in 0:40]
    dmC = [i * mC[i + 1] for i in 1:40]
    hev(c, x) = (r = c[end]; for k in (length(c) - 1):-1:1; r = r * x + c[k]; end; r)
    rts = AcbFieldElem[]
    for r0 in rts0
        r = CC(midpoint(real(r0)), midpoint(imag(r0)))
        for it in 1:60
            rn = r - hev(mC, r) / hev(dmC, r)
            rn = CC(midpoint(real(rn)), midpoint(imag(rn)))
            r = rn
        end
        push!(rts, r)
    end
    # distinctness of the refined roots (sanity) and smallest root separation
    sep = minimum(Float64(log(midpoint(abs(rts[i] - rts[j]))) / log(2.0)) for i in 1:40 for j in (i+1):40)
    println("log2 of smallest root separation: ", sep, "; log2 max |m(r)|: ",
            maximum(Float64(log(midpoint(abs(hev(mC, r))) + ArbField(prec)(2)^(-10 * prec)) / log(2.0)) for r in rts))
    flush(stdout)
    conv(xr) = CC(QQ(numerator(xr), denominator(xr)))
    wC = CC(w0)
    function cutvals(f, g, w)
        hf = sum(HVEC[i] * f[i] for i in 1:5); hg = sum(HVEC[i] * g[i] for i in 1:5)
        Q, _ = quartic_cut(f, g, w, conv)
        RL = prefix_parts(moments(g, 1 - w, conv), conv, det_ball)
        RR = prefix_parts(moments(f, w, conv), conv, det_ball)
        IL = RL[1] / (RL[2]^3 * RL[3]^15); IR = RR[1] / (RR[2]^3 * RR[3]^15)
        return (Q / (hf^2 * hg^4), IL / hg^69, IR / hf^69), hf, hg
    end
    # Gaussian elimination solve with partial pivoting on balls
    function solveball(A, b)
        n = length(b); A = copy(A); b = copy(b)
        for c in 1:n
            best = c; bv = midpoint(abs(A[c, c]))
            for r in (c + 1):n
                v = midpoint(abs(A[r, c])); if v > bv; best = r; bv = v; end
            end
            if best != c
                for k in 1:n; A[c, k], A[best, k] = A[best, k], A[c, k]; end
                b[c], b[best] = b[best], b[c]
            end
            contains_zero(A[c, c]) && error("singular Jacobian ball")
            for r in (c + 1):n
                fct = A[r, c] / A[c, c]
                for k in c:n; A[r, k] -= fct * A[c, k]; end
                b[r] -= fct * b[c]
            end
        end
        x = similar(b)
        for r in n:-1:1
            x[r] = (b[r] - sum((A[r, k] * x[k] for k in (r + 1):n); init = zero(b[1]))) / A[r, r]
        end
        x
    end
    delta = CC(2)^(-400)
    open(out, "w") do fh
        println(fh, "# w=$num/$den prec=$prec ; columns: k  f1..f5 (h-normalized)  g1..g5  log10|Q~| log10|I_L~| log10|I_R~|  ",
                "Re ldQ Re ldIL Re ldIR (ld = w v'/v along the sheet)  max|Im ld|  log10 max residual-ball  log10|hf| log10|hg|")
        for (k, r) in enumerate(rts)
            c = [evaluate(q, r) for q in coords]
            f = c[1:5]; g = c[6:10]
            Cw = [[CC(A0[i, j]) + wC * CC(A1[i, j]) for i in 1:5, j in 1:5] for (A0, A1) in CF]
            resid = [sum(C[i, j] * f[i] * g[j] for i in 1:5, j in 1:5) for C in Cw]
            rmax = maximum(Float64(log(abs(midpoint(abs(x))) + radius(real(x)) + radius(imag(x)) + ArbField(prec)(2)^(-10 * prec)) / log(ArbField(prec)(10))) for x in resid)
            # tangent: chart variables (f2..f5, g2..g5, u)
            u = 1 / (f[5] * g[5])
            J = [zero(CC) for _ in 1:9, _ in 1:9]; Fw = [zero(CC) for _ in 1:9]
            for (kk, (A0, A1)) in enumerate(CF)
                C = Cw[kk]
                for i in 2:5; J[kk, i - 1] = sum(C[i, j] * g[j] for j in 1:5); end
                for j in 2:5; J[kk, j + 3] = sum(C[i, j] * f[i] for i in 1:5); end
                Fw[kk] = sum(CC(A1[i, j]) * f[i] * g[j] for i in 1:5, j in 1:5)
            end
            J[9, 4] = u * g[5]; J[9, 8] = u * f[5]; J[9, 9] = f[5] * g[5]
            dx = solveball(J, [-x for x in Fw])
            f2 = copy(f); g2 = copy(g)
            for i in 2:5; f2[i] = f[i] + wC * delta * dx[i - 1]; g2[i] = g[i] + wC * delta * dx[i + 3]; end
            (v0, hf, hg) = cutvals(f, g, wC)
            (v1, _, _) = cutvals(f2, g2, wC * (1 + delta))
            ld = [(v1[i] - v0[i]) / (delta * v0[i]) for i in 1:3]
            fs = [string(round(ComplexF64(Float64(midpoint(real(f[i] / hf))), Float64(midpoint(imag(f[i] / hf)))); sigdigits = 6)) for i in 1:5]
            gs = [string(round(ComplexF64(Float64(midpoint(real(g[i] / hg))), Float64(midpoint(imag(g[i] / hg)))); sigdigits = 6)) for i in 1:5]
            lds = [string(round(Float64(midpoint(real(x))); digits = 5)) for x in ld]
            imx = maximum(abs(Float64(midpoint(imag(x)))) for x in ld)
            ldrad = maximum(Float64(radius(real(x))) for x in ld)
            println(fh, join([string(k); fs; gs; log10abs(v0[1]); log10abs(v0[2]); log10abs(v0[3]); lds; string(imx); string(ldrad); string(rmax); log10abs(hf); log10abs(hg)], "\t"))
            flush(fh)
        end
    end
end
main()
