# Exclusion of finite sets of base points (a,b) of a chart, given by triangular sets over Q:
#   m_a(a) = 0, m_b(a,b) = 0  (exact polynomials, term lists),
# modulo a prime p.  Every characteristic-zero point of the set reduces (at any prime above p, with the leading
# coefficients of m_a in a and of m_b in b units at p, checked) to a residue root (abar, bbar); ALL residue roots
# are tested, so no irreducibility or Galois argument is needed.
#   mode "flag":   shape f*_k = B_k h - A_k q for the first flag pair k with nonzero residue (all nonzero pairs are
#                  proportional on the flag locus);
#   mode "pencil": all flag minors vanish; shapes h + lambda q over the roots lambda in P^1 of the tail
#                  T(lambda) = det[Q(h + lambda q), J^2 q] (formal degree 5).
#   julia points_run.jl spec.json p
include("common.jl")

function tail_lambda(hv, qv, L)
    # T(lambda) by interpolation at 6 points (formal degree 5)
    Ll, lam = polynomial_ring(L, "lam"; cached=true)
    xs = [L(i) for i in 0:5]
    ys = elem_type(L)[]
    for x in xs
        f = [hv[j] + x * qv[j] for j in 1:5]
        Q = Qmat(f)
        J2q = [qv[j] * inv(L((j + 1) * (j + 2))) for j in 1:5]
        M = zero_matrix(L, 7, 7)
        for i in 1:7, j in 1:6
            M[i, j] = Q[i, j]
        end
        for j in 1:5
            M[j+2, 7] = J2q[j]
        end
        push!(ys, det(M))
    end
    interpolate(Ll, xs, ys)
end

function main()
    spec = JSON.parsefile(ARGS[1])
    p = parse(Int, ARGS[2])
    ch = load_chart(spec["datadir"], spec["chart"], spec["flag"])
    K = GF(p)
    Ka, a = polynomial_ring(K, "a")
    nall = 0; nexcl = 0; bad = []
    for (si, st) in enumerate(spec["sets"])
        m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2]); mode = st["mode"]
        order = get(st, "order", "ab")      # "ab": m1 in a, m2 in (a,b);  "ba": m1 in b, m2 in (a,b) solved for a
        v1 = order == "ab" ? 1 : 2           # position of the first variable in the exponent pairs
        d1 = degs(m1)[v1]; d2 = degs(m2)[3 - v1]
        cs = [zero(K) for _ in 0:d1]
        for (i, j, n, d) in m1.t
            cs[(v1 == 1 ? i : j)+1] += coefK(K, n, d)
        end
        P1 = Ka(cs)
        println("set $si ($(st["label"])): mode $mode, order $order, degrees ($d1, $d2), lc unit: $(degree(P1) == d1)"); flush(stdout)
        if degree(P1) != d1
            push!(bad, (si, "leading coefficient of the first polynomial vanishes mod p")); continue
        end
        roots_pairs = []
        for (fa, e) in factor(P1)
            if degree(fa) == 1
                La = K; x0 = -coeff(fa, 0) * inv(coeff(fa, 1))
            else
                La, x0 = finite_field(fa, "al")
            end
            Lb, y = polynomial_ring(La, "y")
            cb = [zero(La) for _ in 0:d2]
            for (i, j, n, d) in m2.t
                if v1 == 1
                    cb[j+1] += coefK(La, n, d) * x0^i
                else
                    cb[i+1] += coefK(La, n, d) * x0^j
                end
            end
            Pb = Lb(cb)
            if degree(Pb) != d2
                push!(bad, (si, "leading coefficient of the second polynomial vanishes at a residue root")); continue
            end
            for (fb, e2) in factor(Pb)
                if degree(fb) == 1
                    L = La; y0 = -coeff(fb, 0) * inv(coeff(fb, 1))
                else
                    L, y0 = finite_field(fb, "be")
                end
                push!(roots_pairs, (L, v1 == 1 ? (L(x0), y0) : (y0, L(x0)), degree(fa), degree(fb)))
            end
        end
        for (L, (a0, b0), dga, dgb) in roots_pairs
                A0 = L(a0)
                hv = [evalQP(x, A0, b0) for x in ch.h]; qv = [evalQP(x, A0, b0) for x in ch.q]
                shapes = []
                if mode == "flag"
                    for k in 1:length(ch.A)
                        Ak = evalQP(ch.A[k], A0, b0); Bk = evalQP(ch.B[k], A0, b0)
                        f = [Bk * hv[j] - Ak * qv[j] for j in 1:5]
                        if !all(iszero, f)
                            push!(shapes, ("pair $k", f)); break
                        end
                    end
                    isempty(shapes) && push!(bad, (si, "all flag shapes vanish at a residue point"))
                elseif mode == "lambdafactor"
                    # shapes h + lambda q for every residue root lambda of the given univariate polynomial over Q
                    tau = QP(st["lambda_poly"]); dt = degs(tau)[1]
                    Ll2, lv = polynomial_ring(L, "lv"; cached=true)
                    T = Ll2([sum((coefK(L, n, d) for (i, j, n, d) in tau.t if i == e); init=zero(L)) for e in 0:dt])
                    @assert degree(T) == dt "leading coefficient of the lambda polynomial vanishes mod p"
                    for (fl, e3) in factor(T)
                        if degree(fl) == 1
                            l0 = -coeff(fl, 0) * inv(coeff(fl, 1))
                            push!(shapes, ("lambda $l0", [hv[j] + l0 * qv[j] for j in 1:5]))
                        else
                            M, l0 = finite_field(fl, "la")
                            push!(shapes, ("lambda of degree $(degree(fl))", [M(hv[j]) + l0 * M(qv[j]) for j in 1:5]))
                        end
                    end
                else
                    allz = all(iszero(evalQP(ch.A[k], A0, b0)) && iszero(evalQP(ch.B[k], A0, b0)) for k in 1:length(ch.A))
                    allz || println("   note: flag minors do not all vanish at this residue point")
                    T = tail_lambda(hv, qv, L)
                    if iszero(T)
                        push!(bad, (si, "tail vanishes identically in lambda (free pencil)")); continue
                    end
                    for (fl, e3) in factor(T)
                        if degree(fl) == 1
                            l0 = -coeff(fl, 0) * inv(coeff(fl, 1))
                            push!(shapes, ("lambda $l0", [hv[j] + l0 * qv[j] for j in 1:5]))
                        else
                            M, l0 = finite_field(fl, "la")
                            push!(shapes, ("lambda of degree $(degree(fl))", [M(hv[j]) + l0 * M(qv[j]) for j in 1:5]))
                        end
                    end
                    degree(T) < 5 && push!(shapes, ("lambda = oo", qv))
                end
                for (lab, f) in shapes
                    nall += 1
                    res = fiber_check(f)
                    println("   residue point (degrees $dga, $dgb) $lab: ", res[1], " ", res[2:end]); flush(stdout)
                    res[1] == :excluded ? (nexcl += 1) : push!(bad, (si, lab, res))
                end
        end
    end
    println("RESULT $(spec["name"]) p=$p: residue shapes tested $nall, excluded $nexcl, unresolved $(length(bad))")
    for x in bad
        println("   unresolved: ", x)
    end
end

main()
