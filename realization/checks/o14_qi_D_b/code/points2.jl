# Q18: the branch-2 test on finite sets of chart points (exceptional charts 4-9, isolated points and non-free pencil
# points of the ordinary charts), modulo a prime, ALL residue points tested.
#   julia points2.jl spec.json p
# Specs and chart data: the team's files (realization/checks/o14_a2_endcharts_b/specs, data): a set is a triangular
# pair m1(a) = 0, m2(a,b) = 0 over Q (or "ba" order); chart data give h, q (opening plane) and the flag pairs
# A_k + lambda B_k as polynomials in (a,b).
# [P] Lifting: with the leading coefficients of m1, m2 units at p, every characteristic-zero point of the set reduces
# to a residue root (a0,b0); on the flag locus all nonzero pairs give proportional shapes B_k h - A_k q, so the
# reduction of the projective shape is the residue shape of the first pair that is nonzero at the residue
# (mode "flag"); in mode "pencil" the shape is h + lambda q with lambda a root in P^1 of the tail determinant
# T(lambda) = det[Q(h + lambda q), J^2 q] of formal degree 5 (lambda = oo gives q); in mode "lambdafactor" lambda
# runs over the roots of a given rational polynomial. br2_test is then applied to each residue shape; a
# characteristic-zero solution would reduce to a residue shape passing it (its outer scale coefficients M_1, M_7 are
# units when their residues are nonzero, which br2_test requires).
using Nemo
include("br2.jl"); include("util.jl")

function load_chart(dir, i, F)
    d = JSON.parsefile(joinpath(dir, "chart$(i)_$(F).json"))
    (h=[QP(x) for x in d["h"]], q=[QP(x) for x in d["q"]], A=[QP(x) for x in d["A"]], B=[QP(x) for x in d["B"]])
end

function tail_T(hv, qv, L)
    Ll, lam = polynomial_ring(L, "lam"; cached=false)
    xs = [L(i) for i in 0:5]; ys = elem_type(L)[]
    for x in xs
        f = [hv[j] + x * qv[j] for j in 1:5]
        Q = Qmat(f)
        Mx = zero_matrix(L, 7, 7)
        for i in 1:7, j in 1:6; Mx[i, j] = Q[i, j]; end
        for j in 1:5; Mx[j+2, 7] = qv[j] * ivK(L, (j + 1) * (j + 2)); end
        push!(ys, det(Mx))
    end
    interpolate(Ll, xs, ys)
end

function univ(P::QP, x0, which, L)      # P(a,b) with one variable fixed: returns polynomial in the other
    Ly, _ = polynomial_ring(L, "y"; cached=false)
    d = qdegs(P)[which == 1 ? 2 : 1]
    cs = [zero(L) for _ in 0:d]
    for (i, j, n, dd) in P.t
        if which == 1   # first variable a fixed
            cs[j+1] += qcoef(L, n, dd) * x0^i
        else
            cs[i+1] += qcoef(L, n, dd) * x0^j
        end
    end
    Ly(cs), d
end

function main()
    spec = JSON.parsefile(ARGS[1]); p = parse(Int, ARGS[2])
    datadir = get(spec, "datadir_local", "team_b/data")
    ch = load_chart(datadir, spec["chart"], spec["flag"])
    K = GF(p); Ka, _ = polynomial_ring(K, "a")
    nall = 0; nex = 0; bad = []
    for (si, st) in enumerate(spec["sets"])
        m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2]); mode = st["mode"]
        order = get(st, "order", "ab"); v1 = order == "ab" ? 1 : 2
        d1 = qdegs(m1)[v1]
        cs = [zero(K) for _ in 0:d1]
        for (i, j, n, d) in m1.t; cs[(v1 == 1 ? i : j)+1] += qcoef(K, n, d); end
        P1 = Ka(cs)
        println("set $si ($(st["label"][1:min(end,60)])): mode $mode, lc unit: $(degree(P1) == d1)"); flush(stdout)
        degree(P1) == d1 || (push!(bad, (si, "lc m1")); continue)
        pts = []
        for (La, x0, e) in roots_closure(P1)
            Pb, d2 = univ(m2, x0, v1, La)
            degree(Pb) == d2 || (push!(bad, (si, "lc m2")); continue)
            for (L, y0, e2) in roots_closure(Pb)
                push!(pts, (L, v1 == 1 ? (L(x0), y0) : (y0, L(x0))))
            end
        end
        for (L, (a0, b0)) in pts
            hv = [qeval(x, a0, b0) for x in ch.h]; qv = [qeval(x, a0, b0) for x in ch.q]
            shapes = []
            if mode == "flag"
                for k in 1:length(ch.A)
                    Ak = qeval(ch.A[k], a0, b0); Bk = qeval(ch.B[k], a0, b0)
                    f = [Bk * hv[j] - Ak * qv[j] for j in 1:5]
                    if !all(iszero, f); push!(shapes, ("pair $k", f)); break; end
                end
                isempty(shapes) && push!(bad, (si, "all flag shapes vanish"))
            elseif mode == "lambdafactor"
                tau = QP(st["lambda_poly"]); dt = qdegs(tau)[1]
                Ll, _ = polynomial_ring(L, "lv"; cached=false)
                T = Ll([sum((qcoef(L, n, d) for (i, j, n, d) in tau.t if i == ee); init=zero(L)) for ee in 0:dt])
                @assert degree(T) == dt
                for (M2, l0, e3) in roots_closure(T)
                    push!(shapes, ("lambda root", [M2(hv[j]) + l0 * M2(qv[j]) for j in 1:5]))
                end
            else
                T = tail_T(hv, qv, L)
                iszero(T) && (push!(bad, (si, "free pencil at a residue point")); continue)
                for (M2, l0, e3) in roots_closure(T)
                    push!(shapes, ("lambda root", [M2(hv[j]) + l0 * M2(qv[j]) for j in 1:5]))
                end
                degree(T) < 5 && push!(shapes, ("lambda = oo", qv))
            end
            for (lab, f) in shapes
                nall += 1
                r = br2_test(f)
                println("   residue point $lab (field degree $(degree(parent(f[1])))): ", r[1], " ", length(r) > 1 ? r[2] : "")
                flush(stdout)
                r[1] == :excluded ? (nex += 1) : push!(bad, (si, lab, r))
            end
        end
    end
    println("RESULT $(spec["name"]) p=$p: residue shapes $nall, excluded $nex, unresolved $(length(bad))")
    for x in bad; println("   unresolved: ", x); end
end
main()
