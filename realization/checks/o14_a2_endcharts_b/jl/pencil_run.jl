# Free pencils over a finite base set (all flag minors and the tail vanish identically in lambda):
# shapes f(lambda) = h + lambda q over each residue base point (a0, b0) of the exact triangular set (order "ba").
# Eliminants P1(7), P2(7), P1(1), P2(1) as polynomials in lambda over the residue field (formal degree = degree of
# R_k in f, since f is linear in lambda), G = gcd, fiber checks at all roots of G and at lambda = oo (shape q) when no
# P_k reaches its formal degree. At a residue root where Q(f) has rank below six, the local analysis along the
# pencil uses the first derivative of M in the direction q (valid when the root is the reduction of an exact
# rank-loss parameter of order one, checked separately).
#   julia pencil_run.jl spec.json p
include("common.jl")

function main()
    spec = JSON.parsefile(ARGS[1]); p = parse(Int, ARGS[2])
    ch = load_chart(spec["datadir"], spec["chart"], spec["flag"])
    K = GF(p); Kx, x = polynomial_ring(K, "x")
    st = spec["sets"][1]
    m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2])     # order "ba": m1 in b, m2 in (a,b) solved for a
    d1 = degs(m1)[2]; d2 = degs(m2)[1]
    P1 = Kx([sum((coefK(K, n, d) for (i, j, n, d) in m1.t if j == e); init=zero(K)) for e in 0:d1])
    @assert degree(P1) == d1
    dks = [(7, 180), (7, 396), (1, 198), (1, 426)]
    for (fb, _) in factor(P1)
        Lb, b0 = degree(fb) == 1 ? (K, -coeff(fb, 0) * inv(coeff(fb, 1))) : finite_field(fb, "be")
        Ly, y = polynomial_ring(Lb, "y")
        P2 = Ly([sum((coefK(Lb, n, d) * b0^j for (i, j, n, d) in m2.t if i == e); init=zero(Lb)) for e in 0:d2])
        @assert degree(P2) == d2
        for (fa, _) in factor(P2)
            L, a0 = degree(fa) == 1 ? (Lb, -coeff(fa, 0) * inv(coeff(fa, 1))) : finite_field(fa, "al")
            B0 = L(b0)
            hv = [evalQP(z, a0, B0) for z in ch.h]; qv = [evalQP(z, a0, B0) for z in ch.q]
            Ll, lam = polynomial_ring(L, "lam")
            full = false
            G = zero(Ll)
            for (r, dk1, dk2) in ((7, 180, 396), (1, 198, 426))
                xs = [L(i) for i in 0:dk2]; ys1 = elem_type(L)[]; ys2 = elem_type(L)[]
                for xv in xs
                    v1, v2 = elim_values([hv[j] + xv * qv[j] for j in 1:5], r)
                    push!(ys1, v1); push!(ys2, v2)
                end
                Q1 = interpolate(Ll, xs, ys1); Q2 = interpolate(Ll, xs, ys2)
                @assert degree(Q1) <= dk1
                full |= degree(Q1) == dk1 || degree(Q2) == dk2
                println("  base point (deg b $(degree(fb)), deg a $(degree(fa))): pivot $r: deg P1 $(degree(Q1)) (formal $dk1), deg P2 $(degree(Q2)) (formal $dk2)")
                G = gcd(G, gcd(Q1, Q2))
            end
            println("  gcd G: degree $(degree(G)), factors ", [(degree(f), e) for (f, e) in factor(G)], "; some eliminant of full degree: $full")
            flush(stdout)
            roots = []
            for (fl, _) in factor(G)
                if degree(fl) == 1
                    push!(roots, (L, -coeff(fl, 0) * inv(coeff(fl, 1)), false))
                else
                    M, z = finite_field(fl, "la"); push!(roots, (M, z, false))
                end
            end
            full || push!(roots, (L, zero(L), true))
            for (M, l0, inf) in roots
                h = [M(z) for z in hv]; q = [M(z) for z in qv]
                f0 = inf ? q : [h[j] + l0 * q[j] for j in 1:5]
                res = fiber_check(f0)
                if res[1] == :degenerate && res[2] == ["rank below six"]
                    dirn = inf ? h : q
                    Q0 = Qmat(f0); Q1m = Qmat(dirn)
                    dM = elem_type(M)[]
                    for j in 1:7
                        A = delrow(Q0, j); B = delrow(Q1m, j); s = zero(M)
                        for rr in 1:6, cc in 1:6
                            iszero(B[rr, cc]) && continue
                            s += (-1)^(rr + cc) * det(delrowcol(A, rr, cc)) * B[rr, cc]
                        end
                        push!(dM, (-1)^(j - 1) * s)
                    end
                    res = all(iszero, dM) ? (:degenerate, ["rank loss of order >= 2"]) : fiber_check(f0; Mgiven=dM)
                    println("   lambda ", inf ? "oo" : "root", ": rank below six; local analysis: ", res)
                else
                    println("   lambda ", inf ? "oo" : "root", ": ", res[1], " ", res[2:end])
                end
                flush(stdout)
            end
        end
    end
end

main()
