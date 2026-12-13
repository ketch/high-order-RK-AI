# Checker B, round 7, task 2 (extra): data needed to identify the msolve solution sets with the proposed groups.
# usage: julia t2_extra.jl BOUNDARY.txt NPREC none MSOLVE_B.out
#  - for each group: the saturation factors of gen_msolve.py (k, k-1, X, D, T, n_lead, n_6, affine pivot, delta,
#    X - k) are units, and the case equation holds;
#  - the rational cubics modulo p: points, simplicity (6x6 Jacobian), guards;
#  - group zero1: its k-support equals the eliminating polynomial of msolve case B (k separating);
#  - group third: on the factor where T - X vanishes, the order of T - X along the arc.
include(joinpath(@__DIR__, "t2_boundary.jl"))   # defines run_group etc.; with which = "none" runs nothing

function guards_sat(name, A, vals, lead)
    k, X, Dv, Tv, s, be = vals
    n, La, Lb = iib_moments(k, X)
    M3, _ = rows456(Dv, n)
    delta = 6 * k * X^2 - 15 * k * X + 10 * k - 4 * X^3 + 9 * X^2 - 5 * X
    gl = [("k", k), ("k-1", k - 1), ("X", X), ("D", Dv), ("T", Tv), ("n_lead", n[lead]), ("n_6", n[6]),
          ("affine pivot", detm3(M3)), ("delta", delta), ("X-k", X - k)]
    println(name, ": saturation factors: ", join([nm * " " * status(g) for (nm, g) in gl], ", "))
end

for (gname, kind, lead) in (("zero0", :k, 1), ("zero1", :k, 2), ("zero2", :kD, 1), ("third", :given, 3))
    g = group(gname)
    h = topoly(g["h"]); h = divexact(h, leading_coefficient(h))
    A, pr = residue_ring(Rw, h)
    X = pr(topoly(g["x"])); Dv = pr(topoly(g["D"])); Tv = pr(topoly(g["T"])); s = pr(topoly(g["s"])); be = pr(topoly(g["beta"]))
    k = kind == :k ? pr(w) : (kind == :kD ? pr(w) - Dv : pr(topoly(g["k"])))
    guards_sat("group " * gname, A, (k, X, Dv, Tv, s, be), lead)
    if gname == "zero1"
        # msolve case B output: rational parametrization w.r.t. k (last variable, separating); first list = eliminating polynomial
        txt = read(ARGS[4], String)
        m = match(r"\[\[80,\s*\[([0-9,\s]+)\]\]", txt)
        cs = parse.(Int, split(replace(m.captures[1], r"\s" => ""), ","))
        el = topoly(cs); el = divexact(el, leading_coefficient(el))
        mk = minpoly_res(k, h)
        println("  k-support of group zero1 equals the msolve case-B eliminating polynomial: ", degree(mk) == degree(el) && all(coeff(mk, i) == coeff(el, i) for i in 0:degree(el)))
    end
    if gname == "third"
        hT = gcd(lift(Tv - X), h)
        println("  T - X vanishes on a factor of degree ", degree(hT))
        if degree(hT) > 0
            A2, pr2 = residue_ring(Rw, hT)
            red(x) = pr2(lift(x))
            vals2 = (red(k), red(X), red(Dv), red(Tv), red(s), red(be))
            R = PSRing(A2, parse(Int, ARGS[2]))
            cc = psgen(R)
            DR = DualRing(A2)
            J0 = Matrix{typeof(vals2[1])}(undef, 6, 6)
            for i in 1:6
                dv = [Dual(vals2[m], m == i ? one(A2) : zero(A2), DR) for m in 1:6]
                rr, _ = rho_rows(dv..., zero(DR))
                for r in 1:6; J0[r, i] = rr[r].b; end
            end
            J0inv = solve_lin(J0, Matrix{typeof(vals2[1])}([i == j ? one(A2) : zero(A2) for i in 1:6, j in 1:6]))
            V = [psconst(R, v) for v in vals2]
            for it in 1:R.prec + 5
                rr, _ = rho_rows(V..., cc)
                all(iszero, rr) && break
                corr = [sum(psconst(R, J0inv[i, j]) * rr[j] for j in 1:6) for i in 1:6]
                V = [V[i] - corr[i] for i in 1:6]
            end
            d = V[4] - V[2]
            println("  on that factor: T - X along the arc has valuation ", iszero(d) ? "inf" : d.v, ", leading coefficient ", lead_status(d))
        end
    end
end

# rational cubics modulo p
for (cub, s0) in (([-1, 7, -7, 10], 7), ([1, -3, -9, 6], 9))
    hc = topoly(cub); hc = divexact(hc, leading_coefficient(hc))
    println("cubic ", cub, " modulo p: squarefree ", degree(gcd(hc, derivative(hc))) == 0)
    A, pr = residue_ring(Rw, hc)
    k = pr(w)
    vals = (k, 1 - k, A(1) * inv(A(2)), A(1) * inv(A(2)), A(s0), A(6 - 2 * s0))
    guards_sat("cubic " * string(cub), A, vals, 1)
    run_group("cubic " * string(cub) * " modulo p", A, vals, 16, [1, 2, 3, 4, 5, 6]; nbranch = 3, scaled = false)
end
