# Controls for claim 3.
#  (a) Opposite prefix, positive control: at random F_p points of C, with the end's OWN normal S_j = M_j (opening
#      units, c = 1), P7 and P12 must have a common root G (the double node), and P_G(t) at G must be proportional
#      to (t-1)(t-k)(t-x) (nodes at stages 4, 6, 9 in opening units).  Negative controls: the same at random points
#      OFF the curve, and with S_7 perturbed, should give gcd 1.
#  (b) Unit checks, negative controls at a residue point: a non-root xi, and a planted triple root (Phi*(c-gamma)).
#  (c) Hensel, positive control: Newton iteration modulo p^16 at every F_p-rational point of the simple layer,
#      for (C, Phi, Phi_c) with exact rational coefficients reduced mod p^16; negative control: a perturbed start.
# Usage: julia controls2.jl chart.txt p factors.txt
include("simple.jl")
using Random

function own_prefix_control(st, p, ntrials)
    Fp = Native.GF(p); Rx, X = polynomial_ring(Fp, "x")
    Random.seed!(7)
    npos = 0; nneg_off = 0; nneg_pert = 0; nnodes = 0; tried = 0
    while npos < ntrials
        k0 = Fp(rand(2:p-1))
        Cx = Rx([sum(Fp(st.Cm[i, j]) * k0^(i - 1) for i in 1:49) for j in 1:30])
        rts = roots(Cx)
        isempty(rts) && continue
        for x0 in rts
            v = [eval_dense(st.Vm[l], k0, x0, Fp) for l in 1:5]
            any(iszero, v) && continue
            m, a = scale_data(st, v, Fp)
            P7, P12, P15, pl, G = prefix_polys(m, Fp)
            g = gcd(P7, P12)
            tried += 1
            if degree(g) >= 1
                npos += 1
                for Gr in roots(g)
                    Rt, t = polynomial_ring(Fp, "t")
                    PG = sum(evaluate(pl[l+1], Gr) * t^l for l in 0:3)
                    target = (t - 1) * (t - k0) * (t - x0)
                    if !iszero(PG) && degree(PG) == 3 && PG == leading_coefficient(PG) * target
                        nnodes += 1
                    end
                end
            end
            # perturbed S_7
            m2 = copy(m); m2[7] += one(Fp)
            Q7, Q12, _, _, _ = prefix_polys(m2, Fp)
            degree(gcd(Q7, Q12)) == 0 && (nneg_pert += 1)
        end
    end
    # off-curve points
    noff = 0
    for trial in 1:ntrials
        k0 = Fp(rand(2:p-1)); x0 = Fp(rand(2:p-1))
        iszero(eval_dense(st.Cm, k0, x0, Fp)) && continue
        v = [eval_dense(st.Vm[l], k0, x0, Fp) for l in 1:5]
        m, a = scale_data(st, v, Fp)
        P7, P12, _, _, _ = prefix_polys(m, Fp)
        noff += 1
        degree(gcd(P7, P12)) == 0 && (nneg_off += 1)
    end
    println("(a) own-normal prefix control: $tried F_p points of C tried, $npos with a common root of P7, P12 ",
            "(must be all), $nnodes common roots with P_G proportional to (t-1)(t-k)(t-x); ",
            "perturbed S_7 gives gcd 1 at $nneg_pert of $tried; off-curve points give gcd 1 at $nneg_off of $noff")
    @assert npos == tried
end

"Newton iteration for (C, Phi, Phi_c) modulo p^N with exact rational coefficients."
function hensel_lift(chart, p, N, k0::Int, x0::Int, c0::Int; iters=6)
    R = residue_ring(ZZ, ZZ(p)^N)[1]
    torat(c) = R(numerator(c)) * inv(R(denominator(c)))
    dense(terms) = begin
        dk = maximum(t[1] for t in terms); dx = maximum(t[2] for t in terms)
        M = [zero(R) for _ in 0:dk, _ in 0:dx]
        for (i, j, c) in terms
            M[i+1, j+1] += torat(c)
        end
        M
    end
    ev(M, kv, xv) = sum(M[i, j] * kv^(i - 1) * xv^(j - 1) for i in 1:size(M, 1), j in 1:size(M, 2))
    evk(M, kv, xv) = sum((i - 1) * M[i, j] * kv^(i - 2) * xv^(j - 1) for i in 2:size(M, 1), j in 1:size(M, 2); init=zero(R))
    evx(M, kv, xv) = sum((j - 1) * M[i, j] * kv^(i - 1) * xv^(j - 2) for i in 1:size(M, 1), j in 2:size(M, 2); init=zero(R))
    Cm = dense(chart["C"]); Vm = [dense(chart["v$l"]) for l in 1:5]
    S, vs, Q, M = symbolic_minors()
    terms(P) = [(torat(coeff(P, t)), exponent_vector(P, t)) for t in 1:length(P)]
    mT = [terms(M[i]) for i in 1:7]
    dmT = [terms(derivative(M[i], vs[j])) for i in 1:7, j in 1:5]
    evt(T, v) = sum(c * prod(v[j]^e[j] for j in 1:5) for (c, e) in T; init=zero(R))
    Kend = [R(k) for k in KEND]
    function system(kv, xv, cv)
        v = [ev(Vm[l], kv, xv) for l in 1:5]
        vk = [evk(Vm[l], kv, xv) for l in 1:5]; vx = [evx(Vm[l], kv, xv) for l in 1:5]
        m = [evt(mT[i], v) for i in 1:7]
        dmk = [sum(evt(dmT[i, j], v) * vk[j] for j in 1:5) for i in 1:7]
        dmx = [sum(evt(dmT[i, j], v) * vx[j] for j in 1:5) for i in 1:7]
        Φ = sum(Kend[i+1] * m[i+1] * cv^i for i in 0:6)
        Φc = sum(i * Kend[i+1] * m[i+1] * cv^(i - 1) for i in 1:6)
        Φcc = sum(i * (i - 1) * Kend[i+1] * m[i+1] * cv^(i - 2) for i in 2:6)
        Φk = sum(Kend[i+1] * dmk[i+1] * cv^i for i in 0:6); Φx = sum(Kend[i+1] * dmx[i+1] * cv^i for i in 0:6)
        Φck = sum(i * Kend[i+1] * dmk[i+1] * cv^(i - 1) for i in 1:6); Φcx = sum(i * Kend[i+1] * dmx[i+1] * cv^(i - 1) for i in 1:6)
        Fv = [ev(Cm, kv, xv), Φ, Φc]
        J = [evk(Cm, kv, xv) evx(Cm, kv, xv) zero(R); Φk Φx Φc; Φck Φcx Φcc]
        return Fv, J
    end
    X = [R(k0), R(x0), R(c0)]
    hist = Int[]
    for it in 1:iters
        Fv, J = system(X...)
        # p-adic order of the residual
        ordp = minimum(begin z = lift(ZZ, f); iszero(z) ? N : (o = 0; while mod(z, p) == 0; z = div(z, p); o += 1; end; o) end for f in Fv)
        push!(hist, ordp)
        ordp >= N && break
        dJ = det3(J[1, 1], J[1, 2], J[1, 3], J[2, 1], J[2, 2], J[2, 3], J[3, 1], J[3, 2], J[3, 3])
        @assert is_unit(dJ) "Jacobian not a unit"
        # adjugate solve: delta = adj(J) F / det J
        cof(i, j) = begin
            r = [a for a in 1:3 if a != i]; cc = [b for b in 1:3 if b != j]
            (-1)^(i + j) * (J[r[1], cc[1]] * J[r[2], cc[2]] - J[r[1], cc[2]] * J[r[2], cc[1]])
        end
        idJ = inv(dJ)
        δ = [idJ * sum(cof(j, i) * Fv[j] for j in 1:3) for i in 1:3]
        X = [X[i] - δ[i] for i in 1:3]
    end
    return X, hist
end

function main()
    chartfile, p, facfile = ARGS[1], parse(Int, ARGS[2]), ARGS[3]
    st = make_setup(chartfile, p)
    own_prefix_control(st, p, 30)
    chart = read_chart(chartfile)
    Fp = Native.GF(p); Rk, kk = polynomial_ring(Fp, "k")
    facs = [Rk([Fp(parse(BigInt, s)) for s in split(l)]) for l in eachline(facfile)]
    lin = [f for f in facs if degree(f) == 1]
    println("F_p-rational points in the simple layer: $(length(lin))")
    Rx, X = polynomial_ring(Fp, "x"); Rc, c = polynomial_ring(Fp, "c")
    for g in lin
        κ = -coeff(g, 0) // coeff(g, 1)
        Cx = Rx([sum(Fp(st.Cm[i, j]) * κ^(i - 1) for i in 1:49) for j in 1:30])
        # the residue point: x from the roots of C with Dbin = 0
        cand = [x0 for x0 in roots(Cx) if iszero(eval_terms(st.dbT, scale_data(st, [eval_dense(st.Vm[l], κ, x0, Fp) for l in 1:5], Fp)[2], Fp))]
        @assert length(cand) == 1
        ξ = cand[1]
        v = [eval_dense(st.Vm[l], κ, ξ, Fp) for l in 1:5]
        m, a = scale_data(st, v, Fp)
        Φ = sum(a[i+1] * c^i for i in 0:6)
        γ = roots(gcd(Φ, derivative(Φ)))[1]
        res, _ = point_checks(st, Fp, κ, ξ, γ)
        println("  point (k, x, c) = ($κ, $ξ, $γ): Jacobian unit $(res["Jacobian unit"]), deg gcd(P7,P12) $(res["deg gcd(P7,P12)"])")
        # (b) negative controls of the unit checks
        others = [x0 for x0 in roots(Cx) if x0 != ξ]
        if !isempty(others)
            r2, Φ2 = point_checks(st, Fp, κ, others[1], γ)
            println("    (b) control, another root x = $(others[1]) of C: Phi = 0? $(r2["Phi"]), Phi_c = 0? $(r2["Phi_c"]), ",
                    "deg gcd(Phi,Phi') $(r2["deg gcd(Phi,Phi')"])  (expected: not a double root)")
            @assert !(r2["Phi"] && r2["Phi_c"])
        end
        Φ3 = Φ * (c - γ)        # planted triple root (degree 7; only for the Phi_cc test)
        println("    (b) control, planted triple root: Phi_cc(gamma) = $(evaluate(derivative(derivative(Φ3)), γ)) (expected 0), ",
                "original Phi_cc(gamma) = $(evaluate(derivative(derivative(Φ)), γ))")
        @assert iszero(evaluate(derivative(derivative(Φ3)), γ))
        # (c) Hensel lift modulo p^16
        Xl, hist = hensel_lift(chart, p, 16, Int(lift(ZZ, κ)), Int(lift(ZZ, ξ)), Int(lift(ZZ, γ)))
        println("    (c) Newton modulo p^16: p-adic orders of the residual per iteration $hist; lift = ",
                [lift(ZZ, t) for t in Xl], "; reduces to the residue point: ",
                all(mod(lift(ZZ, Xl[i]), p) == lift(ZZ, [κ, ξ, γ][i]) for i in 1:3))
        @assert last(hist) >= 16
        Xb, histb = hensel_lift(chart, p, 16, Int(lift(ZZ, κ)), Int(lift(ZZ, ξ)) + 1, Int(lift(ZZ, γ)); iters=1)
        println("    (c) control, start with x + 1: p-adic order of the residual $(histb[1]) (expected 0: not a residue solution)")
        @assert histb[1] == 0
    end
end

main()
