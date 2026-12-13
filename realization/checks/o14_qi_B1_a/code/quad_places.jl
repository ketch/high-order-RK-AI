# Check A, task B1 (Q7): exceptional II-beta pencil over the quadratic field 9k^2 - 23k + 15 = 0, x = 5 - 3k.
# For every rational factor f(a) of the projection norm of pivot i (file from exceptional_own.jl), find a place
# (p, a0) with f(a0) = 0 simple, f of full degree, 9k^2-23k+15 split modulo p; for both embeddings k0, take ALL
# residue nodes of the node fibre (gcd of E with H_i for pivot 0, with the earlier raw pivots for i > 0), in
# their residue fields, and test: pivot-i solution with unit pivot and D T != 0, scale P of full degree 6 with
# nonzero constant, scale gcd, and the opposite test at every common scale.  A place where every residue node
# fails (scale gcd one, or trace nonzero) excludes every characteristic-zero point of the orbit (unit leading
# coefficients keep all nodes and scales integral; they reduce to the tested residues).
# Run: julia quad_places.jl PIVOT
include(joinpath(@__DIR__, "place_tools.jl"))
pivot = parse(Int, ARGS[1])
Qa, aq = polynomial_ring(QQ, "a")
lines = readlines(joinpath(@__DIR__, "..", "w", "exceptional_r_quad_p$(pivot).txt"))
toaq(str) = replace(replace(str, r"\bx\b" => "aq"), r"\ba\b" => "aq")
facs = [(parse(Int, split(l)[1]), Qa(eval(Meta.parse(toaq(join(split(l)[2:end], " ")))))) for l in lines]
println("[X] quadratic pencil, pivot ", pivot, ": factors (degree, multiplicity) ", [(degree(f), m) for (m, f) in facs])

function node_test(Fe, k0, a0, pivot)
    x0 = 5 - 3k0
    A_, P_, _, _, _ = opening_rows(k0, x0)
    nv = [a0*A_[j] + P_[j] for j in 1:6]
    FD, Dd = polynomial_ring(Fe, "D")
    Mv = rows36([FD(v) for v in nv], Dd)
    cofp(Mx, om) = cofactors3([Mx[j] for j in 1:4 if j != om]...)
    cv = cofp(Mv, pivot + 1)
    Ev = sum(Mv[pivot + 1][i]*cv[i] for i in 1:4)
    degree(Ev) == 3 || return "cubic degree drop"
    g = Ev
    if pivot == 0
        Dvals = elem_type(Fe)[]; Hvals = elem_type(Fe)[]
        for d0 in 0:57
            D0 = Fe(d0)
            tt, ss, bb, uu = [evaluate(v, D0) for v in cv]
            N = Nvector(nv, D0, tt, ss, bb, uu)
            P, Q = scale_polys(N, D0, tt, ss, bb, uu)
            push!(Dvals, D0); push!(Hvals, sylvester_res(P, Q))
        end
        g = gcd(g, interpolate(FD, Dvals, Hvals))
    else
        for i in 0:pivot - 1
            g = gcd(g, cofp(Mv, i + 1)[4])
        end
    end
    degree(g) == 0 && return "empty node fibre"
    out = String[]
    for (fac, _) in factor(g)
        d = degree(fac)
        if d == 1
            Fn = Fe; D0 = -coeff(fac, 0)/coeff(fac, 1); emb = identity
        else
            p_ = Int(characteristic(Fe)); dd = degree(Fe)*d
            Fn, _ = finite_field(p_, dd, "h")
            emb = z -> Fn(z)    # only used when Fe is the prime field
            @assert degree(Fe) == 1
            Fnc, cc = polynomial_ring(Fn, "D")
            D0 = roots(sum(Fn(lift(ZZ, coeff(fac, i)))*cc^i for i in 0:d))[1]
        end
        nn = [Fn(lift(ZZ, v)) for v in nv]
        sol = local_solution(Fn, nn, D0; omit = pivot + 1)
        sol === nothing && (push!(out, "node deg $d: pivot vanishes"); continue)
        T, s, beta, _ = sol
        D0*T == 0 && (push!(out, "node deg $d: D T = 0"); continue)
        P, Q = scale_polys_at(Fn, nn, D0, T, s, beta)
        Fc, cv2 = polynomial_ring(Fn, "c")
        Pc = sum(P[i]*cv2^(i - 1) for i in 1:7); Qc = sum(Q[i]*cv2^(i - 1) for i in 1:8)
        (degree(Pc) == 6 && coeff(Pc, 0) != 0) || (push!(out, "node deg $d: scale degree drop"); continue)
        gs = gcd(Pc, Qc)
        if degree(gs) == 0
            push!(out, "node deg $d: scale gcd one")
            continue
        end
        rts = roots(gs)
        length(rts) == degree(gs) || (push!(out, "node deg $d: scale gcd with roots outside the residue field"); continue)
        verdicts = [opposite_test(Fn, nn, c0, T, s) for c0 in rts]
        push!(out, "node deg $d: common scales $(length(rts)), opposite test " * join(["$(st) trace!=0:$(tv != 0)" for (st, tv) in verdicts], ", "))
    end
    return join(out, "; ")
end

for (m, f) in facs
    found = false
    for p in filter(z -> Nemo.is_prime(ZZ(z)), 1009:2600)
        Fp = GF(p)
        FX, Xp = polynomial_ring(Fp, "a")
        fr = sum(Fp(numerator(coeff(f, i)))*inv(Fp(denominator(coeff(f, i))))*Xp^i for i in 0:degree(f))
        degree(fr) == degree(f) || continue
        Fk, kk = polynomial_ring(Fp, "k")
        kr = roots(9kk^2 - 23kk + 15)
        length(kr) == 2 || continue
        for a0 in roots(fr)
            evaluate(derivative(fr), a0) == 0 && continue
            verdict = [node_test(Fp, k0, a0, pivot) for k0 in kr]
            goodnode(z) = occursin("scale gcd one", z) || (occursin("trace!=0:true", z) && !occursin("trace!=0:false", z) &&
                                                             !occursin("membership", z) && !occursin("rank", z) && !occursin("detH", z))
            good(v) = v == "empty node fibre" || (v != "cubic degree drop" && all(goodnode, split(v, "; ")))
            ok = all(good, verdict)
            if ok
                println("   factor degree ", degree(f), " (multiplicity ", m, "): place p = ", p, ", a0 = ", a0, ", k0 = ", kr,
                        " -> ", verdict)
                found = true
                break
            end
        end
        found && break
    end
    found || println("   factor degree ", degree(f), " (multiplicity ", m, "): no clean place found in the tested range")
end
