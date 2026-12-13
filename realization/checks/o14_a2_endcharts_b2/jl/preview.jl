# Preview (modular only, not a proof): factor DELTA*R mod p (from runs/chart<i>/R_p<p>.txt) and run the residue fiber
# check over every F_p-root k0 of each factor (all u over k0). Shows which factors have degenerate residue points.
#   julia preview.jl specs/chart<i>.json <i> <p>
include("sval.jl")
function main()
    name, f, C = load_spec(ARGS[1]); i = parse(Int, ARGS[2]); p = parse(Int, ARGS[3])
    F = GF(p); Fx, X = polynomial_ring(F, "X"); Ku, _ = polynomial_ring(F, "u")
    cs = [F(parse(BigInt, s)) for s in split(readline("runs/chart$i/R_p$p.txt"))]
    R = Fx(cs)
    for (g, e) in factor(R)
        degree(g) == 1 || continue
        k0 = -coeff(g, 0) * inv(coeff(g, 1))
        Cp = Cu(C, k0, Ku)
        if degree(Cp) < degs(C)[2]
            println("mult $e: k0 = $k0: C(k0,.) drops degree (u = oo point)"); continue
        end
        out = []
        for (L, z) in all_roots(Cp)
            fv = [evalQP(x, L(k0), z) for x in f]
            r = fiber_check(fv)
            push!(out, (L === F ? 1 : degree(L), r[1], r[1] == :degenerate ? r[2] : ""))
        end
        println("mult $e: k0 = $k0: ", out); flush(stdout)
    end
end
main()
