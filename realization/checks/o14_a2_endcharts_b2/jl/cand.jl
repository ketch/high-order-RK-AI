# Details of residue candidates (fiber check passes the division) over the F_p-roots of the factors of DELTA*R mod p
# of a given multiplicity: k0, u0, f, (c, w) candidates, f_1, f_5, w(1-w), rank of the four central columns.
#   julia cand.jl specs/chart<i>.json <i> <p> <mult>
include("sval.jl")
name, f, C = load_spec(ARGS[1]); i = parse(Int, ARGS[2]); p = parse(Int, ARGS[3]); mm = parse(Int, ARGS[4])
F = GF(p); Fx, X = polynomial_ring(F, "X"); Ku, _ = polynomial_ring(F, "u")
R = Fx([F(parse(BigInt, s)) for s in split(readline("runs/chart$i/R_p$p.txt"))])
for (g, e) in factor(R)
    (e == mm && degree(g) == 1) || continue
    k0 = -coeff(g, 0) * inv(coeff(g, 1))
    for (L, z) in all_roots(Cu(C, k0, Ku))
        fv = [evalQP(x, L(k0), z) for x in f]
        r = fiber_check(fv)
        r[1] == :candidates || continue
        println("k0 = $k0, u0 = $z (field degree $(L === F ? 1 : degree(L))): f = $fv")
        for c in r[2]
            println("   candidate c = $(c[1]), $(c[2]), gcd in w: $(c[3])")
            if c[3] !== nothing && degree(c[3]) == 1
                w0 = -coeff(c[3], 0) * inv(coeff(c[3], 1))
                println("      w = $w0, w(1-w) = $(w0 * (1 - w0)), f_1 = $(fv[1]), f_5 = $(fv[5]), u0 + 1 = $(z + 1)")
            end
        end
    end
end
