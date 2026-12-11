# Post-processing of node values (checker B): normalization, interpolation, gcds.
# Usage: julia post.jl p file1 [file2 ...]
using Nemo
include(joinpath(@__DIR__, "postlib.jl"))

function main()
    p = parse(Int, ARGS[1]); files = ARGS[2:end]
    Fp = Nemo.Native.GF(p)
    R, X = polynomial_ring(Fp, "w")
    good, bad = readnodes(files)
    nodes = sort(collect(keys(good)))
    println("prime $p: good nodes $(length(nodes)), rejected nodes $(length(bad)) ", sort(collect(bad)))
    col(k) = [Fp(good[w][k]) for w in nodes]
    xs = [Fp(w) for w in nodes]
    # ---- normalizers: nhf = prod h(f)/f1 = A_f/B_f, nhg likewise; degree bounds 125/125
    Af, Bf = recon(R, X, xs, col(1), "prod h(f)/f1")
    Ag, Bg = recon(R, X, xs, col(2), "prod h(g)/g1")
    # reflection consistency of the normalizers: Bf(w) ~ Bg(1-w), Af(w) ~ Ag(1-w)
    refl(P) = compose(P, 1 - X; inner = :second)
    prop(P, Q) = (iszero(P) && iszero(Q)) || (!iszero(Q) && degree(P) == degree(Q) && P * leading_coefficient(Q) == Q * leading_coefficient(P))
    println("[M] B_f(w) proportional to B_g(1-w): ", prop(Bf, refl(Bg)), "; A_f(w) proportional to A_g(1-w): ", prop(Af, refl(Ag)))
    Pf = [Bf(x) for x in xs]; Pg = [Bg(x) for x in xs]
    # ---- the polynomials
    specs = [
        ("NQ   = Pf^2 Pg^4 Norm(Q)", 3, (2, 4), 910),
        ("NIL  = Pg^69 Norm(I_L)", 4, (0, 69), 11385),
        ("NIR  = Pf^69 Norm(I_R)", 5, (69, 0), 11385),
        ("mix1 = Pf^69 Pg^4 Norm(Q h(f)^67 + 1 I_R h(g)^4)", 6, (69, 4), 11885),
        ("mix2 (z=2)", 7, (69, 4), 11885),
        ("mix3 (z=3)", 8, (69, 4), 11885),
        ("mixh (z=1/2)", 9, (69, 4), 11885),
        ("reg1 = (Pf Pg)^69 Norm(I_L h(f)^69 + 1 I_R h(g)^69)", 10, (69, 69), 20010),
        ("reg2 (z=2)", 11, (69, 69), 20010),
        ("reg3 (z=3)", 12, (69, 69), 20010),
        ("regh (z=1/2)", 13, (69, 69), 20010),
    ]
    polys = Dict{String,typeof(X)}()
    for (name, k, (ef, eg), bound) in specs
        vals = [col(k)[i] * Pf[i]^ef * Pg[i]^eg for i in eachindex(xs)]
        n = bound + 1
        length(xs) > n || error("not enough nodes for $name")
        P = interpolate(R, xs[1:n], vals[1:n])
        extra = length(xs) - n
        ok = all(P(xs[i]) == vals[i] for i in (n + 1):length(xs))
        println("[M] $name: degree $(degree(P)) (bound $bound), agrees at all $extra extra nodes: $ok; ord_0 = $(ordat(P, Fp(0))), ord_1 = $(ordat(P, Fp(1)))")
        ok || error("interpolation check failed for $name")
        polys[split(name)[1]] = P
    end
    g(a, b) = gcd(polys[a], polys[b])
    G = g("mix1", "mix2"); println("[M] gcd(mix1,mix2) = ", factstr(G), "   degree ", degree(G))
    G3 = gcd(G, polys["mix3"]); println("[M] gcd(mix1,mix2,mix3) = ", factstr(G3))
    G = g("reg1", "reg2"); println("[M] gcd(reg1,reg2) = ", factstr(G), "   degree ", degree(G))
    G3 = gcd(G, polys["reg3"]); println("[M] gcd(reg1,reg2,reg3) = ", factstr(G3))
    G = g("NQ", "NIR"); println("[M] gcd(NQ,NIR) = ", factstr(G))
    G = g("NIL", "NIR"); println("[M] gcd(NIL,NIR) = ", factstr(G))
    G = g("NQ", "NIL"); println("[M] gcd(NQ,NIL) = NQ (up to scalar): ", prop(G, polys["NQ"]))
    println("[M] NQ = ", factstr(polys["NQ"]))
    # reflection identities
    println("[M] NIR(w) proportional to NIL(1-w): ", prop(polys["NIR"], refl(polys["NIL"])))
    println("[M] reg1(1-w) proportional to reg1(w): ", prop(refl(polys["reg1"]), polys["reg1"]))
    println("[M] reg2(1-w) proportional to reg_{1/2}(w): ", prop(refl(polys["reg2"]), polys["regh"]))
    # exact proportionality constant for reg2(1-w) = c * 2^40 * regh(w) -> report c relative to reg1
    c1 = leading_coefficient(refl(polys["reg1"])) * inv(leading_coefficient(polys["reg1"]))
    c2 = leading_coefficient(refl(polys["reg2"])) * inv(leading_coefficient(polys["regh"]))
    println("[M] constants: reg1(1-w)/reg1(w) = $c1 ; reg2(1-w)/(2^40 regh(w)) = $(c2 * inv(Fp(2)^40)) (equal: $(c1 == c2 * inv(Fp(2)^40)))")
    open("polys_$p.txt", "w") do fh
        for (k, P) in sort(collect(polys); by = first)
            println(fh, k, " ", join([string(lift(coeff(P, i))) for i in 0:degree(P)], " "))
        end
    end
end
main()
