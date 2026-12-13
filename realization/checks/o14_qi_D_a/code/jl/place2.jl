# Place test for the irreducible factors L of R2 on a compact curve (branch 2).
# At a degree-one place (p, k0) of L (p not dividing lc(L), k0 a simple root of L mod p, lc_u C(k0) != 0 mod p),
# every residue point (k0, u0) of C (one per F_p-irreducible factor of C(k0, .)) is tested: shape f(k0,u0),
# repeated residue scales, partner g, eight opening tests on g.  See NOTES.md for the lifting argument.
# usage: julia place2.jl spec.json factors.txt first_index last_index pstart outfile
include("branch2.jl")
using JSON

function load_spec(path)
    d = JSON.parsefile(path)
    f = [[(t[1], t[2], parse(BigInt, t[3])) for t in p] for p in d["f"]]
    C = [(t[1], t[2], parse(BigInt, t[3])) for t in d["C"]]
    f, C
end
evalterms(terms, k0, u0) = sum((parent(u0)(c) * parent(u0)(k0)^i * u0^j for (i, j, c) in terms); init = zero(parent(u0)))

function residue_points(f, C, F, k0)
    Fu, u = polynomial_ring(F, "u")
    Cb = sum((F(c) * k0^i * u^j for (i, j, c) in C); init = zero(Fu))
    out = []
    for (P, e) in factor(Cb)
        if degree(P) == 1
            K = F; u0 = -coeff(P, 0) * inv(coeff(P, 1))
        else
            K, u0 = finite_field(P, "u")
        end
        fb = [evalterms(p, K(k0), u0) for p in f]
        push!(out, (degree(P), e, K, u0, fb, P))
    end
    degree(Cb), out
end

function residue_factor_poly(F, Fu, K, u0, dP)
    # minimal polynomial over F of u0 (u0 in F or in a degree-dP extension)
    dP == 1 && return gen(Fu) - u0
    return minpoly(Fu, u0)
end

function test_point(K, fb)
    st, cands = repeated_scales(K, fb)
    st == :candidates || return (st, [])
    res = []
    for (c0, g, fphys, K2) in cands
        all(iszero, g) && (push!(res, (:zero_partner, nothing)); continue)
        pt = prefix_test(K2, g, fphys)
        push!(res, (all(r[2] for r in pt) ? :excluded : :survives, [(r[1], r[2], r[3]) for r in pt]))
    end
    (all(r[1] == :excluded for r in res) ? :all_excluded : :not_excluded, res)
end

# exact degenerate locus over K = Q[k]/L: E = lcm(gcd(C, f_1..f_5), gcd(C, M_1..M_7), gcd(C, f_1 f_5))
function exact_degenerate(f, C, cs)
    Qk, kk = polynomial_ring(QQ, "kk")
    L = sum(QQ(cs[i+1]) * kk^i for i in 0:length(cs)-1)
    K, kap = degree(L) == 1 ? (QQ, -coeff(L, 0) // coeff(L, 1)) : number_field(L, "kap")
    Ku, u = polynomial_ring(K, "u")
    tp(terms) = sum((K(c) * kap^i * u^j for (i, j, c) in terms); init = zero(Ku))
    fK = [tp(p) for p in f]; CK = tp(C)
    GA = reduce(gcd, vcat([CK], fK))
    M = signedM(fK)
    GB = reduce(gcd, vcat([CK], M))
    GC = gcd(CK, fK[1] * fK[5])
    E = lcm(lcm(GA, GB), GC)
    println("      exact over Q[k]/L: deg gcd(C, f) = ", degree(GA), ", deg gcd(C, M) = ", degree(GB),
            ", deg gcd(C, f_1 f_5) = ", degree(GC), ", deg lcm = ", degree(E))
    K, kap, E
end
function reduce_at(K, kap, E, F, k0)
    Fu, u = polynomial_ring(F, "u")
    red(x) = K === QQ ? F(numerator(x)) * inv(F(denominator(x))) :
             (d = denominator(x); pz = numerator(x * d); sum(F(coeff(pz, i)) * k0^i for i in 0:degree(pz); init = zero(F)) * inv(F(d)))
    sum(red(coeff(E, i)) * u^i for i in 0:degree(E))
end

function main()
    f, C = load_spec(ARGS[1])
    facs = [(parse(Int, split(l)[1]), parse(Int, split(l)[2]), [parse(BigInt, x) for x in split(split(l)[3], ",")])
            for l in eachline(ARGS[2])]
    i1 = parse(Int, ARGS[3]); i2 = min(parse(Int, ARGS[4]), length(facs))
    pstart = parse(Int, ARGS[5])
    io = open(ARGS[6], "w")
    for idx in i1:i2
        d, e, cs = facs[idx]
        println(io, "factor #", idx, ": degree ", d, ", multiplicity ", e, d <= 3 ? string(", coefficients ", cs) : "")
        p = pstart; done = false; tries = 0
        while !done && tries < 8
            p = Int(next_prime(ZZ(p) + 1))
            F = GF(p)
            Fk, kk = polynomial_ring(F, "k")
            Lb = sum(F(cs[i+1]) * kk^i for i in 0:d)
            degree(Lb) == d || continue
            rts = [r for r in roots(Lb) if !iszero(evaluate(derivative(Lb), r))]
            isempty(rts) && continue
            k0 = rts[1]
            dC, pts = residue_points(f, C, F, k0)
            dC == 7 || continue
            tries += 1
            verdicts = []
            Eb = nothing
            for (dP, m, K, u0, fb, Pres) in pts
                st, res = test_point(K, fb)
                if !(st in (:all_excluded, :no_repeated_scale)) && st != :not_excluded && d <= 20
                    if Eb === nothing
                        KE, kapE, E = exact_degenerate(f, C, cs)
                        Eb = reduce_at(KE, kapE, E, F, k0)
                    end
                    # multiplicity of the residue factor in Eb must equal its multiplicity m in C(k0, .)
                    Fu = parent(Eb); uu = gen(Fu)
                    Pp = Fu(collect(coefficients(Pres)))
                    me = 0; Et = Eb
                    while !iszero(Et) && iszero(rem(Et, Pp))
                        me += 1; Et = divexact(Et, Pp)
                    end
                    if me == m
                        st = Symbol(string(st, "_exact_degenerate"))
                    end
                end
                push!(verdicts, st)
                println(io, "   p = ", p, " k0 = ", k0, ": residue u-factor degree ", dP, " mult ", m, ": ", st,
                        isempty(res) ? "" : string("  ", [(r[1], r[2] === nothing ? nothing : [x[3] for x in r[2]]) for r in res]))
            end
            ok = all(v in (:all_excluded, :no_repeated_scale) || endswith(string(v), "_exact_degenerate") for v in verdicts)
            println(io, "   => ", ok ? "EXCLUDED at this place" : "not settled at this place")
            flush(io)
            done = ok
        end
        done || println(io, "   => NOT SETTLED after ", tries, " places")
        flush(io)
    end
    close(io)
end
main()
