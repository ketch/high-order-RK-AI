# Place tests for the irreducible factors g(k) of R_int (runs/chart<i>/factors.txt).
#   julia place.jl specs/chart<i>.json <i> <factor index or "all"> [maxtries]
# For a factor g: primes p from the end of primes61.txt; a simple root k0 in F_p of g mod p (degree-one place of
# Q(k)/g), with lc_u C(k0) != 0 (so every u over k is integral at the place). For every root u0 of C(k0, .) in the
# algebraic closure of F_p (one per F_p-irreducible factor): the residue shape f(k0, u0) and the residue fiber check
# (engine.jl). The factor is excluded when every u0 is excluded. Residue points with zero shape or rank below six
# make the place inconclusive (the next root/prime is tried); the exact treatment of such factors is separate.
include("sval.jl")
# deletion control: residue (c, w) solving Phi = 0 and all node minors, division NOT imposed
function node_only_count(f)
    K = parent(f[1])
    M = signedM(Qmat(f))
    all(iszero, M) && return -1
    Kc, c = polynomial_ring(K, "c"; cached=true)
    n = 0
    for (L, z) in all_roots(Phipoly(M, Kc))
        mins, Kw = node_minors_w([L(x) for x in f], z, false)
        all(iszero, mins) && return -2
        g, winf = common_P1(mins, fill(3, length(mins)))
        n += degree(g) + (winf ? 1 : 0)
    end
    n
end

# exact degenerate fibre points over a root kappa of g (small degree): rank-loss u (common roots of C(kappa,.) and all
# M_j(f(kappa,.))) and base points (common roots of C(kappa,.) and all f_j(kappa,.)), as polynomials in K[u]
function exact_degenerate(f, C, g::ZZPolyRingElem)
    Qt, T = polynomial_ring(QQ, "T")
    gq = Qt([QQ(coeff(g, j)) for j in 0:degree(g)])
    K, kap = number_field(gq, "kap")
    Ku, uu = polynomial_ring(K, "u")
    ev(P::QP) = sum((K(QQ(n, d)) * kap^a * uu^b for (a, b, n, d) in P.t); init=zero(Ku))
    Ck = ev(C); fk = [ev(x) for x in f]
    M = signedM(Qmat(fk))
    Drank = reduce(gcd, M; init=Ck)
    Dzero = reduce(gcd, fk; init=Ck)
    D15 = gcd(Ck, fk[1] * fk[5])    # f_1 f_5 = 0 (inadmissible)
    DM1 = gcd(Ck, M[1])             # M_1 = 0: then c = 0 is an exact root of Phi, and c != 0
    return K, kap, Drank, Dzero, D15, DM1
end
# reduce an element of K = Q(kap) at kap -> k0 in F
function redK(x, k0, F, K)
    s = zero(F)
    for j in 0:degree(K)-1
        c = coeff(x, j)
        s += F(numerator(c)) * inv(F(denominator(c))) * k0^j
    end
    s
end

# residue fiber check with Phi replaced by Phi/c, used only where M_1 = 0 exactly at every lift (then the true scale
# is a root of Phi/c); requires M_2 != 0 at the residue, so that c = 0 is not a residue root of Phi/c
function fiber_check_c0(f)
    K = parent(f[1])
    M = signedM(Qmat(f))
    (iszero(M[1]) && !iszero(M[2])) || return (:degenerate, ["c0 test not applicable"])
    Kc, c = polynomial_ring(K, "c"; cached=true)
    Phi1 = divexact(Phipoly(M, Kc), c)
    cands = []
    croots = [(L, z, false) for (L, z) in all_roots(Phi1)]
    iszero(M[7]) && push!(croots, (K, zero(K), true))
    for (L, c0, cinf) in croots
        fL = [L(x) for x in f]; ML = [L(x) for x in M]
        mins, Kw = node_minors_w(fL, L(c0), cinf)
        Dw = Dprime_w(ML, L(c0), cinf, Kw)
        all(iszero, mins) && return (:degenerate, ["node minors vanish identically"])
        g, winf = common_P1(mins, fill(3, length(mins)))
        if degree(g) >= 1
            iszero(Dw) && return (:degenerate, ["division vanishes identically"])
            degree(gcd(g, Dw)) >= 1 && push!(cands, c0)
        end
        (winf && degree(Dw) < 5) && push!(cands, c0)
    end
    isempty(cands) ? (:excluded, length(croots)) : (:candidates, cands)
end

# multiplicity of the irreducible fac in P (P != 0)
function valf(P, fac)
    iszero(P) && return typemax(Int)
    v = 0
    while degree(P) >= degree(fac)
        q, r = divrem(P, fac)
        iszero(r) || break
        P = q; v += 1
    end
    v
end

function place_test(i, f, C, g::ZZPolyRingElem, primes; maxtries=30, exact=nothing)
    tries = 0
    for p in primes
        F = GF(p); Fx, X = polynomial_ring(F, "X")
        gF = Fx([F(coeff(g, j)) for j in 0:degree(g)])
        degree(gF) < degree(g) && continue
        sq = gcd(gF, derivative(gF))
        roots1 = [-coeff(h, 0) * inv(coeff(h, 1)) for (h, e) in factor(gF) if degree(h) == 1 && e == 1]
        Ku, _ = polynomial_ring(F, "u")
        for k0 in roots1
            iszero(evaluate(sq, k0)) && continue
            Cp = Cu(C, k0, Ku)
            degree(Cp) < degs(C)[2] && continue
            tries += 1
            nex = 0; bad = []; nrank = 0; nzero = 0
            DR = DZ = D1 = DM1 = nothing; n15 = 0; nc0 = 0
            if exact !== nothing
                K, kap, Drank, Dzero, D15, DM1x = exact
                Fu = parent(Cp)
                DR = Fu([redK(coeff(Drank, j), k0, F, K) for j in 0:degree(Drank)])
                DZ = Fu([redK(coeff(Dzero, j), k0, F, K) for j in 0:degree(Dzero)])
                D1 = Fu([redK(coeff(D15, j), k0, F, K) for j in 0:degree(D15)])
                DM1 = Fu([redK(coeff(DM1x, j), k0, F, K) for j in 0:degree(DM1x)])
                degree(DM1) < degree(DM1x) && continue
                # leading coefficients must stay units so that every exact root reduces to a root
                (degree(DR) < degree(Drank) || degree(DZ) < degree(Dzero) || degree(D1) < degree(D15)) && continue
            end
            for (fac, mult) in factor(Cp)
                L, z = degree(fac) == 1 ? (F, -coeff(fac, 0) * inv(coeff(fac, 1))) : finite_field(fac, "z")
                fv = [evalQP(x, L(k0), z) for x in f]
                res = fiber_check(fv)
                if res[1] != :excluded && DM1 !== nothing && valf(DM1, fac) == mult
                    # every lift has M_1 = 0 exactly, so Phi = c * Phi1 there and c != 0: test with Phi1
                    r2 = fiber_check_c0(fv)
                    if r2[1] == :excluded
                        res = r2; nc0 += 1
                    end
                end
                if res[1] == :excluded
                    nex += 1
                # an exact polynomial D | C(kappa,.) whose reduction contains fac with the full multiplicity of fac in
                # C(k0,.): every root of C(kappa,.) reducing to this residue root is a root of D (multiplicities add up)
                elseif D1 !== nothing && valf(D1, fac) == mult
                    n15 += 1        # every lift has f_1 f_5 = 0 exactly
                elseif DR !== nothing && res[1] == :degenerate && valf(DR, fac) == mult
                    nrank += 1      # every lift is an exact rank-loss point
                elseif DZ !== nothing && res[1] == :degenerate && valf(DZ, fac) == mult
                    nzero += 1      # every lift is an exact base point of f (Section 5)
                else
                    push!(bad, (string(z), mult, res))
                end
            end
            (nrank > 0 || nzero > 0 || n15 > 0 || nc0 > 0) && println("    place p=$p k0=$k0: exact rank-loss points $nrank, exact base points $nzero, exact f_1 f_5 = 0 points $n15, excluded after removing the exact root c = 0 (M_1 = 0 at every lift) $nc0")
            if isempty(bad)
                ctrl = [node_only_count([evalQP(x, L(k0), z) for x in f]) for (L, z) in all_roots(Cp)]
                println("    deletion control at p=$p k0=$k0: residue (c,w) with Phi = 0 and node minors = 0, no division, per u0: $ctrl")
                return (:excluded, p, k0, nex)
            end
            println("    place p=$p k0=$k0: excluded $nex, not excluded: $bad"); flush(stdout)
            tries >= maxtries && return (:open, tries)
        end
    end
    return (:open, tries)
end
function main()
    name, f, C = load_spec(ARGS[1]); i = parse(Int, ARGS[2])
    maxtries = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 30
    Zx, k = polynomial_ring(ZZ, "k")
    facs = []
    for l in readlines("runs/chart$i/factors.txt")
        x = split(l)
        push!(facs, (parse(Int, x[1]), Zx([ZZ(parse(BigInt, s)) for s in x[3:end]])))
    end
    primes = reverse([parse(Int, l) for l in readlines("primes61.txt")])
    sel = ARGS[3] == "all" ? (1:length(facs)) : [parse(Int, ARGS[3])]
    for n in sel
        e, g = facs[n]
        degree(g) <= 0 && continue          # integer content
        t0 = time()
        ex = nothing
        if degree(g) <= 40
            ex = exact_degenerate(f, C, g)
            println("chart $i factor $n: exact over Q(k)/g: rank-loss polynomial degree $(degree(ex[3])), base-point polynomial degree $(degree(ex[4])), f_1 f_5 = 0 polynomial degree $(degree(ex[5]))")
        end
        res = place_test(i, f, C, g, primes; maxtries=maxtries, exact=ex)
        println("chart $i factor $n (degree $(degree(g)), multiplicity $e): ", res, "  ($(round(time() - t0; digits=1)) s)")
        flush(stdout)
    end
end
main()
