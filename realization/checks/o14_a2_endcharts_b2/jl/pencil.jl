# Pencils f = h + lam q over a base point (a, b) defined over a number field K = Q(theta), m(theta) = 0.
#   julia pencil.jl spec.json
# spec: m (coefficients of m in theta, ascending, as "num/den"), a, b (polynomials in theta, same format),
#       h, q (QP term lists in (a,b)), name.
# 1. exact over K: flag minors (5x5 minors of [h, q, t h, t q, J f]) as polynomials in lam; tail T(lam) = det[Q(f), J^2 q];
# 2. node eliminant S(lam) = Res_c^(6,15)(Phi, H) (pivot row 7; vanishes at every A2 one-end solution, NOTES.md),
#    exact in K[lam] by interpolation at 181 rational points (degree <= 180);
# 3. G = S (free pencil) or gcd(S, T); exact degenerate polynomials (rank < 6: gcd of the M_j; f_1 = 0; f_5 = 0)
#    and their exact multiplicities in G;
# 4. place test (see below). lam = oo is the shape q, which has q_5 = 0 (f_5 = 0).
include("engine.jl")
using JSON

parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))

function flagminors(hv, qv, lamv)
    K = parent(hv[1])
    f = [hv[j] + lamv * qv[j] for j in 1:5]
    col(v, sh) = [ (i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(K) for i in 1:6 ]
    Jf = [i >= 2 && i <= 6 ? f[i-1] * inv(K(i)) : zero(K) for i in 1:6]
    A = matrix(K, hcat(col(hv, 0), col(qv, 0), col(hv, 1), col(qv, 1), Jf))
    [det(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
end
function tailT(fv, qv)
    K = parent(fv[1])
    Q = Qmat(fv)
    J2q = [i >= 3 ? qv[i-2] * inv(K((i - 1) * i)) : zero(K) for i in 1:7]
    det(hcat(Q, matrix(K, 7, 1, J2q)))
end
function Sfree(fv)
    Q = Qmat(fv)
    Kc, c = polynomial_ring(parent(fv[1]), "c"; cached=true)
    M = signedM(Q); E = cramerE(Q, 7, Kc)
    fres(Phipoly(M, Kc), E[1] * E[5]^2 - E[2] * E[4] * E[5] + E[3] * E[4]^2, 6, 15)
end

function main()
    spec = JSON.parsefile(ARGS[1]); name = spec["name"]
    Qt, T = polynomial_ring(QQ, "T")
    m = Qt([parseq(x) for x in spec["m"]])
    @assert is_irreducible(m)
    K, th = number_field(m, "th")
    av = sum(parseq(x) * th^(i - 1) for (i, x) in enumerate(spec["a"]))
    bv = sum(parseq(x) * th^(i - 1) for (i, x) in enumerate(spec["b"]))
    h = [QP(x) for x in spec["h"]]; q = [QP(x) for x in spec["q"]]
    hv = [evalQP(x, av, bv) for x in h]; qv = [evalQP(x, av, bv) for x in q]
    println("[$name] base field degree $(degree(K)); h = $hv; q = $qv"); flush(stdout)
    Kl, lam = polynomial_ring(K, "lam")
    # flag minors: linear in lam
    flag = get(spec, "flag", "F2")
    function f4m(lamv)
        f = [hv[j] + lamv * qv[j] for j in 1:5]
        A = matrix(K, hcat(hv, qv, [K(j) * f[j] for j in 1:5]))
        [det(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
    end
    fm0 = flag == "F4" ? f4m(zero(K)) : flagminors(hv, qv, zero(K))
    fm1 = flag == "F4" ? f4m(one(K)) : flagminors(hv, qv, one(K))
    println("[$name] flag ($flag) minors vanish identically in lam: ", all(iszero, fm0) && all(iszero, fm1))
    # tail: degree <= 6 in lam
    xs7 = [K(i) for i in 0:7]
    Tl = interpolate(Kl, xs7, [tailT([hv[j] + x * qv[j] for j in 1:5], qv) for x in xs7])
    println("[$name] tail polynomial in lam: degree $(iszero(Tl) ? -1 : degree(Tl))"); flush(stdout)
    xs = [K(i) for i in 0:181]
    t0 = time()
    ys = [Sfree([hv[j] + x * qv[j] for j in 1:5]) for x in xs]
    Sl = interpolate(Kl, xs[1:181], ys[1:181])
    @assert evaluate(Sl, xs[182]) == ys[182]
    println("[$name] node eliminant S(lam): degree $(degree(Sl)) ($(round(time() - t0; digits=1)) s)"); flush(stdout)
    @assert !iszero(Sl)
    # exact degenerate roots (small polynomials): rank loss (gcd of the M_j), f_1 = 0, f_5 = 0
    fl = [Kl([hv[j], qv[j]]) for j in 1:5]
    Ml = signedM(Qmat(fl))
    Drank = reduce(gcd, Ml)
    degen = []      # (polynomial D, squarefree, exact multiplicity e of D in the candidate polynomial)
    G = iszero(Tl) ? Sl : gcd(Sl, Tl)
    # at a point that is not a pencil base the flag minors A_i + lam B_i must vanish too (F2 minors as in flagminors;
    # for an F4 chart use flag = "F4" in the spec: 3x3 minors of [h, q, t f'])
    flagp = [Kl([fm0[i], fm1[i] - fm0[i]]) for i in 1:length(fm0)]
    if !all(iszero, flagp)
        for P in flagp
            iszero(P) || (G = gcd(G, P))
        end
        println("[$name] not a pencil base: G includes the flag minors, degree $(degree(G))")
        if degree(G) <= 0
            println("[$name] RESULT: excluded (no lam satisfies the flag minors together with the eliminants)"); return
        end
    end
    println("[$name] candidate polynomial G: degree $(degree(G)) ($(iszero(Tl) ? "free pencil: G = S" : "G = gcd(S, T)"))")
    @assert !iszero(fl[1]) && !iszero(fl[5])   # otherwise the whole pencil has f_1 = 0 or f_5 = 0
    for (lab, D0) in (("rank<6", Drank), ("f_1=0", fl[1]), ("f_5=0", fl[5]))
        degree(D0) > 0 && println("[$name] exact degenerate polynomial $lab: degree $(degree(D0))")
    end
    Dl = one(Kl)
    for D0 in (Drank, fl[1], fl[5])
        degree(D0) > 0 && (Dl = lcm(Dl, D0))
    end
    for (lab, D) in (("degenerate (rank<6 or f_1 f_5 = 0)", Dl),)
        degree(D) <= 0 && continue
        Ds = divexact(D, gcd(D, derivative(D)))
        # exact multiplicity structure: P_0 = Ds, P_j = gcd(P_{j-1}, G^(j-1) mod P_{j-1}) has the roots of Ds with
        # multiplicity >= j in G; the roots of multiplicity exactly j are those of P_j / P_{j+1}
        P = Ds; Gd = G; j = 0; Ps = [Ds]
        while degree(P) > 0
            Pn = gcd(P, rem(Gd, P))
            push!(Ps, Pn); P = Pn; Gd = derivative(Gd); j += 1
        end
        for jj in 1:length(Ps)-1
            Qe = divexact(Ps[jj+1], length(Ps) >= jj + 2 ? Ps[jj+2] : one(Kl))
            degree(Qe) > 0 && (push!(degen, (lab, Qe, jj)); println("[$name] exact degenerate polynomial $lab: roots of exact multiplicity $jj in G: degree $(degree(Qe))"))
        end
        degree(Ps[2]) < degree(Ds) && println("[$name]   ($lab: $(degree(Ds) - degree(Ps[2])) roots are not roots of G)")
    end
    flush(stdout)
    # place test: every root of G mod p (one per F_p-irreducible factor) is either nondegenerate and excluded by the
    # residue fiber check, or it is a simple root of the reduction of an exact degenerate polynomial D and its
    # multiplicity in G mod p equals the exact multiplicity e of D in G (so the only characteristic-zero root of G
    # reducing to it is the exact degenerate root).
    primes = [parse(Int, l) for l in readlines("primes61.txt")]
    for p in primes[end-40:end]
        F = GF(p); Fx, X = polynomial_ring(F, "X")
        dens = lcm([denominator(coeff(m, i)) for i in 0:degree(m)])
        mF = Fx([F(numerator(coeff(m, i) * dens)) for i in 0:degree(m)])
        (degree(mF) < degree(m) || degree(gcd(mF, derivative(mF))) > 0) && continue
        r1 = [(-coeff(g, 0) * inv(coeff(g, 1))) for (g, e) in factor(mF) if degree(g) == 1]
        isempty(r1) && continue
        th0 = r1[1]
        function red(x)   # element of K -> F
            s = zero(F)
            for i in 0:degree(K)-1
                cq = coeff(x, i)
                iszero(F(denominator(cq))) && error("denominator")
                s += F(numerator(cq)) * inv(F(denominator(cq))) * th0^i
            end
            s
        end
        redp(P) = Fx([red(coeff(P, i)) for i in 0:degree(P)])
        try
            gF = redp(G)
            degree(gF) < degree(G) && continue
            dF = [(lab, redp(Ds), e) for (lab, Ds, e) in degen]
            any(degree(x[2]) < degree(Ds) for (x, (l2, Ds, e2)) in zip(dF, degen)) && continue
            if !isempty(dF)   # all exact degenerate polynomials together squarefree modulo p (distinct residue roots)
                Pall = prod(x[2] for x in dF)
                degree(gcd(Pall, derivative(Pall))) > 0 && continue
            end
            hF = [red(x) for x in hv]; qF = [red(x) for x in qv]
            nex = 0; ndeg = 0; bad = []
            for (fac, mult) in factor(gF)
                L, z = degree(fac) == 1 ? (F, -coeff(fac, 0) * inv(coeff(fac, 1))) : finite_field(fac, "z")
                lab0 = nothing
                for (lab, DF, e) in dF
                    if iszero(rem(DF, fac))
                        lab0 = (lab, e)
                    end
                end
                if lab0 !== nothing
                    if mult == lab0[2]
                        ndeg += 1; continue
                    else
                        push!(bad, ("root of $(lab0[1]) with multiplicity $mult in G mod p, exact $(lab0[2])")); continue
                    end
                end
                res = fiber_check([L(hF[j]) + z * L(qF[j]) for j in 1:5])
                res[1] == :excluded ? (nex += 1) : push!(bad, res)
            end
            println("[$name] place p = $p, theta0 = $th0: residue roots of G (one per F_p-factor): excluded by the fiber check $nex, exact degenerate roots $ndeg, open $(length(bad)) $(bad)")
            flush(stdout)
            if isempty(bad)
                println("[$name] RESULT: excluded (place p = $p)")
                return
            end
        catch e
            println("  p = $p skipped: $e")
        end
    end
    println("[$name] RESULT: NOT excluded by the place tests tried")
end
main()
