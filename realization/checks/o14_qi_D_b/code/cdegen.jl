# Q18, compact curves: place test with exact classification of degenerate residue points, for the factors of R2
# that cplace.jl leaves (rank loss, zero shape or a vanishing outer scale coefficient at every residue).
#   julia cdegen.jl i fi1 fi2 ...
# [P, X] For an irreducible factor g, K = Q[k]/g, kappa its root. Exactly over K: D_base = gcd(C(kappa,.), f_1..f_5),
# D_f15 = gcd(C, f_1 f_5), D_j = gcd(C, Mt_j) (j = 1..7). At a degree-one place (simple root k0 of g mod p, all
# data integral, lc_u C a unit): a residue root u0 of C(k0, .) of multiplicity m is the reduction of exactly m roots
# of C(kappa, .) (counted with multiplicity). If u0 has multiplicity m in the reduction of an exact divisor D of C,
# then all m lifts are roots of D. Hence: (a) mult in D_base = m: every lift is a base point of the compact shape
# (treated in the original chart coordinates, basepts2.jl); (b) mult in D_f15 = m: f_1 f_5 = 0 at every lift
# (inadmissible); (c) Zexact = {j : mult of u0 in D_j = m}: Mt_j = 0 exactly at every lift for j in Zexact; if Zexact
# is everything, rank < 6 (inadmissible); otherwise the scale polynomial is sum over j not in Zexact, and with
# lo/hi = first/last j not in Zexact, br2_test (Mt_lo, Mt_hi residues must be units) decides the residue point.
using Nemo, JSON
include("br2.jl"); include("util.jl")

function mult_at(P, r)       # multiplicity of the root r (in an extension L) of the univariate P over F_p
    L = parent(r); Lx, _ = polynomial_ring(L, "y"; cached=false)
    Q = Lx([L(coeff(P, i)) for i in 0:degree(P)])
    iszero(Q) && return typemax(Int)
    m = 0
    while degree(Q) >= 1 && iszero(Q(r))
        Q = divexact(Q, gen(Lx) - r); m += 1
    end
    m
end

function sylv(F, G, m, n)
    L = parent(F[1]); N = m + n; S = zero_matrix(L, N, N)
    for r in 1:n, j in 0:m; S[r, r+j] = F[m-j+1]; end
    for r in 1:m, j in 0:n; S[n+r, r+j] = G[n-j+1]; end
    det(S)
end
Sres(Mv) = (L = parent(Mv[1]); a = [L(KC[j]) * Mv[j] for j in 1:7]; sylv(a, [L(j) * a[j+1] for j in 1:6], 6, 5))

function main()
    i = parse(Int, ARGS[1])
    d = JSON.parsefile("specs/chart$i.json"); fQ = [QP(x) for x in d["f"]]; CQ = QP(d["C"])
    MtQ = [QP(x) for x in JSON.parsefile("r2/chart$(i)_Mt.json")]
    facs = [split(l) for l in readlines("r2/chart$i/factors.txt")]
    plist = [p for p in 1000000007:2:1000300000 if is_prime(ZZ(p))]
    for fi in [parse(Int, x) for x in ARGS[2:end]]
        e = parse(Int, facs[fi][1]); dg = parse(Int, facs[fi][2])
        cs = [QQ(parse(BigInt, s)) for s in facs[fi][3:end]]
        Qk, kx = polynomial_ring(QQ, "k"); g = Qk(cs)
        if dg == 1
            K = QQ; ka = -coeff(g, 0) // coeff(g, 1)
        else
            K, ka = number_field(g, "ka")
        end
        Ku, u = polynomial_ring(K, "u")
        upoly(P::QP) = sum((K(QQ(n, dd)) * ka^a * u^b for (a, b, n, dd) in P.t); init=zero(Ku))
        C = upoly(CQ); f = [upoly(x) for x in fQ]; Mt = [upoly(x) for x in MtQ]
        degs_C = qdegs(CQ)[2]
        @assert maximum(qdegs(x)[2] for x in fQ) == 2 && maximum(qdegs(x)[2] for x in MtQ) <= 12
        Dbase = reduce(gcd, f; init=C); Df15 = gcd(C, f[1] * f[5]); Dj = [gcd(C, m) for m in Mt]
        println("factor $fi (degree $dg, multiplicity $e): exact over Q(k)/g: deg C = $(degree(C)); deg D_base = $(degree(Dbase)), ",
                "D_f15 = $(degree(Df15)), D_j = $([degree(x) for x in Dj])")
        redK(x, k0, F) = K === QQ ? F(numerator(x)) * inv(F(denominator(x))) :
                         sum(F(numerator(coeff(x, t))) * inv(F(denominator(coeff(x, t)))) * k0^t for t in 0:dg-1)
        redP(P, k0, F) = polynomial_ring(F, "y"; cached=false)[1]([redK(coeff(P, t), k0, F) for t in 0:degree(P)])
        settled = false; ntry = 0
        for p in plist
            ntry >= 6 && break
            F = GF(p); Fx, _ = polynomial_ring(F, "x")
            any(iszero(F(denominator(c))) for c in cs) && continue
            gp = Fx([F(numerator(c)) * inv(F(denominator(c))) for c in cs]); degree(gp) == dg || continue
            rts = [r for (L, r, m) in roots_closure(gp) if L === F && !iszero(derivative(gp)(r))]
            isempty(rts) && continue
            k0 = rts[1]
            Cp = try redP(C, k0, F) catch; continue end
            degree(Cp) == degree(C) || continue
            ntry += 1
            rb = redP(Dbase, k0, F); rf = redP(Df15, k0, F); rj = [redP(x, k0, F) for x in Dj]
            out = []; allok = true
            for (L, u0, m) in roots_closure(Cp)
                fv = [qeval(x, L(k0), u0) for x in fQ]; Mv = [qeval(x, L(k0), u0) for x in MtQ]
                if !all(iszero, Mv) && !iszero(Sres(Mv))
                    push!(out, (degree(L), m, :S_nonzero)); continue
                end
                if mult_at(rb, u0) == m
                    push!(out, (degree(L), m, :exact_base_point)); continue
                end
                if mult_at(rf, u0) == m
                    push!(out, (degree(L), m, :exact_f1f5_zero)); continue
                end
                Z = [j for j in 1:7 if mult_at(rj[j], u0) == m]
                if length(Z) == 7
                    push!(out, (degree(L), m, :exact_rank_loss)); continue
                end
                lo = minimum(j for j in 1:7 if !(j in Z)); hi = maximum(j for j in 1:7 if !(j in Z))
                Mz = [j in Z ? zero(L) : Mv[j] for j in 1:7]
                # residue S filter (only non-degenerate residues may be skipped)
                r = br2_test(fv; lo=lo, hi=hi, M=Mz)
                push!(out, (degree(L), m, r[1], isempty(Z) ? "" : "exact zeros $Z"))
                r[1] == :excluded || (allok = false)
            end
            if degree(C) < degs_C
                # points of the closure at u = oo over kappa (exact multiplicity degs_C - deg C(kappa, .)):
                # shape = u^2-coefficients of f, normal = u^12-coefficients of Mt (homogenized degrees)
                topf = [sum((K(QQ(n, dd)) * ka^a for (a, b, n, dd) in x.t if b == 2); init=zero(K)) for x in fQ]
                topM = [sum((K(QQ(n, dd)) * ka^a for (a, b, n, dd) in x.t if b == 12); init=zero(K)) for x in MtQ]
                if all(iszero, topf)
                    push!(out, ("u=oo", degs_C - degree(C), :exact_base_point))
                elseif iszero(topf[1] * topf[5])
                    push!(out, ("u=oo", degs_C - degree(C), :exact_f1f5_zero))
                elseif all(iszero, topM)
                    push!(out, ("u=oo", degs_C - degree(C), :exact_rank_loss))
                else
                    Z = [j for j in 1:7 if iszero(topM[j])]
                    lo = minimum(j for j in 1:7 if !(j in Z)); hi = maximum(j for j in 1:7 if !(j in Z))
                    r = br2_test([redK(x, k0, F) for x in topf]; lo=lo, hi=hi, M=[redK(x, k0, F) for x in topM])
                    push!(out, ("u=oo", degs_C - degree(C), r[1]))
                    r[1] == :excluded || (allok = false)
                end
            end
            println("   place p = $p, k0 = $k0: ", out)
            if allok
                println("   => factor $fi EXCLUDED at this place (every residue root either exactly degenerate or excluded)")
                settled = true; break
            end
        end
        settled || println("   => factor $fi NOT settled")
        flush(stdout)
    end
end
main()
