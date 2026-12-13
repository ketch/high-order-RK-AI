# Q18, common-quartic component: the factors of F left by cqplace.jl.
#   julia cqdegen.jl fi1 fi2 ...
# [P, X] Over K = Q[k]/g (kappa a root): C(x) = C3(kappa, x), L(x) = z^3-coefficient of Tt(kappa, x, z).
# (a) G1 = gcd(C, L): the x-roots at which Tt drops degree in z exactly. If deg G1 = 1 (root xi in K): z = oo gives the
#     shape q* (f_5 = 0, inadmissible); the finite z are the roots of Tt(kappa, xi, z) in K[z]; exactly over K:
#     D(z) = homogeneous scale discriminant of f = (t - z) q*, X = f_1 f_5 gcd(M_j); Dg = gcd(Tt, D) with all roots of X
#     removed; Dg = 1 excludes x = xi exactly.
# (b) The complementary piece Cc = C / G1^oo has Tt of full z-degree at each of its roots. Place test: simple root
#     k0 of g mod p, Cc reduced of full degree, every residue root x0 with lc_z Tt(k0,x0) != 0, every residue z0;
#     br2_test (refined residue condition, br2.jl) on residue points with S = 0. A residue root x0 of the reduced Cc
#     is not a reduction of a root of G1 if the reductions are coprime (checked).
using Nemo, JSON
include("br2.jl")

function minorsR(f)
    R = parent(f[1]); Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1); Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
end
function strip_all(D, X)
    while true
        g = gcd(D, X); degree(g) == 0 && return D; D = divexact(D, g)
    end
end
function removeall(C, G)
    while degree(gcd(C, G)) > 0
        C = divexact(C, gcd(C, G))
    end
    C
end

function main()
    pr = JSON.parsefile("cq/prep.json")
    Tt = [(Int(t[1]), Int(t[2]), Int(t[3]), parse(BigInt, t[4])) for t in pr["Tt"]]
    C3 = [(Int(t[1]), Int(t[2]), parse(BigInt, t[3])) for t in pr["C3"]]
    facs = [split(l) for l in readlines("cq/factors.txt")]
    plist = [p for p in 1000000007:2:1000300000 if is_prime(ZZ(p))]
    for fi in [parse(Int, a) for a in ARGS]
        dg = parse(Int, facs[fi][2]); cs = [QQ(parse(BigInt, s)) for s in facs[fi][3:end]]
        Qk, _ = polynomial_ring(QQ, "k"); g = Qk(cs)
        K, ka = dg == 1 ? (QQ, -coeff(g, 0) // coeff(g, 1)) : number_field(g, "ka")
        Kx, x = polynomial_ring(K, "x")
        C = sum((K(n) * ka^i * x^j for (i, j, n) in C3); init=zero(Kx))
        Lc = sum((K(n) * ka^i * x^j for (i, j, m, n) in Tt if m == 3); init=zero(Kx))
        G1 = gcd(C, Lc)
        println("factor $fi (degree $dg): deg C3(kappa,.) = $(degree(C)); deg gcd(C3, lc_z Tt) = $(degree(G1))")
        # (a)
        if degree(G1) == 1
            xi = -coeff(G1, 0) * inv(coeff(G1, 1))
            Kz, z = polynomial_ring(K, "z")
            Tz = sum((K(n) * ka^i * xi^j * z^m for (i, j, m, n) in Tt); init=zero(Kz))
            qs = [-ka * xi, ka * xi + ka + xi, -ka - xi - 1, one(K)]
            f = [-z * qs[1]; [qs[i-1] - z * qs[i] for i in 2:4]; Kz(qs[4])]
            M = minorsR(f)
            Kc, c = polynomial_ring(Kz, "c")
            Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
            D = degree(Phi) == 6 ? divexact(resultant(Phi, derivative(Phi)), KC[7] * M[7]) : error("deg Phi < 6")
            X = f[1] * f[5] * reduce(gcd, M)
            Dg = iszero(Tz) ? strip_all(D, X) : strip_all(gcd(Tz, D), X)
            println("   (a) x = xi in K: Tt(kappa, xi, z) ", iszero(Tz) ? "identically zero" : "of degree $(degree(Tz))",
                    "; admissible z with a repeated scale: degree $(degree(Dg)) ", degree(Dg) == 0 ? "=> EXCLUDED exactly" : "=> REMAINING")
        elseif degree(G1) > 1
            println("   (a) gcd of degree $(degree(G1)) > 1: not handled"); continue
        end
        # (b)
        Cc = removeall(C, G1)
        redK(a, k0, F) = K === QQ ? F(numerator(a)) * inv(F(denominator(a))) :
                         sum(F(numerator(coeff(a, t))) * inv(F(denominator(coeff(a, t)))) * k0^t for t in 0:dg-1)
        settled = degree(Cc) == 0
        ntry = 0
        for p in plist
            settled && break
            ntry >= 6 && break
            F = GF(p); Fx, _ = polynomial_ring(F, "y")
            any(iszero(F(denominator(c0))) for c0 in cs) && continue
            gp = Fx([F(numerator(c0)) * inv(F(denominator(c0))) for c0 in cs]); degree(gp) == dg || continue
            rts = [r for (L, r, m) in roots_closure(gp) if L === F && !iszero(derivative(gp)(r))]
            isempty(rts) && continue
            k0 = rts[1]
            Ccp = try Fx([redK(coeff(Cc, t), k0, F) for t in 0:degree(Cc)]) catch; continue end
            G1p = degree(G1) > 0 ? Fx([redK(coeff(G1, t), k0, F) for t in 0:degree(G1)]) : one(Fx)
            (degree(Ccp) == degree(Cc) && degree(gcd(Ccp, G1p)) == 0) || continue
            ntry += 1
            out = []; ok = true
            for (L1, x0, m1) in roots_closure(Ccp)
                Lz, _ = polynomial_ring(L1, "z"; cached=false)
                tc = [zero(L1) for _ in 0:3]
                for (i, j, mm, n) in Tt; tc[mm+1] += L1(n) * L1(k0)^i * x0^j; end
                Tz = Lz(tc)
                if degree(Tz) != 3
                    ok = false; push!(out, (:residue_degree_drop,)); break
                end
                kk = L1(k0); qs = [-kk * x0, kk * x0 + kk + x0, -kk - x0 - 1, one(L1)]
                for (L2, z0, m2) in roots_closure(Tz)
                    q2 = [L2(y) for y in qs]
                    fv = [-z0 * q2[1]; [q2[i-1] - z0 * q2[i] for i in 2:4]; q2[4]]
                    r = br2_test(fv)
                    push!(out, r[1] == :excluded ? (degree(L2), m1, m2, r[1]) : (degree(L2), m1, m2, r[1], "x0 = $x0", "z0 = $z0"))
                    r[1] == :excluded || (ok = false)
                end
            end
            println("   (b) place p = $p, k0 = $k0, complementary x-piece of degree $(degree(Cc)): ", out)
            ok && (settled = true)
        end
        println("   => factor $fi ", settled ? "EXCLUDED (b)" : "(b) NOT settled")
        flush(stdout)
    end
end
main()
