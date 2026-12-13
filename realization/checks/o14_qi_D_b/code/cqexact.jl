# Q18, common-quartic component: exact degenerate points over the factors left by cqdegen.jl (b).
#   julia cqexact.jl fi1 fi2 ...
# [P, X] Over K = Q[k]/g: for each condition set H (rank loss: all M_j = 0; repeated root of the binary sextic at
# c = 0: M_1 = M_2 = 0; at c = oo: M_6 = M_7 = 0), the x-values of points (x, z) of {C3 = 0, Tt = 0} on which H holds
# divide G_H = gcd(C3(kappa,.), Res_z(Tt, H_a) for a in H) (resultants computed over Q[k,x], reduced to K[x]).
# For a K-rational candidate xi, the z-values divide gcd(Tt(kappa,xi,.), H_a(kappa,xi,.)). At each exact point
# (xi, zeta) in K^2: exact f, M; rank loss, f_1 f_5 = 0, or the stripped exact scale form has no nonzero repeated root
# (gcd over K) excludes the point. At a degree-one place: every degenerate residue point (from cqdegen.jl) that is a
# simple point of the residue scheme and equals the reduction of an exact degenerate point has that exact point as its
# only lift; if every residue point is either excluded by br2_test or such, the factor is excluded.
using Nemo, JSON
include("br2.jl")

function main()
    pr = JSON.parsefile("cq/prep.json")
    TtL = [(Int(t[1]), Int(t[2]), Int(t[3]), parse(BigInt, t[4])) for t in pr["Tt"]]
    C3L = [(Int(t[1]), Int(t[2]), parse(BigInt, t[3])) for t in pr["C3"]]
    facs = [split(l) for l in readlines("cq/factors.txt")]
    R, (k, x) = polynomial_ring(QQ, ["k", "x"]); Rz, z = polynomial_ring(R, "z")
    Tt = sum((QQ(n) * k^i * x^j * z^m for (i, j, m, n) in TtL); init=zero(Rz))
    qz = [-k * x, k * x + k + x, -k - x - 1, one(R)]
    f = [-z * qz[1]; [qz[i-1] - z * qz[i] for i in 2:4]; Rz(qz[4])]
    Q = zero_matrix(Rz, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1); Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    M = [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
    t0 = time()
    Res = [resultant(Tt, M[j]) for j in 1:7]
    println("resultants Res_z(Tt, M_j) over Q[k,x] computed ($(round(time()-t0; digits=1)) s)"); flush(stdout)
    sets = Dict("rank" => collect(1:7), "zero" => [1, 2], "inf" => [6, 7])
    for fi in [parse(Int, a) for a in ARGS]
        dg = parse(Int, facs[fi][2]); cs = [QQ(parse(BigInt, s)) for s in facs[fi][3:end]]
        Qk, _ = polynomial_ring(QQ, "kk"); g = Qk(cs)
        K, ka = dg == 1 ? (QQ, -coeff(g, 0) // coeff(g, 1)) : number_field(g, "ka")
        Kx, X = polynomial_ring(K, "X"); KZ, Z = polynomial_ring(K, "Z")
        tox(P) = sum((K(c) * ka^e[1] * X^e[2] for (c, e) in zip(coefficients(P), exponent_vectors(P))); init=zero(Kx))
        C = sum((K(n) * ka^i * X^j for (i, j, n) in C3L); init=zero(Kx))
        println("factor $fi (degree $dg):")
        for (name, js) in sets
            G = reduce(gcd, [tox(Res[j]) for j in js]; init=C)
            print("   set $name: x-candidates of degree $(degree(G))")
            if degree(G) == 0
                println(); continue
            elseif degree(G) > 1
                println(" (not K-rational: not handled)"); continue
            end
            xi = -coeff(G, 0) * inv(coeff(G, 1))
            atxi(P) = sum((K(c) * ka^e[1] * xi^e[2] * Z^m for m in 0:degree(P) for (c, e) in zip(coefficients(coeff(P, m)), exponent_vectors(coeff(P, m)))); init=zero(KZ))
            Gz = reduce(gcd, [atxi(M[j]) for j in js]; init=atxi(Tt))
            print("; z-candidates at xi of degree $(degree(Gz))")
            if degree(Gz) != 1
                println(" (not handled)"); continue
            end
            ze = -coeff(Gz, 0) * inv(coeff(Gz, 1))
            fz = [ev for ev in (begin
                qs = [-ka * xi, ka * xi + ka + xi, -ka - xi - 1, one(K)]
                [-ze * qs[1]; [qs[i-1] - ze * qs[i] for i in 2:4]; qs[4]]
            end)]
            Mx = [atxi(M[j])(ze) for j in 1:7]
            nz = [j for j in 1:7 if !iszero(Mx[j])]
            if isempty(nz)
                println("; exact point: rank < 6 (inadmissible)")
            elseif iszero(fz[1] * fz[5])
                println("; exact point: f_1 f_5 = 0 (inadmissible)")
            else
                lo, hi = minimum(nz), maximum(nz)
                Kc, c = polynomial_ring(K, "c")
                Phis = sum(KC[j] * Mx[j] * c^(j - lo) for j in lo:hi)
                gg = gcd(Phis, derivative(Phis))
                gg = degree(gg) > 0 && iszero(coeff(gg, 0)) ? divexact(gg, c^(findfirst(i -> !iszero(coeff(gg, i)), 0:degree(gg)) - 1)) : gg
                println("; exact point: exact nonzero M_j = $nz; nonzero repeated scales: degree $(degree(gg))", degree(gg) == 0 ? " (excluded)" : " (REMAINING)")
            end
            # residue images of the exact point at the places used in cqdegen
            # reduction at the first place used by cqdegen.jl (p = 1000000007 unless stated there)
            for pp in (1000000007, 1000000009)
                F = GF(pp); Fy, _ = polynomial_ring(F, "y")
                gp = Fy([F(numerator(c0)) * inv(F(denominator(c0))) for c0 in cs])
                rts = [r for (L, r, m) in roots_closure(gp) if L === F && !iszero(derivative(gp)(r))]
                isempty(rts) && continue
                k0 = rts[1]
                red(a) = K === QQ ? F(numerator(a)) * inv(F(denominator(a))) : sum(F(numerator(coeff(a, t))) * inv(F(denominator(coeff(a, t)))) * k0^t for t in 0:dg-1)
                println("      reduction at p = $pp, k0 = $k0: (x, z) = ($(red(xi)), $(red(ze)))")
            end
        end
        flush(stdout)
    end
end
main()
