# Place tests on the first-pivot chart of an exceptional II-beta pencil (same construction as pencil.jl, over F_p):
# for a factor g(a) of Lambda (or of its norm, quadratic case) and primes p: at each simple root a0 of g mod p
# (quadratic case: for each root k_i of 9k^2-23k+15 mod p with r0(a0) + r1(a0) k_i = 0), enumerate all residue
# nodes D0 (roots of gcd_D(E, R) over F_p-bar, E of full degree), check the first-pivot guards at D0, then all
# residue scales (gcd_c(P, Q)) and the reflected-plane test at each. Lambda(a0) = 0 is checked (control).
# usage: julia pencil_place.jl case factor_index p1 p2 ...
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__, "opp.jl"))
case = ARGS[1]; fidx = parse(Int, ARGS[2])
lines = readlines("work/pencil_$(case)_factors.txt")
parts = split(lines[fidx + 1])
gco = [QQ(parse(BigInt, split(replace(z, "//" => "/"), "/")[1]), length(split(replace(z, "//" => "/"), "/")) > 1 ? parse(BigInt, split(replace(z, "//" => "/"), "/")[2]) : 1) for z in parts[2:end]]
println("case ", case, ", factor ", fidx, ": degree ", length(gco) - 1, ", multiplicity ", parts[1])
if case == "quad"
    rr = [[QQ(parse(BigInt, split(replace(z, "//" => "/"), "/")[1]), length(split(replace(z, "//" => "/"), "/")) > 1 ? parse(BigInt, split(replace(z, "//" => "/"), "/")[2]) : 1) for z in split(l)] for l in readlines("work/pencil_quad_r0r1.txt")]
end
function pencil_polys(F, k0, X0)
    PR, (av, Dv, cv) = polynomial_ring(F, ["a", "D", "c"])
    kk0 = PR(k0); XX0 = PR(X0)
    phi = 6 * kk0^2 - 15 * kk0 + 10
    Fj = [kk0^j - kk0^3 * phi for j in 1:5]
    A = [one(PR)]; Pp = [zero(PR)]
    for j in 1:5
        push!(A, XX0 * A[j]); push!(Pp, XX0 * Pp[j] + Fj[j])
    end
    n = [av * A[j] + Pp[j] for j in 1:6]
    D, c = Dv, cv
    M4 = rows3to6(n, D)
    Efull = det(matrix(PR, M4))
    M3 = M4[2:4, :]
    cof = [(-1)^(i + 1) * det3(M3[:, setdiff(1:4, i)]) for i in 1:4]
    t, s0, b0, u = cof
    V = 2 * D * t
    N0 = 2 * (3 * (D * u + t) - D * s0) * n[1] + (b0 - 3 * (4 * u - s0)) * n[2]
    N = [V * n[j] for j in 1:6]
    cq(q) = PR(fq(F, q))
    P = sum(cq(W0[j]) * c^j * N[j] for j in 1:6) - N0
    Jf1 = sum(cq(WJ[j]) * c^j * N[j] for j in 1:6); f1 = sum(cq(WF1[j]) * c^j * N[j] for j in 1:6)
    Q = D * (c * t * Jf1 + (s0 - 2 * u) * N0 + (u - c * t) * cq(KAPPA) * f1) - 2 * t * N0 - (2 * (s0 - 3 * u) + b0) * N[1]
    return (PR = PR, n = n, E = Efull, P = P, Q = Q, t = t, s0 = s0, b0 = b0, u = u)
end
function sylv(a::Vector, b::Vector, Rg)
    ma = length(a) - 1; nb = length(b) - 1; Nn = ma + nb
    Mt = zero_matrix(Rg, Nn, Nn)
    for i in 1:nb, j in 0:ma; Mt[i, i+ma-j] = a[j+1]; end
    for i in 1:ma, j in 0:nb; Mt[nb+i, i+nb-j] = b[j+1]; end
    Mt
end
# univariate in D / c over a field FF from a polynomial in (a, D, c) after substituting a0 (and D0)
function uni(p, FF, a0, var; D0 = nothing)
    Ru, z = polynomial_ring(FF, "z")
    r = zero(Ru)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        v = FF(lift(ZZ, cf)) * a0^ex[1]
        if var == 2
            ex[3] == 0 || error("c in a D-polynomial")
            r += v * z^ex[2]
        else
            r += v * D0^ex[2] * z^ex[3]
        end
    end
    r
end
function test_root(p, k0, X0, a0F)
    F = GF(p)
    pp = pencil_polys(F, k0, X0)
    degE = degree(pp.E, 2)
    out = "p=$p k=$k0 a0=$a0F:"
    FF = F
    Ed = uni(pp.E, FF, a0F, 2)
    Rd_ = parent(Ed)
    cP = [uni(coeff(pp.P, [3], [j]), FF, a0F, 2) for j in 0:6]
    cQ = [uni(coeff(pp.Q, [3], [j]), FF, a0F, 2) for j in 0:7]
    Rm = det(sylv(cP, cQ, Rd_))
    dRD = 7 * degree(pp.P, 2) + 6 * degree(pp.Q, 2)
    Lam = det(sylv([coeff(Ed, i) for i in 0:degE], [coeff(Rm, i) for i in 0:dRD], FF))
    out *= " Lambda(a0)=0:$(iszero(Lam)) deg E=$(degree(Ed))/$degE"
    degree(Ed) == degE || return out * " [E degree drop: inconclusive]"
    g = gcd(Ed, Rm)
    out *= " deg gcd_D=$(degree(g))"
    allex = true
    for (h, eh) in factor(g)
        d = degree(h)
        FE, _ = finite_field(p, d, "g")
        emb(z) = FE(lift(ZZ, z))
        Rh, y = polynomial_ring(FE, "y")
        for D0 in roots(sum(emb(coeff(h, i)) * y^i for i in 0:d))
            a0 = emb(a0F)
            ev(q) = sum(emb(cf) * a0^ex[1] * D0^ex[2] for (cf, ex) in zip(coefficients(q), exponent_vectors(q)); init = zero(FE))
            tt, ss, bb, uu = ev(pp.t), ev(pp.s0), ev(pp.b0), ev(pp.u)
            if iszero(uu)
                allex = false; out *= "\n   node D0=$D0 (deg $d): pivot u = 0 [inconclusive]"; continue
            end
            T0 = tt // uu; s0 = ss // uu; be0 = bb // uu
            gds = [D0, T0, D0 - T0, D0 - emb(X0), T0 - emb(X0)]
            Pc = sum(sum(emb(cf) * a0^ex[1] * D0^ex[2] for (cf, ex) in zip(coefficients(coeff(pp.P, [3], [j])), exponent_vectors(coeff(pp.P, [3], [j]))); init = zero(FE)) * y^j for j in 0:6)
            Qc = sum(sum(emb(cf) * a0^ex[1] * D0^ex[2] for (cf, ex) in zip(coefficients(coeff(pp.Q, [3], [j])), exponent_vectors(coeff(pp.Q, [3], [j]))); init = zero(FE)) * y^j for j in 0:7)
            gc = gcd(Pc, Qc)
            out *= "\n   node D0 (residue degree $d, mult $eh): guards nonzero=$(all(!iszero, gds)) deg P=$(degree(Pc)) deg Q=$(degree(Qc)) const P nonzero=$(!iszero(coeff(Pc, 0))) deg gcd_c=$(degree(gc))"
            if !all(!iszero, gds) || degree(Pc) != 6
                allex = false; out *= " [guard or degree drop: inconclusive]"; continue
            end
            degree(gc) == 0 && continue
            for (hc, ec) in factor(gc)
                dc = degree(hc)
                FC, _ = finite_field(p, d * dc, "h")
                embC(z) = FC(lift(ZZ, z))
                Ry, yy = polynomial_ring(FC, "yy")
                a0C = embC(a0F)
                for D0c in roots(sum(embC(coeff(h, i)) * yy^i for i in 0:d))
                    evC(q) = sum(embC(cf) * a0C^ex[1] * D0c^ex[2] for (cf, ex) in zip(coefficients(q), exponent_vectors(q)); init = zero(FC))
                    uC = evC(pp.u); TC = evC(pp.t) // uC; sC = evC(pp.s0) // uC; bC = evC(pp.b0) // uC
                    PcC = sum(evC(coeff(pp.P, [3], [j])) * yy^j for j in 0:6)
                    QcC = sum(evC(coeff(pp.Q, [3], [j])) * yy^j for j in 0:7)
                    nC = [evC(pp.n[j]) for j in 1:6]
                    for c0 in roots(gcd(PcC, QcC))
                        r = source_and_opposite(c0, nC, D0c, TC, sC, bC)
                        ex = r.rank == 4 && !iszero(r.detH) && (!r.memb || !iszero(r.tau))
                        allex &= ex
                        out *= "\n     scale root (factor degree $dc): Eid=0:$(all(iszero, r.Eid)) rank=$(r.rank) detH!=0:$(!iszero(r.detH)) memb=$(r.memb) tau!=0:$(!iszero(r.tau)) excluded=$ex"
                    end
                end
            end
        end
    end
    out * "\n  => all residue candidates excluded: $allex"
end
for p in parse.(Int, ARGS[3:end])
    F = GF(p); Fx, xv = polynomial_ring(F, "x")
    gp = sum(fq(F, gco[i]) * xv^(i - 1) for i in eachindex(gco))
    degree(gp) == length(gco) - 1 || continue
    ks = case == "quad" ? roots(9 * xv^2 - 23 * xv + 15) : [fq(F, case == "5_6" ? QQ(5, 6) : QQ(3, 2))]
    nfound = 0
    for (fct, e) in factor(gp)
        (degree(fct) == 1 && e == 1) || continue
        a0 = -coeff(fct, 0) // coeff(fct, 1)
        for k0 in ks
            X0 = case == "quad" ? 5 - 3 * k0 : fq(F, case == "5_6" ? QQ(0) : QQ(2))
            if case == "quad"
                r0v = sum(fq(F, rr[1][i]) * a0^(i - 1) for i in eachindex(rr[1]))
                r1v = sum(fq(F, rr[2][i]) * a0^(i - 1) for i in eachindex(rr[2]))
                iszero(r0v + r1v * k0) || continue
            end
            println(test_root(p, k0, X0, a0))
            nfound += 1
        end
        nfound >= 2 && break
    end
end
