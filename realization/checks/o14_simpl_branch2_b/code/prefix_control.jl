# Positive and negative controls for the opposite-prefix polynomials (P7, P12).
# Positive: at points of C over F_p with a root c of Phi in F_p, the end's OWN normal (signed maximal minors of
# the physical Q(f)) must give P7, P12 with a common root (the end's double node). Negative: change S_7.
# usage: julia prefix_control.jl remaining.json p npoints
include("modcommon.jl")
path = ARGS[1]; p = parse(Int, ARGS[2]); npts = parse(Int, ARGS[3])
S = mod_setup(path, p)
F = S.Fp
Fx, X = polynomial_ring(F, "X"); Fy, Gv = polynomial_ring(F, "G")
using Random
Random.seed!(20261214 + p)
done = 0; tries = 0; posok = 0; negok = 0; refl = 0; nodeok = 0
while done < npts && tries < 20000
    global tries += 1
    k0 = F(rand(2:p-1))
    Ck = spec_x(S.C, k0, Fx)
    degree(Ck) == 29 || continue
    for x0 in roots(Ck)
        done >= npts && break
        vv = [evaluate(a, [k0, x0]) for a in S.v]
        (iszero(vv[1]) || iszero(vv[5]) || iszero(x0) || k0 == 1) && continue
        mm = [evaluate(a, [k0, x0]) for a in S.m]
        all(iszero, mm) && continue
        Fc, c = polynomial_ring(F, "c")
        Phi = sum(KVEC[j] * mm[j] * c^(j - 1) for j in 1:7)
        cs = [r for r in roots(Phi) if !iszero(r)]
        isempty(cs) && continue
        c0 = cs[1]
        fphys = [vv[i] * c0^(5 - i) for i in 1:5]
        Mphys = [evaluate(mj, fphys) for mj in S.mcof .|> (q -> map_coefficients(a -> qf(F, a), q))]
        P7, P12 = prefix_from_S(Mphys, Fy)
        g = gcd(P7, P12)
        Mbad = copy(Mphys); Mbad[7] += one(F)
        Q7, Q12 = prefix_from_S(Mbad, Fy)
        gb = gcd(Q7, Q12)
        # the reflected normal of the same shape, for comparison (no reason to share a root)
        R7, R12 = prefix_polys(fphys, Fy)
        # is the common root the end's own F2 double node?  (t - G/c) h in <f, t f, J f>, normalized units,
        # with h = (t - x) t (t - 1)(t - 1/2)(t - k) (II-beta opening, interior/README.md)
        isnode = false
        if degree(g) == 1
            Gn = (-coeff(g, 0) // coeff(g, 1)) // c0
            Ft, t = polynomial_ring(F, "t")
            h = (t - x0) * t * (t - 1) * (t - qf(F, QQ(1, 2))) * (t - k0)
            fn = sum(vv[i] * t^i for i in 1:5)
            Jfn = sum(vv[i] * qf(F, QQ(1, i + 1)) * t^(i + 1) for i in 1:5)
            cols = [(t - Gn) * h, fn, t * fn, Jfn]
            Mt = matrix(F, 7, 4, [coeff(cols[j], i) for i in 0:6 for j in 1:4])
            isnode = rank(Mt) == 3
        end
        isnode && (global nodeok += 1)
        global done += 1
        degree(g) >= 1 && (global posok += 1)
        degree(gb) == 0 && (global negok += 1)
        degree(gcd(R7, R12)) == 0 && (global refl += 1)
        println("k0 ", k0, " x0 ", x0, " c0 ", c0, ": own normal deg P7, P12 = ", degree(P7), ", ", degree(P12),
                "  deg gcd = ", degree(g), " (root ", degree(g) == 1 ? -coeff(g, 0) // coeff(g, 1) : "-",
                ");  perturbed S_7: deg gcd = ", degree(gb), ";  reflected normal of the same shape: deg gcd = ", degree(gcd(R7, R12)))
    end
end
println("positive controls with a common root: ", posok, " of ", done, ";  negative controls with gcd 1: ", negok, " of ", done,
        ";  reflected normal of the same shape with gcd 1: ", refl, " of ", done,
        ";  common root = own F2 double node (rank [(t-G)h, f, tf, Jf] = 3): ", nodeok, " of ", done)
