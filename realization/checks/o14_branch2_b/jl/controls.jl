# Positive and negative controls for the opposite-prefix test.
# At F_p points (k0, x0) of the regular curve C with nonzero guards, take the shape f = v(k0,x0)
# in opening units (c = 1), its own normal S = (m_0..m_6) (the stage-eleven row of that end), and
# the true double node G from the F2 flag ((t-G) h in span(f, t f, J f)). Then P7(G) = P12(G) = 0
# must hold, P_G must be proportional to (t-1)(t-k0)(t-x0), and changing S_7 must give gcd 1.
# usage: julia controls.jl p polyfile npoints
include("common_modp.jl"); include("prefix_common.jl")
const p = parse(Int, ARGS[1]); qs = readqpolys(ARGS[2]); npts = parse(Int, ARGS[3])
const Cm = modmat(qs[1], p); const Vm = [modmat(qs[1+i], p) for i in 1:5]
F = GF(p); Fx, X = polynomial_ring(F, "x")
using Random; Random.seed!(11)
done = 0; tries = 0
while done < npts && tries < 10000
    global tries += 1
    k0 = F(rand(2:p-1))
    C0 = Fx(evalk(Cm, k0))
    rts = roots(C0)
    isempty(rts) && continue
    x0 = rts[1]
    (iszero(x0) || iszero(k0 - 1)) && continue
    f = [Fx(evalk(Vm[i], k0))(x0) for i in 1:5]
    (iszero(f[1]) || iszero(f[5])) && continue
    m = cofactors_F(f)
    all(iszero, m) && continue
    # h = (t - x0) t (t-1)(t-1/2)(t-k0), coefficients t^1..t^5
    Ft, t = polynomial_ring(F, "t")
    hp = (t - x0) * t * (t - 1) * (t - inv(F(2))) * (t - k0)
    fp = sum(f[i] * t^i for i in 1:5)
    Jfp = sum(f[i] * inv(F(i + 1)) * t^(i + 1) for i in 1:5)
    # find G: rank [f, t f, J f, t h - G h] <= 3 on powers 1..6
    colv(q) = [coeff(q, j) for j in 1:6]
    base = hcat(colv(fp), colv(t * fp), colv(Jfp))
    FG, G = polynomial_ring(F, "G")
    Mg = matrix(FG, 6, 4, [j <= 3 ? FG(base[r, j]) : FG(coeff(t * hp, r)) - G * FG(coeff(hp, r)) for r in 1:6 for j in 1:4])
    mins = [det(Mg[[r for r in 1:6 if !(r in (r1, r2))], :]) for r1 in 1:6 for r2 in r1+1:6]
    g = reduce(gcd, mins)
    if degree(g) != 1
        println("point k0=$k0 x0=$x0: flag gcd degree $(degree(g)) (not on F2 flag?)"); continue
    end
    Gt = -coeff(g, 0) / coeff(g, 1)
    S = m          # own normal, opening units (c = 1)
    P7, P12, Pc, FGr = prefix_polys(S)
    PG = [Pc[j](Gt) for j in 1:4]
    target = (t - 1) * (t - k0) * (t - x0)
    prop = all(PG[j] * coeff(target, 3) == PG[4] * coeff(target, j - 1) for j in 1:4)
    S2 = copy(S); S2[7] += 1
    Q7, Q12, _, _ = prefix_polys(S2)
    println("k0=$k0 x0=$x0 G=$Gt: P7(G)=", P7(Gt), " P12(G)=", P12(Gt), " deg gcd=", degree(gcd(P7, P12)),
            " P_G ~ (t-1)(t-k)(t-x): ", prop, " | perturbed S_7: deg gcd=", degree(gcd(Q7, Q12)))
    global done += 1
end
