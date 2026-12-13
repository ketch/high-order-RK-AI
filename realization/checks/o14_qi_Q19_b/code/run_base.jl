# Driver: all places of the regular curve over one opening base; orders of D_* and flag charges.
# usage: julia run_base.jl regular_polys.txt BASE Bcap Pcap
#   BASE = rational number (e.g. 3/2), "inf", or a polynomial in k with integer coefficients.
include(joinpath(@__DIR__, "load.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
say(x...) = (println(x...); flush(stdout))
C, v = load_regular(ARGS[1])
base = ARGS[2]; Bcap = parse(Int, ARGS[3]); Pcap = parse(Int, ARGS[4])
Qk, kv = polynomial_ring(QQ, "k")
# x-columns of a bivariate polynomial: c_j(k) in Q[k]
xcols(P, dx) = [sum(coeff(P, [i, j]) * kv^i for i in 0:degree(P, 1); init = zero(Qk)) for j in 0:dx]
Ccols = xcols(C, 29); Vcols = [xcols(y, 8) for y in v]
if base == "inf"
    K0 = QQ; img0 = nothing; dK = 1
    Rt, t = polynomial_ring(K0, "t")
    hom(c, d) = Rt([coeff(c, d - i) for i in 0:d])       # t^d c(1/t)
    fcols = [hom(c, 48) for c in Ccols]; vcolss = [[hom(c, 14) for c in vc] for vc in Vcols]
else
    if occursin("k", base)
        L = eval(Meta.parse(replace(base, "k" => "kv")))
        L = divexact(L, leading_coefficient(L))
        K0, al = number_field(L, "al"; cached = false); img0 = al; dK = degree(L)
    else
        K0 = QQ; al = QQ(eval(Meta.parse(replace(base, "/" => "//")))); img0 = nothing; dK = 1
    end
    Rt, t = polynomial_ring(K0, "t")
    shiftk(c) = (acc = zero(Rt); for i in degree(c):-1:0; acc = acc * (al + t) + K0(coeff(c, i)); end; acc)
    fcols = [shiftk(c) for c in Ccols]; vcolss = [[shiftk(c) for c in vc] for vc in Vcols]
end
say("base ", base, ": field degree ", dK, ", Bcap ", Bcap, ", Pcap ", Pcap)
Kx, X = polynomial_ring(K0, "X"; cached = false)
g0 = sum(K0(coeff(fcols[j+1], 0)) * X^j for j in 0:29)
tomat(cols, dt) = [coeff(cols[b+1], a) for a in 0:dt, b in 0:length(cols)-1]
leaves = []
nroots = 0
T0 = time()
# finite centres
for (g, mu) in factor_over(g0)
    global nroots
    Vx = [sum(K0(coeff(vc[j+1], 0)) * X^j for j in 0:8) for vc in vcolss]
    if mu == 1
        # skip test in the field K0[X]/g: V not all zero, v1 v5 != 0, D(V) != 0 => order 0, charge 0
        if degree(g) == 1
            r = -coeff(g, 0) // coeff(g, 1)
            vals = [evaluate(y, r) for y in Vx]; FF = K0
        else
            FF, rr = residue_field(Kx, g)
            vals = [FF(y) for y in Vx]
        end
        if !all(iszero, vals) && !iszero(vals[1]) && !iszero(vals[5])
            ms = [evaluate(mi, vals) for mi in MCOF]
            D = evaluate(D6, [FF(Kend[i+1]) * ms[i+1] for i in 0:6])
            if !iszero(D)
                say("  centre: simple factor of degree ", degree(g), ": V(r) nonzero, v1 v5 D != 0 -> order 0, charge 0")
                nroots += degree(g) * dK
                continue
            end
        end
    end
    K1, img, r = extend(g)
    Rs1, s1 = polynomial_ring(K1, "s"; cached = false)
    mp(c) = (K1 === K0) ? c : mapel(c, K1, img)
    fc = [Rs1([mp(coeff(fcols[j+1], i)) for i in 0:degree(fcols[j+1])]) for j in 0:29]
    # shift X = r + y
    f = [zero(Rs1) for _ in 0:29]
    for j in 0:29, l in 0:j
        iszero(fc[j+1]) || (f[l+1] += binomial(j, l) * r^(j - l) * fc[j+1])
    end
    im0 = img0 === nothing ? nothing : ((K1 === K0) ? img0 : mapel(img0, K1, img))
    st = St(K1, im0, Rs1, f, EXACT, mu, one(K1), 1, Rs1(r), one(K1), 0, string("x-centre deg ", degree(g), " mult ", mu))
    Vch = [tomat(vc, 14) for vc in vcolss]
    nl = length(leaves)
    process!(st, Vch, leaves, Bcap, Pcap)
    nroots += sum(l.weight * l.N for l in leaves[nl+1:end])
    say("  centre deg ", degree(g), " mult ", mu, ": ", length(leaves) - nl, " leaves, ", round(time() - T0, digits = 1), " s")
end
# centre at X = oo
dg = degree(g0)
if dg < 29
    fr = [fcols[29 - j + 1] for j in 0:29]
    vr = [[vc[8 - j + 1] for j in 0:8] for vc in vcolss]
    Rs1, s1 = polynomial_ring(K0, "s"; cached = false)
    f = [Rs1([coeff(fr[j+1], i) for i in 0:degree(fr[j+1])]) for j in 0:29]
    st = St(K0, img0, Rs1, f, EXACT, 29 - dg, one(K0), 1, zero(Rs1), one(K0), 0, string("x = oo mult ", 29 - dg))
    Vch = [tomat(vc, 14) for vc in vr]
    nl = length(leaves)
    process!(st, Vch, leaves, Bcap, Pcap)
    global nroots += sum(l.weight * l.N for l in leaves[nl+1:end])
    say("  centre x = oo mult ", 29 - dg, ": ", length(leaves) - nl, " leaves")
end
say("geometric roots accounted: ", nroots, " (expected ", 29 * dK, ")")
@assert nroots == 29 * dK
Ttot = 0; Ftot = 0; allexact = true
for l in leaves
    global Ttot += l.weight * l.ordstar; global Ftot += l.weight * l.b; global allexact &= l.exact
    say("  leaf: weight ", l.weight, " e ", l.N, " w ", l.w, " w' ", l.wn, " ord D ", l.ordD, l.exact ? "" : " (>=, at precision)",
            " ord D_* ", l.ordstar, " b(w') ", l.b, " extra ", l.extra, " prec ", l.prec, " cofactor orders ", l.cof_ords, "; point: ", l.adm, "   [", l.path, "]")
    @assert l.extra >= 0 "negative extra charge"
end
say("RESULT base ", base, ": sum ord D_* >= ", Ttot, ", flag charge ", Ftot, ", additional >= ", Ttot - Ftot,
        allexact ? " (all orders exact at working precision)" : " (some orders only lower bounds)", "; time ", round(time() - T0, digits = 1), " s")
