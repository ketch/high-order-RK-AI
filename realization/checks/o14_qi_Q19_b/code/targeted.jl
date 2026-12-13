# Targeted version of run_base.jl for bases of high degree: only the centres where v_1 = 0 or v_5 = 0
# (this includes every centre where all five coordinates vanish). Every other place has extra charge >= 0
# (README superadditivity of the flag weights), so the sum over these centres is a lower bound for A_L.
# usage: julia targeted.jl regular_polys.txt POLY Bcap Pcap
include(joinpath(@__DIR__, "load.jl"))
include(joinpath(@__DIR__, "puiseux.jl"))
say(x...) = (println(x...); flush(stdout))
C, v = load_regular(ARGS[1])
base = ARGS[2]; Bcap = parse(Int, ARGS[3]); Pcap = parse(Int, ARGS[4])
Qk, kv = polynomial_ring(QQ, "k")
xcols(P, dx) = [sum(coeff(P, [i, j]) * kv^i for i in 0:degree(P, 1); init = zero(Qk)) for j in 0:dx]
L = eval(Meta.parse(replace(base, "k" => "kv"))); L = divexact(L, leading_coefficient(L))
K0, al = number_field(L, "al"; cached = false); dK = degree(L)
Rt, t = polynomial_ring(K0, "t")
shiftk(c) = (acc = zero(Rt); for i in degree(c):-1:0; acc = acc * (al + t) + K0(coeff(c, i)); end; acc)
fcols = [shiftk(c) for c in xcols(C, 29)]; vcolss = [[shiftk(c) for c in xcols(y, 8)] for y in v]
say("base ", base, ": field degree ", dK, " (targeted: centres with v_1 v_5 = 0)")
Kx, X = polynomial_ring(K0, "X"; cached = false)
g0 = sum(coeff(fcols[j+1], 0) * X^j for j in 0:29)
@assert degree(g0) == 29
Vx = [sum(coeff(vc[j+1], 0) * X^j for j in 0:8) for vc in vcolss]
T0 = time()
G1 = gcd(g0, Vx[1]); G5 = gcd(g0, Vx[5])
say("gcd(C, v_1) degree ", degree(G1), ", gcd(C, v_5) degree ", degree(G5), "  (", round(time() - T0, digits = 1), " s)")
cents = []
for G in (G1, G5), (g, e) in (degree(G) > 0 ? factor_over(G) : [])
    any(h == g for h in cents) || push!(cents, g)
end
tomat(cols, dt) = [coeff(cols[b+1], a) for a in 0:dt, b in 0:length(cols)-1]
Vch = [tomat(vc, 14) for vc in vcolss]
leaves = []
for g in cents
    K1, img, r = extend(g)
    Rs1, s1 = polynomial_ring(K1, "s"; cached = false)
    mp(c) = (K1 === K0) ? c : mapel(c, K1, img)
    fc = [Rs1([mp(coeff(fcols[j+1], i)) for i in 0:degree(fcols[j+1])]) for j in 0:29]
    f = [zero(Rs1) for _ in 0:29]
    for j in 0:29, l in 0:j
        iszero(fc[j+1]) || (f[l+1] += binomial(j, l) * r^(j - l) * fc[j+1])
    end
    mu = findfirst(j -> !iszero(coeff(f[j+1], 0)), 0:29) - 1
    im0 = (K1 === K0) ? al : mapel(al, K1, img)
    st = St(K1, im0, Rs1, f, EXACT, mu, one(K1), 1, Rs1(r), one(K1), 0, string("x-centre deg ", degree(g), " mult ", mu))
    nl = length(leaves)
    process!(st, Vch, leaves, Bcap, Pcap)
    nr = sum(l.weight * l.N for l in leaves[nl+1:end]; init = 0) + sum(x[5] for x in SKIPPED; init = 0)
    empty!(SKIPPED)
    say("  centre deg ", degree(g), " mult ", mu, ": ", length(leaves) - nl, " leaves, roots ", nr, " (expected ", mu * degree(g) * dK, "), ",
        round(time() - T0, digits = 1), " s")
    @assert nr == mu * degree(g) * dK
end
Ttot = 0; Ftot = 0; Etot = 0; allexact = true
for l in leaves
    global Ttot += l.weight * l.ordstar; global Ftot += l.weight * l.b; global Etot += l.weight * l.extra; global allexact &= l.exact
    say("  leaf: weight ", l.weight, " e ", l.N, " w ", l.w, " w' ", l.wn, " ord D ", l.ordD, l.exact ? "" : " (>=, at precision)",
        " ord D_* ", l.ordstar, " b(w') ", l.b, " extra ", l.extra, " prec ", l.prec, " cofactor orders ", l.cof_ords, "; point: ", l.adm, "   [", l.path, "]")
    @assert l.extra >= 0
end
say("RESULT (targeted) base ", base, ": over the centres with v_1 v_5 = 0: sum ord D_* >= ", Ttot, ", flag charge ", Ftot,
    ", additional >= ", Etot, allexact ? " (all orders exact at working precision)" : " (some orders only lower bounds)", "; time ", round(time() - T0, digits = 1), " s")
