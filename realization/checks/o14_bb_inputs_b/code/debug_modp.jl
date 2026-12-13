# Checker B debug/control: the own pipeline of verify_fibre.jl run modulo a prime in F_p[D]/C(a0,D), and
# compared with the round-6 checker-B trace (realization/checks/cgpt_o14_round6_b/code, loaded in a module).
# usage: julia debug_modp.jl STATE TABLE IDENTITY_MODP_FILE p a0num a0den
include(joinpath(@__DIR__, "src_own.jl"))
module Old
include(joinpath(ENV["OLD6"], "src6.jl"))
end

st = ARGS[1]; tablef = ARGS[2]; idmodf = ARGS[3]; p = parse(Int, ARGS[4])
a0q = QQ(parse(Int, ARGS[5]), parse(Int, ARGS[6]))
F = GF(p)
RF, x = polynomial_ring(F, "D")
tf(q) = F(numerator(q)) * inv(F(denominator(q)))
forms, _ = Old.read_table(tablef)
a0 = tf(a0q)
Cp = Old.form_at_a(forms[1], a0, RF)
println("deg C = ", degree(Cp), " squarefree ", degree(gcd(Cp, derivative(Cp))) == 0)
hv = [tf(q) for q in high_moments(st, a0q)]
src = source_ratfun(st, nothing, RF, x; hv = hv)
S10, S11 = first_subresultant(src.P, src.Q, RF)
A, pr = residue_ring(RF, Cp)
cn = pr(-S10); cd = pr(S11)
c = cn * inv(cd)
println("P(c), Q(c) zero: ", iszero(sum(pr(src.P[k+1]) * c^k for k in 0:6)), " ", iszero(sum(pr(src.Q[k+1]) * c^k for k in 0:7)))
Mi = moment_data()[2]
ell = reduce(lcm, [denominator(src.n[j]) for j in 0:6])
nt = Dict(j => pr(numerator(src.n[j] * ell)) for j in 0:6)
f = zpoly(A)
for i in 1:6
    f[i+1] = sum(cq(cn, Mi[i, j]) * cn^j * cd^(6 - j) * nt[j] for j in 1:6)
end
Tn, Td = numerator(src.T), denominator(src.T)
zn = cd * pr(Td) - cn * pr(Tn); zd = cd * pr(Td)
v = Dop_h(zn, zd, f)
tr = trace_h(f, v, [1, 2, 3, 4], (5, 6))
println("membership: ", all(iszero, tr.memb))
tau_own = tr.taun * inv(tr.taud)
# old pipeline (round-6 checker B)
md = Old.moment_data()
Dv = pr(x)
T, s, be, n = Old.source6(st, A(a0), Dv)
P, Q = Old.scale_polys(Dv, T, s, be, n, md)
cold = Old.scale_root(P, Q)
println("c own == c old: ", c == cold, ";  T own == T old: ", pr(Tn) * inv(pr(Td)) == T)
fo = Old.f_from(cold, n, md)
zo = 1 - cold * T
uo, E = Old.local_identity_residual(fo, s, be, 1 - cold * Dv, zo)
op = Old.opposite(fo, uo)
println("tau own == tau old: ", tau_own == op.tau)
idl = readlines(idmodf)
Hc = parse.(Int, split(idl[1])); Uc = [parse.(Int, split(idl[j+1])) for j in 1:54]
evp(cs, a) = (r = zero(F); for k in length(cs):-1:1; r = r * a + F(cs[k]); end; r)
Hv = evp(Hc, a0); Up = sum(evp(Uc[j+1], a0) * x^j for j in 0:53)
println("identity with own tau: ", tau_own * pr(Up) == Hv * pr(derivative(Cp)))
println("identity with old tau: ", op.tau * pr(Up) == Hv * pr(derivative(Cp)))
