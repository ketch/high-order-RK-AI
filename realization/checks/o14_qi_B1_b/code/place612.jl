# Places on the degree-612 component (Q8 trace witness, Q9 generic node and scale gcds) and positive controls.
# For a line k = m X + b, the primitive residual G (work/G_line_m_b.txt), primes p: at every simple root X0 in F_p
# of G mod p: node gcd gcd_D(E, R) (R = Res_c(P, Q), fixed degrees), scale gcd at the node, guards, local identity
# residual (positive control), four-row rank, det H, membership, reflected trace tau (own opp.jl), and the team's
# earlier tau (work/team_core.jl) as a control where membership holds.
# usage: julia place612.jl m b p1 p2 ...      (also tests ChatGPT's witness (p, X, D, c) = (1009, 7, 463, 259) on k = 2X+3)
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__, "opp.jl"))
module Team
include(joinpath(@__DIR__, "..", "work", "team_core.jl"))
end
S = build_source()
qparse(s) = (p = split(replace(s, "//" => "/"), "/"); QQ(parse(BigInt, p[1]), length(p) > 1 ? parse(BigInt, p[2]) : 1))
m = qparse(ARGS[1]); b = qparse(ARGS[2])
Gc = [ZZ(parse(BigInt, l)) for l in readlines("work/G_line_$(ARGS[1])_$(ARGS[2]).txt")]
function sylv(a::Vector, bb::Vector, Rg)
    ma = length(a) - 1; nb = length(bb) - 1; N = ma + nb
    Mt = zero_matrix(Rg, N, N)
    for i in 1:nb, j in 0:ma; Mt[i, i+ma-j] = a[j+1]; end
    for i in 1:ma, j in 0:nb; Mt[nb+i, i+nb-j] = bb[j+1]; end
    Mt
end
# evaluate a QR polynomial at (k0, X0) in F, return Dict (dD, dc) => F
function spec(p, F, k0, X0)
    T = Dict{Tuple{Int,Int},typeof(k0)}()
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        key = (ex[3], ex[4])
        T[key] = get(T, key, zero(F)) + fq(F, cf) * k0^ex[1] * X0^ex[2]
    end
    T
end
function test_place(p, X0i; Dwant = nothing, cwant = nothing)
    F = GF(p); Fd, Dv = polynomial_ring(F, "D"); Fc, cv = polynomial_ring(F, "c")
    X0 = F(X0i); k0 = fq(F, m) * X0 + fq(F, b)
    Et = spec(S.E, F, k0, X0); Pt = spec(S.P, F, k0, X0); Qt = spec(S.Q, F, k0, X0)
    Epol = sum(get(Et, (i, 0), zero(F)) * Dv^i for i in 0:3)
    cP = [sum(get(Pt, (i, j), zero(F)) * Dv^i for i in 0:3) for j in 0:6]
    cQ = [sum(get(Qt, (i, j), zero(F)) * Dv^i for i in 0:6) for j in 0:7]
    Rm = det(sylv(cP, cQ, Fd))
    g = gcd(Epol, Rm)
    out = "p=$p X0=$X0 k0=$k0: deg E=$(degree(Epol)), R nonzero=$(!iszero(Rm)), deg gcd_D(E,R)=$(degree(g))"
    degree(g) == 1 || return out * "  [node gcd not linear]"
    D0 = -coeff(g, 0) // coeff(g, 1)
    ev(pp) = (T = spec(pp, F, k0, X0); sum(get(T, (i, 0), zero(F)) * D0^i for i in 0:6))
    tt, s0, b0, uu = ev(S.t), ev(S.s0), ev(S.b0), ev(S.u)
    Pc = Fc([sum(get(Pt, (i, j), zero(F)) * D0^i for i in 0:3) for j in 0:6])
    Qc = Fc([sum(get(Qt, (i, j), zero(F)) * D0^i for i in 0:6) for j in 0:7])
    gc = gcd(Pc, Qc)
    out *= " D0=$D0 u=$(uu) t=$(tt) degP=$(degree(Pc)) degQ=$(degree(Qc)) deg gcd_c=$(degree(gc))"
    (degree(gc) == 1 && !iszero(uu)) || return out * "  [scale gcd not linear or u = 0]"
    c0 = -coeff(gc, 0) // coeff(gc, 1)
    T0 = tt // uu; sv = s0 // uu; bev = b0 // uu
    nvals = [begin v = zero(F); for (cf, ex) in zip(coefficients(S.n[j]), exponent_vectors(S.n[j])); v += fq(F, cf) * k0^ex[1] * X0^ex[2]; end; v end for j in 1:6]
    guards = [k0, k0 - 1, X0, ev(S.delta), D0, T0, D0 - T0, D0 - X0, T0 - X0, c0]
    r = source_and_opposite(c0, nvals, D0, T0, sv, bev)
    out *= " c0=$c0 guards nonzero=$(all(!iszero, guards)) Eid=0:$(all(iszero, r.Eid)) rank=$(r.rank) detH!=0:$(!iszero(r.detH)) memb=$(r.memb) tau!=0:$(!iszero(r.tau))"
    if r.memb
        f = f_from_moments(c0, nvals); z = one(F) - c0 * T0
        uvec = padd(Dop(z, f), pscl(sv, f))
        tm = Team.opposite(f[1:8], uvec[1:8])
        out *= " team_tau_equal=$(tm.tau == r.tau)"
    end
    Dwant === nothing || (out *= " (expected D=$Dwant c=$cwant)")
    out
end
println("line k = ", m, " X + ", b)
for p in parse.(Int, ARGS[3:end])
    F = GF(p); Fx, xv = polynomial_ring(F, "x")
    Gp = Fx([F(c) for c in Gc])
    degree(Gp) == length(Gc) - 1 || (println("p=$p: degree drop"); continue)
    for (fct, e) in factor(Gp)
        degree(fct) == 1 || continue
        e == 1 || continue
        X0 = -coeff(fct, 0) // coeff(fct, 1)
        println(test_place(p, lift(ZZ, X0)))
    end
end
if m == 2 && b == 3
    println("ChatGPT's witness: ", test_place(1009, 7; Dwant = 463, cwant = 259))
end
