# Check A, task B1 (Q7): place tests of the high exceptional orbits with own code (ChatGPT's places):
#   5/6: (p, a, D) = (1013, 863, 188);  3/2: (1013, 763, 90);  quadratic: (p, a) = (1013, 421), k = 25 and 878.
# At the place: the high-orbit rational factor (from exceptional_own.jl output) has a simple root a0; the common
# node fibre gcd(E, H) at a0 modulo p; at each common node the pivot-0 local solution, the scale gcd and the
# opposite test (own implementation, place_tools.jl).  Run: julia exceptional_place.jl 5/6|3/2|quad
include(joinpath(@__DIR__, "place_tools.jl"))
which = ARGS[1]
p = 1013; Fp = GF(p)
cases = which == "5/6" ? [(Fp(5)/Fp(6), Fp(0), 863)] :
        which == "3/2" ? [(Fp(3)/Fp(2), Fp(2), 763)] :
        [(Fp(25), 5 - 3Fp(25), 421), (Fp(878), 5 - 3Fp(878), 421)]
# the high-orbit factor
Qa, aq = polynomial_ring(QQ, "a")
lines = readlines(joinpath(@__DIR__, "..", "w", "exceptional_r_" * replace(which, "/" => "_") * ".txt"))
facs = [(parse(Int, split(l)[1]), Qa(eval(Meta.parse(replace(join(split(l)[2:end], " "), "a" => "aq"))))) for l in lines]
high = facs[argmax([degree(f) for (_, f) in facs])][2]
Fa, af = polynomial_ring(Fp, "a")
red(f) = sum(Fp(numerator(coeff(f, i)))*inv(Fp(denominator(coeff(f, i))))*af^i for i in 0:degree(f))
hr = red(high)
a0 = Fp(cases[1][3])
println("[X] ", which, ": high factor degree ", degree(high), "; at p = ", p, ": full degree ", degree(hr) == degree(high),
        ", a0 = ", a0, " root ", evaluate(hr, a0) == 0, ", simple ", evaluate(derivative(hr), a0) != 0)
FD, Dd = polynomial_ring(Fp, "D")
for (k0, x0, _) in cases
    @assert 9k0^2 - 23k0 + 15 == 0 || which != "quad"
    A_, P_, e_, p_, _ = opening_rows(k0, x0)
    println("  k = ", k0, ", x = ", x0, ": e = ", e_, ", p = ", p_)
    nv = [a0*A_[j] + P_[j] for j in 1:6]
    Mv = rows36([FD(v) for v in nv], Dd)
    cv = cofactors3(Mv[2], Mv[3], Mv[4])
    Ev = sum(Mv[1][i]*cv[i] for i in 1:4)
    Dvals = FqFieldElem[]; Hvals = FqFieldElem[]
    for d0 in 0:57
        D0 = Fp(d0)
        tt, ss, bb, uu = [evaluate(v, D0) for v in cv]
        N = Nvector(nv, D0, tt, ss, bb, uu)
        P, Q = scale_polys(N, D0, tt, ss, bb, uu)
        push!(Dvals, D0); push!(Hvals, sylvester_res(P, Q))
    end
    Hv = interpolate(FD, Dvals, Hvals)
    gnode = gcd(Ev, Hv)
    println("   cubic degree ", degree(Ev), "; node gcd with H has degree ", degree(gnode), ", roots ", roots(gnode))
    for D0 in roots(gnode)
        sol = local_solution(Fp, nv, D0)
        sol === nothing && (println("   D = ", D0, ": pivot 0 vanishes"); continue)
        T, s, beta, v = sol
        P, Q = scale_polys_at(Fp, nv, D0, T, s, beta)
        Fc, cvar = polynomial_ring(Fp, "c")
        Pc = sum(P[i]*cvar^(i - 1) for i in 1:7); Qc = sum(Q[i]*cvar^(i - 1) for i in 1:8)
        g = gcd(Pc, Qc)
        println("   D = ", D0, ": T = ", T, ", guards D T (D-T)(D-x)(T-x) != 0: ", D0*T*(D0 - T)*(D0 - x0)*(T - x0) != 0,
                ", deg P = ", degree(Pc), ", P(0) != 0: ", coeff(Pc, 0) != 0, ", scale gcd degree ", degree(g))
        for c0 in roots(g)
            st, trv = opposite_test(Fp, nv, c0, T, s)
            println("     c = ", c0, ": opposite test ", st, ", trace determinant ", trv)
        end
    end
end
