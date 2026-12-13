# Checker A, B-B inputs, item 3: an exact computation of the reflected trace tau on rational fibres a = a0 of the
# I-beta / II-alpha source curve, independent of ChatGPT's code, to compare with ChatGPT's exact.cpp.
#
# Uses checker B's round-6 implementation (realization/checks/cgpt_o14_round6_b/code/src6.jl, core.jl, iibtest.jl;
# own derivation of the local rows, own six-moment inverse and pairing kernel, own reflected-plane code), run here
# over Q instead of F_p: the ring is A = Q[D]/C(a0,D), C taken from the round-5 integer table (only C is used;
# c is computed as the common root of the two scale polynomials by Euclid in A[c], not by the table's cofactors).
# Every inverse in A is checked (Nemo throws on a non-unit), so a successful run gives tau at all 54 points.
#
# usage: julia --project=ENV tau_julia.jl B6CODE STATE TABLE IDENTITY OUT a0 [a0 ...]   (a0 like -2 or -1/2)
# Writes, per fibre, lines "TAU a0 coeffs..." (coefficients of the reduced representative in ascending powers of D,
# as num/den) to OUT and prints the comparison with the table and the identity tau*U = H*C_D in A.
b6 = ARGS[1]
include(joinpath(b6, "src6.jl"))
st = ARGS[2]; tablef = ARGS[3]; idf = ARGS[4]; outf = ARGS[5]
a0s = [let p = split(s, "/"); length(p) == 1 ? QQ(parse(BigInt, p[1])) : QQ(parse(BigInt, p[1]), parse(BigInt, p[2])) end
       for s in ARGS[6:end]]

Qx, x = polynomial_ring(QQ, "D")
md = moment_data()
forms, Ipair = read_table(tablef)
Mi = md[2]
println("table inverse pairing equals our six-moment inverse: ",
        all(QQ(Ipair[6*(r-1)+k][1], Ipair[6*(r-1)+k][2]) == Mi[r, k] for r in 1:6, k in 1:6))

t0 = time()
idl = readlines(idf)
length(idl) == 55 || error("identity rows: ", length(idl))
Hc = parse.(BigInt, split(idl[1])); Uc = [parse.(BigInt, split(idl[j+1])) for j in 1:54]
idl = nothing
println("identity read: ", length(Hc), " H coefficients, U rows of ", length(Uc[1]), " entries, ", round(time() - t0, digits = 1), " s")
evq(cs, a) = (r = zero(QQ); for k in length(cs):-1:1; r = r * a + QQ(cs[k]); end; r)

open(outf, "w") do io
    for a0 in a0s
        t1 = time()
        Cf = form_at_a(forms[1], a0, Qx)
        sqf = degree(gcd(Cf, derivative(Cf))) == 0
        println("\n=== ", st, " a0 = ", a0, ": deg C(a0,.) = ", degree(Cf), ", squarefree ", sqf)
        (degree(Cf) == 54 && sqf) || continue
        A, pr = residue_ring(Qx, Cf)
        Dv = pr(x); aA = A(a0)
        local T, s, be, n, c
        try
            T, s, be, n = source6(st, aA, Dv)
            P, Q = scale_polys(Dv, T, s, be, n, md)
            inv(P[7])
            c = scale_root(P, Q)
        catch err
            println("  source/scale step failed (non-unit or gcd): ", first(sprint(showerror, err), 120)); continue
        end
        tab = [pr(form_at_a(forms[k], a0, Qx)) for k in 2:11]
        println("  c equals table U/V: ", c == tab[1] * inv(tab[2]), "; T equals table t/u: ", T == tab[3] * inv(tab[4]),
                "; moments proportional to table: ", all(n[j] * tab[5] == tab[4+j] * n[1] for j in 1:6))
        f = f_from(c, n, md)
        y = 1 - c * Dv; z = 1 - c * T
        u, E = local_identity_residual(f, s, be, y, z)
        println("  local identity (D_y+1)(D_z f + s f) = beta f: ", all(iszero, E))
        local op
        try
            op = opposite(f, u)
        catch err
            println("  opposite plane failed: ", first(sprint(showerror, err), 120)); continue
        end
        println("  pivot columns ", op.fr, ", membership ", op.memb)
        tau = op.tau
        Hv = evq(Hc, a0)
        Up = sum(evq(Uc[j+1], a0) * x^j for j in 0:53)
        println("  identity tau*U == H*C_D in Q[D]/C(a0,D): ", tau * pr(Up) == Hv * pr(derivative(Cf)),
                "; tau a unit: ", try inv(tau); true catch; false end, "; ", round(time() - t1, digits = 1), " s")
        tl = lift(tau)
        print(io, "TAU ", a0)
        for k in 0:53
            print(io, " ", coeff(tl, k))
        end
        println(io)
        flush(io); flush(stdout)
    end
end
