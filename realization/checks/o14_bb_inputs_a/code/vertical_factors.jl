# Checker A, B-B inputs, item 1: which factors besides the source curve C can the scale resultant Res_c(P,Q) of the
# I-beta / II-alpha backward chart have? (Own computation modulo p; the source rows are checker B's src6.jl, an
# independent derivation from ChatGPT's backward.py.)  Over K = F_p(a), at fixed random D = D0, solve rows 4,5,6 for
# T, s, beta and rows 3,2 for n_1, n_0, form P(c), Q(c), and factor numerator and denominator of Res_c(P,Q) in F_p[a].
# Every factor must be C(a,D0) (once) or divide a (a-1) q(a) v(a) * num(T) den(T), with q the opening quadratic and v
# the vertical (2a-5 or a-2). Factors common to two D0 are pure-a factors.
# usage: julia --project=ENV vertical_factors.jl B6CODE STATE TABLE p D0 [D0 ...]
include(joinpath(ARGS[1], "src6.jl"))
st = ARGS[2]; tablef = ARGS[3]; p = parse(Int, ARGS[4]); D0s = parse.(Int, ARGS[5:end])
F = GF(p)
Fa, A = polynomial_ring(F, "a")
K = fraction_field(Fa)
Kc, cc = polynomial_ring(K, "c")
md = moment_data()
forms, _ = read_table(tablef)
q = st == "Ib" ? 2A^2 - 6A + 5 : 6A^2 - 15A + 10
v = st == "Ib" ? 2A - 5 : A - 2
guard_a = A * (A - 1) * q * v
pure = []
for D0 in D0s
    Dv = K(F(D0)); aK = K(A)
    T, s, be, n = source6(st, aK, Dv)
    P, Q = scale_polys(Dv, T, s, be, n, md)
    Pp = sum(P[k] * cc^(k - 1) for k in 1:7); Qp = sum(Q[k] * cc^(k - 1) for k in 1:8)
    r = resultant(Pp, Qp)
    nr, dr = numerator(r), denominator(r)
    # the table's C at D = D0, as a polynomial in a over F_p
    Cf = sum((F(nu) * inv(F(de)) * A^i * F(D0)^j) for (i, j, nu, de) in forms[1])
    tn, td = numerator(T), denominator(T)
    println("=== ", st, " p = ", p, " D0 = ", D0, ": deg P = ", degree(Pp), ", deg Q = ", degree(Qp),
            "; deg_a numerator / denominator of Res_c(P,Q) = ", degree(nr), " / ", degree(dr), "; deg_a C(a,D0) = ", degree(Cf))
    e = 0; rest = nr
    while iszero(rem(rest, Cf))
        rest = divexact(rest, Cf); e += 1
    end
    println("  C(a,D0) divides the numerator exactly ", e, " time(s); gcd(C(a,D0), cofactor) degree ", degree(gcd(Cf, rest)))
    allowed = guard_a * tn * td
    for (fct, m) in factor(rest)
        ok = iszero(rem(allowed, fct))
        println("  numerator cofactor factor degree ", degree(fct), " multiplicity ", m, ": divides a(a-1)q v num(T) den(T): ", ok,
                ok ? "" : "  <-- not a guard factor")
    end
    for (fct, m) in factor(dr)
        ok = iszero(rem(allowed, fct))
        println("  denominator factor degree ", degree(fct), " multiplicity ", m, ": divides a(a-1)q v num(T) den(T): ", ok)
    end
    push!(pure, rest)
end
if length(pure) >= 2
    g = gcd(pure[1], pure[2])
    println("pure-a part (gcd of the numerator cofactors at the first two D0): ",
            [(degree(f), m, iszero(rem(guard_a, f))) for (f, m) in factor(g)], " (degree, multiplicity, divides a(a-1)q v)")
end
