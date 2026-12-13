# Check A, task B1 (Q7): zero normalized node in ordinary II-beta (D = 0 or T = 0).  Own computation:
# exact base locus (Groebner, as in ordinary_rank_own.jl), classification of its factors (rank-deficient opening
# q = 0 versus admissible), and at ChatGPT's simple place the full local test with own code: unique node fibre,
# the row-1 scale polynomial of degree six, all its roots in their residue fields, and the opposite test there.
# Run: julia zero_node_place.jl D|T
include(joinpath(@__DIR__, "place_tools.jl"))
using Groebner

which = ARGS[1]
Rk, (y, w, Dv, X, k) = polynomial_ring(QQ, ["y", "w", "D", "X", "k"])
n, e, pp = ordinary_moments(k, X)
gg = reduce(gcd, n); n = [divexact(v, gg) for v in n]
delta = 6k*X^2 - 15k*X + 10k - 4X^3 + 9X^2 - 5X
guard = k*(k - 1)*X*delta
F5 = [k^j - k^3*(6k^2 - 15k + 10) for j in 1:5]
S4 = [F5[1:4], n[1:4], [n[j + 1]*QQ(1, j + 1) for j in 1:4]]
qraw = [(-1)^(i + 1)*det3([S4[1][j] for j in 1:4 if j != i], [S4[2][j] for j in 1:4 if j != i], [S4[3][j] for j in 1:4 if j != i]) for i in 1:4]
q = [divexact(v, reduce(gcd, qraw)) for v in qraw]

function zrows(nn, which)
    rows = []
    for j in 2:6
        if which == "D"   # D = 0: columns (T, s, beta, 1)
            push!(rows, [-j*(j + 1)*nn[j - 1], -(j + 1)*nn[j], -nn[j], (j + 1)*(j + 2)*nn[j]])
        else              # T = 0: columns (D, R = D s, s, beta, 1)
            push!(rows, [-j*(j + 1)*nn[j - 1], j*nn[j - 1], -(j + 1)*nn[j], -nn[j], (j + 1)*(j + 2)*nn[j]])
        end
    end
    return rows
end
rows = zrows(n, which)
if which == "D"
    eqs = [det4([rows[i] for i in 1:5 if i != o]) for o in 1:5]
else
    Mm = matrix(Rk, 5, 5, [rows[i][j] for i in 1:5 for j in 1:5])
    eqs = [det(Mm)]
    for o in 1:5
        sub = [rows[i] for i in 1:5 if i != o]
        v = [(-1)^(c_ + 1)*det(matrix(Rk, 4, 4, [sub[i][j] for i in 1:4 for j in 1:5 if j != c_])) for c_ in 1:5]
        push!(eqs, v[2]*v[5] - v[1]*v[3])
    end
end
eqs = [f for f in eqs if f != 0]
cm = reduce(gcd, eqs); eqs = [divexact(f, cm) for f in eqs]
isone_ideal(G) = length(G) == 1 && total_degree(G[1]) == 0
G = groebner(vcat(eqs, [y*guard - 1]), ordering = DegRevLex())
Gl = groebner(G, ordering = Lex())
base = [f for f in Gl if degree(f, 1) == 0 && degree(f, 2) == 0]
uni = only([f for f in base if degree(f, 4) == 0 && degree(f, 3) == 0])
linX = only([f for f in base if degree(f, 4) == 1])
facs = [p_ for (p_, _) in factor(uni)]
println("[X] ", which, " = 0: base factors in k of degrees ", [degree(p_, 5) for p_ in facs])
for fac in facs
    # does q vanish on the part of the locus above this factor?
    Gf = groebner(vcat(G, [fac]), ordering = DegRevLex())
    qzero = all(isone_ideal(groebner(vcat(Gf, [w*qi - 1]), ordering = DegRevLex())) for qi in q)
    println("   factor of degree ", degree(fac, 5), ": q vanishes on its fibre (rank-deficient opening): ", qzero)
end
bigf = only([p_ for p_ in facs if degree(p_, 5) > 10])
println("   relative coordinate: lex element linear in X: ", linX != 0)

# ---- the place ----
p = 1009; Fp = GF(p)
k0 = which == "D" ? 88 : 645; X0 = which == "D" ? 234 : 390
Rx, xk = polynomial_ring(Fp, "k")
tored(f) = sum(Fp(numerator(cf))*inv(Fp(denominator(cf)))*xk^ex[5] for (cf, ex) in zip(coefficients(f), exponent_vectors(f)))
bk = tored(bigf)
println("   place ", (p, k0, X0), ": base(k0) = 0: ", evaluate(bk, Fp(k0)) == 0, ", simple: ", evaluate(derivative(bk), Fp(k0)) != 0,
        ", full degree mod p: ", degree(bk) == degree(bigf, 5))
evalF(f, kv, xv) = begin
    s = zero(Fp)
    for (cf, ex) in zip(coefficients(f), exponent_vectors(f))
        @assert ex[1] == 0 && ex[2] == 0 && ex[3] == 0
        s += Fp(numerator(cf))*inv(Fp(denominator(cf)))*kv^ex[5]*xv^ex[4]
    end
    s
end
# the linear element A(k) X + B(k): unit leading coefficient and root X0
Acoef = coeff(linX, [4], [1]); Bcoef = coeff(linX, [4], [0])
Av = evalF(Acoef, Fp(k0), Fp(0)); Bv = evalF(Bcoef, Fp(k0), Fp(0))
println("   linear relative coordinate at the place: leading coefficient unit ", Av != 0, ", X = ", -Bv/Av)
@assert -Bv/Av == Fp(X0)
nF = [evalF(v, Fp(k0), Fp(X0)) for v in n]
println("   guards at the place: k(k-1) X delta = ", evalF(guard, Fp(k0), Fp(X0)), ", q = ", [evalF(v, Fp(k0), Fp(X0)) for v in q])
rF = zrows(nF, which)
A = matrix(Fp, 5, length(rF[1]), [rF[i][j] for i in 1:5 for j in 1:length(rF[1])])
nul, Kn = nullspace(A)
println("   local linear system: kernel dimension ", nul)
@assert nul == 1
v = [Kn[i, 1] for i in 1:size(Kn, 1)]
v = [x/v[end] for x in v]
if which == "D"
    D0 = zero(Fp); T0, s0, b0 = v[1], v[2], v[3]
else
    T0 = zero(Fp); D0, s0, b0 = v[1], v[3], v[4]
    @assert v[2] == D0*s0
end
println("   local solution: D = ", D0, ", T = ", T0, ", s = ", s0, ", beta = ", b0, "; nonzero node, D != T, nodes != X: ",
        (which == "D" ? T0 : D0) != 0, " ", D0 != T0, " ", D0 != Fp(X0) && T0 != Fp(X0))
# row 1 with theta = sum THW c^j n_j: D[(s-2) theta + c T Jf(1) + (1 - cT) kappa f1] - 2 T theta - (2(s-3)+beta) n1 = 0
Fc, cv = polynomial_ring(Fp, "c")
theta = sum(THW[j]*nF[j]*cv^j for j in 1:6)
Jf1 = sum(JF1W[j]*nF[j]*cv^j for j in 1:6)
f1 = sum(F1W[j]*nF[j]*cv^j for j in 1:6)
row1 = D0*((s0 - 2)*theta + cv*T0*Jf1 + (1 - cv*T0)*inv(Fp(56))*f1) - 2*T0*theta - (2*(s0 - 3) + b0)*nF[1]
println("   row-1 scale polynomial: degree ", degree(row1), ", constant term nonzero ", coeff(row1, 0) != 0,
        ", factor degrees ", sort([degree(f_) for (f_, _) in factor(row1)]))
for (fac, mlt) in factor(row1)
    d = degree(fac)
    if d == 1
        Fe = Fp; c0 = -coeff(fac, 0)/coeff(fac, 1)
    else
        Fe, gen = finite_field(p, d, "g")
        Fec, cc = polynomial_ring(Fe, "c")
        fe = sum(Fe(lift(ZZ, coeff(fac, i)))*cc^i for i in 0:d)
        c0 = roots(fe)[1]
    end
    nE = [Fe(lift(ZZ, x)) for x in nF]
    st, trv = opposite_test(Fe, nE, c0, Fe(lift(ZZ, T0)), Fe(lift(ZZ, s0)))
    println("   scale root of a degree-", d, " factor (multiplicity ", mlt, "): opposite test ", st, ", trace determinant nonzero ", trv != 0)
end
