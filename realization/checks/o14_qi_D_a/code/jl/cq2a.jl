# Common-quartic component of ordinary II-beta F2 (chart 3 F2), branch 2, phase A (symbolic set-up).
# E(k,x): the (3,3) cubic (end_checks/README.md "The free pencil on the cubic"); q_* = t(t-1)(t-k)(t-x);
# shape f = (t - z) q_*.  Checks: (i) E equals the A2 check's pencil curve of chart 3 F2 up to a constant (data);
# (ii) q_* lies in the opening plane span(h, q) modulo E; (iii) the tail T = det[Q(f), J^2 q] factored over Q.
include("branch2.jl")
using JSON
parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
R, (k, x, z) = polynomial_ring(QQ, ["k", "x", "z"])
E = 18 * k^3 * (x - 1)^2 + k^2 * (-12 * x^3 - 15 * x^2 + 65 * x - 37) + k * (24 * x^3 - 25 * x^2 - 21 * x + 20) - 12 * x^3 + 23 * x^2 - 10 * x
println("E = ", E, "; irreducible: ", is_irreducible(E))
ch = JSON.parsefile(ARGS[1])
tm(ts) = sum((parseq(t[3], t[4]) * k^t[1] * x^t[2] for t in ts); init = zero(R))
h = [tm(p) for p in ch["h"]]; q = [tm(p) for p in ch["q"]]
# q_* coefficients t^1..t^4
qs = [zero(R) for _ in 1:5]
pq = [zero(R), one(R)]                                   # t
for r in (one(R), k, x)
    global pq = vcat([zero(R)], pq) .- vcat(r .* pq, [zero(R)])   # multiply by (t - r)
end
qstar = [pq[i+1] for i in 1:4]                          # coefficients of t^1..t^4
qs[1:4] = qstar
println("q_* = ", qstar)
A = hcat(h, q, qs)
mins = [det_lap(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
println("(ii) all 3x3 minors of [h, q, q_*] divisible by E: ", all(divides(m, E)[1] for m in mins))
f = [-z * qs[1], qs[1] - z * qs[2], qs[2] - z * qs[3], qs[3] - z * qs[4], qs[4]]   # (t - z) q_*
println("f_1 = ", factor(f[1]), "; f_5 = ", f[5])
Q = Qmat(f)
J2q = [zero(R) for _ in 1:7]
for i in 1:5
    J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
end
T = det_lap(hcat(Q, J2q))
println("T: degrees (k,x,z) = ", (degree(T, 1), degree(T, 2), degree(T, 3)))
for (g, e) in factor(T)
    println("  factor degrees ", (degree(g, 1), degree(g, 2), degree(g, 3)), " multiplicity ", e,
            length(g) < 12 ? string("  ", g) : "")
end
M = signedM(f)
println("M_j degrees (k,x,z): ", [(degree(m, 1), degree(m, 2), degree(m, 3)) for m in M])
println("common factor of the M_j: ", factor(reduce(gcd, M)))
