# Exact eliminants on a free pencil f(l) = h + l q over a base point defined over a number field (order "ba":
# b a root of the irreducible m1(b), a from the second polynomial, which must be linear in a).
#   julia exact_pencil.jl spec.json
# Computes P1(7), P2(7), P1(1), P2(1) exactly in K[l] (K = Q(b)), their gcd over K, and for every irreducible factor
# of the gcd whether all M_j vanish modulo it (rank below six) and the values of f_1, f_5.
include("common.jl")

function main()
    spec = JSON.parsefile(ARGS[1])
    ch = load_chart(spec["datadir"], spec["chart"], spec["flag"])
    st = spec["sets"][1]
    m1 = QP(st["tri"][1]); m2 = QP(st["tri"][2])
    Qx, x = polynomial_ring(QQ, "x")
    q(n, d) = QQ(n) // QQ(d)
    d1 = degs(m1)[2]
    P1 = sum((q(n, d) * x^j for (i, j, n, d) in m1.t); init=zero(Qx))
    @assert is_irreducible(P1)
    K, beta = number_field(P1, "beta")
    @assert degs(m2)[1] == 1 "second polynomial must be linear in a"
    c1 = sum((K(q(n, d)) * beta^j for (i, j, n, d) in m2.t if i == 1); init=zero(K))
    c0 = sum((K(q(n, d)) * beta^j for (i, j, n, d) in m2.t if i == 0); init=zero(K))
    alpha = -c0 // c1
    ev(P) = sum((K(q(n, d)) * alpha^i * beta^j for (i, j, n, d) in P.t); init=zero(K))
    hv = [ev(z) for z in ch.h]; qv = [ev(z) for z in ch.q]
    println("[$(spec["name"])] number field of degree $(degree(K)); h = ", hv, "; q = ", qv); flush(stdout)
    R, l = polynomial_ring(K, "l")
    f = [R(hv[j]) + l * R(qv[j]) for j in 1:5]
    Rc, c = polynomial_ring(R, "c")
    Q = Qmat(f); M = signedM(Q)
    contM = reduce(gcd, M)
    println("  gcd of the seven M_j in K[l]: degree $(degree(contM))"); flush(stdout)
    Phi = Phipoly(M, Rc)
    Ps = []
    for r in (7, 1)
        E = cramerE(Q, r, Rc); nE = r == 7 ? 5 : 6
        H = E[1] * E[5]^2 - E[2] * E[4] * E[5] + E[3] * E[4]^2
        D = Dprime(M, Rc)
        lin = sum(D[m+1] * (-c * E[4])^m * E[5]^(5 - m) for m in 0:5)
        push!(Ps, fres(Phi, H, 6, 3 * nE), fres(Phi, lin, 6, 5 + 5 * (nE + 1)))
        println("  pivot $r done: degrees ", degree(Ps[end-1]), " ", degree(Ps[end])); flush(stdout)
    end
    G = reduce(gcd, Ps)
    println("  exact gcd over K: degree $(degree(G))")
    for (g, e) in factor(G)
        degree(g) == 0 && continue
        rk = all(iszero(rem(m, g)) for m in M)
        println("   factor of degree $(degree(g)), multiplicity $e: all M_j = 0 (rank < 6): $rk, f_1 = 0: ",
                iszero(rem(f[1], g)), ", f_5 = 0: ", iszero(rem(f[5], g)))
    end
    # lambda = oo (shape q): the pencil parameter is finite in characteristic zero; q_5 = 0 in any case
    println("  shape q at lambda = oo has f_5 = q_5 = ", qv[5])
end

main()
