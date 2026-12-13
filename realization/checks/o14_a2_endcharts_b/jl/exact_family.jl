# Exact (over Q) eliminants on a rational one-parameter family of shapes.
#   julia exact_family.jl spec.json
# The spec's curve must be linear in b (b = -C0(a)/C1(a)) or, with "swap": true, linear in a.
# Shape: f(a) = C1(a)^delta_b f*(a, -C0/C1)  (polynomial), with its polynomial content removed.
# Eliminants P1(7), P2(7), P1(1), P2(1) as in engine.jl, computed exactly in Q[a]; G = gcd over Q; factors of G
# are printed with exact tests: rank of Q(f) on the factor (all seven M_j vanish modulo it?), vanishing of
# f_1 or f_5, and the value of the chart guards.
using Nemo, JSON
include("engine.jl")

function main()
    spec = JSON.parsefile(ARGS[1])
    fs = [QP(x) for x in spec["fstar"]]; C = QP(spec["curve"])
    sw = get(spec, "swap", false)
    R, a = polynomial_ring(QQ, "a")
    q(n, d) = QQ(n) // QQ(d)
    # bivariate as Dict (i,j) => coefficient, after optional swap
    bi(P) = [sw ? (j, i, n, d) : (i, j, n, d) for (i, j, n, d) in P.t]
    Ct = bi(C)
    @assert maximum(t[2] for t in Ct) == 1 "curve must be linear in the fiber variable"
    C1 = sum((q(n, d) * a^i for (i, j, n, d) in Ct if j == 1); init=zero(R))
    C0 = sum((q(n, d) * a^i for (i, j, n, d) in Ct if j == 0); init=zero(R))
    db = maximum(maximum([t[2] for t in bi(x)]; init=0) for x in fs)
    # f_j(a) = C1^db * f*_j(a, -C0/C1)
    f = [sum((q(n, d) * a^i * (-C0)^j * C1^(db - j) for (i, j, n, d) in bi(x)); init=zero(R)) for x in fs]
    cont = reduce(gcd, f)
    f = [divexact(x, cont) for x in f]
    println("[$(spec["name"])] exact family: shape degree ", maximum(degree.(f)), ", removed content ", factor(cont))
    flush(stdout)
    Rc, c = polynomial_ring(R, "c")
    Q = Qmat(f)
    M = signedM(Q)
    contM = reduce(gcd, M)
    println("  content of the seven M_j (rank-loss points of the family): ", factor(contM)); flush(stdout)
    Phi = Phipoly(M, Rc)
    Ps = []
    for r in (7, 1)
        E = cramerE(Q, r, Rc)
        nE = r == 7 ? 5 : 6
        H = E[1] * E[5]^2 - E[2] * E[4] * E[5] + E[3] * E[4]^2
        t0 = time()
        P1 = fres(Phi, H, 6, 3 * nE)
        D = Dprime(M, Rc)
        lin = sum(D[m+1] * (-c * E[4])^m * E[5]^(5 - m) for m in 0:5)
        P2 = fres(Phi, lin, 6, 5 + 5 * (nE + 1))
        println("  pivot $r: degrees P1 = $(degree(P1)), P2 = $(degree(P2)) ($(round(time() - t0; digits=1)) s)"); flush(stdout)
        push!(Ps, P1, P2)
    end
    G = reduce(gcd, Ps)
    println("  exact gcd G over Q: degree $(degree(G))"); flush(stdout)
    for (g, e) in factor(G)
        # exact tests modulo the irreducible factor g
        if degree(g) == 0; continue; end
        rk = all(iszero(rem(m, g)) for m in M)
        f1 = iszero(rem(f[1], g)); f5 = iszero(rem(f[5], g))
        println("   factor ", degree(g) <= 4 ? string(g) : "of degree $(degree(g))", "  multiplicity $e:",
                " all M_j = 0 (rank < 6): $rk, f_1 = 0: $f1, f_5 = 0: $f5, divides content of M: ", iszero(rem(contM, g)))
    end
    flush(stdout)
end

main()
