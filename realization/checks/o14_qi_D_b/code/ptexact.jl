# Q18: exact branch-2 test at a single chart point over a number field K = Q[X]/m (spec layout of
# o14_a2_endcharts_b2/specs/pt_*.json: m, a and b as polynomials in the root X, h and q in (a,b), flag).
#   julia ptexact.jl spec.json
# Candidate shapes f = h + lambda q: lambda a common root of all flag minors A_i + lambda B_i (if they all vanish
# identically: a free pencil, every lambda), and of the tail T(lambda) = det[Q(f), J^2 q] unless T = 0;
# lambda = oo (shape q, q_5 = 0) is inadmissible. [X] D(lambda) = Res_c(Phi,Phi')/(K_7 M_7); Dgood = the candidate
# polynomial gcd'ed with D, with all roots of f_1 f_5 gcd(M_j) removed. Dgood = 1 excludes the point exactly.
using Nemo, JSON
include("br2.jl"); include("util.jl")
parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))
function minorsR(f)
    R = parent(f[1]); Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1); Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    [(-1)^(j - 1) * det(Q[[r for r in 1:7 if r != j], :]) for j in 1:7]
end
function strip_all(D, X)
    while true
        g = gcd(D, X); degree(g) == 0 && return D; D = divexact(D, g)
    end
end
function main()
    spec = JSON.parsefile(ARGS[1]); flag = spec["flag"]
    Qx, X = polynomial_ring(QQ, "X")
    m = Qx([parseq(s) for s in spec["m"]]); @assert is_irreducible(m)
    if degree(m) == 1
        K = QQ; r = -coeff(m, 0) // coeff(m, 1)
    else
        K, r = number_field(m, "r")
    end
    a0 = sum(K(parseq(s)) * r^(i - 1) for (i, s) in enumerate(spec["a"]))
    b0 = sum(K(parseq(s)) * r^(i - 1) for (i, s) in enumerate(spec["b"]))
    hv = [qeval(QP(x), a0, b0) for x in spec["h"]]; qv = [qeval(QP(x), a0, b0) for x in spec["q"]]
    Kl, lam = polynomial_ring(K, "lam")
    f = [hv[j] + lam * qv[j] for j in 1:5]
    # flag minors as polynomials in lam
    if flag == "F2"
        col(v, sh) = [(i - sh >= 1 && i - sh <= 5) ? Kl(v[i-sh]) : zero(Kl) for i in 1:6]
        Jf = [i >= 2 && i <= 6 ? f[i-1] * QQ(1, i) : zero(Kl) for i in 1:6]
        A = matrix(Kl, hcat(col(hv, 0), col(qv, 0), col(hv, 1), col(qv, 1), Jf))
        mins = [det(A[[rr for rr in 1:6 if rr != d], :]) for d in 1:6]
    else
        tfp = [j * f[j] for j in 1:5]
        A = matrix(Kl, hcat([Kl(x) for x in hv], [Kl(x) for x in qv], tfp))
        mins = [det(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
    end
    G = reduce(gcd, mins; init=zero(Kl))
    println("[$(spec["name"])] base degree $(degree(m)); flag minors: ", iszero(G) ? "all identically zero (free pencil)" : "common factor of degree $(degree(G)) in lambda")
    Qm = zero_matrix(Kl, 7, 7)
    for j in 1:5
        Qm[j, 1] = f[j]; Qm[j+1, 2] = f[j]; Qm[j+2, 3] = f[j]
        Qm[j+1, 4] = f[j] * QQ(1, j + 1); Qm[j+2, 5] = f[j] * QQ(1, j + 1)
        Qm[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2)); Qm[j+2, 7] = Kl(qv[j]) * QQ(1, (j + 1) * (j + 2))
    end
    T = det(Qm)
    M = minorsR(f)
    Kc, c = polynomial_ring(Kl, "c")
    Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
    D = degree(Phi) == 6 ? divexact(resultant(Phi, derivative(Phi)), KC[7] * M[7]) : error("M_7 identically 0")
    cand = iszero(G) ? D : gcd(G, D)
    iszero(T) || (cand = gcd(cand, T))
    X0 = f[1] * f[5] * reduce(gcd, M)
    Dg = strip_all(cand, X0)
    println("   tail ", iszero(T) ? "identically zero" : "degree $(degree(T))", "; D degree $(degree(D)); candidates (gcd with flags/tail) degree $(degree(iszero(G) ? D : gcd(G,D))); after removing f_1 f_5 = 0 and rank < 6: degree $(degree(Dg))")
    if degree(Dg) == 0
        println("RESULT [$(spec["name"])]: EXCLUDED exactly")
    else
        println("RESULT [$(spec["name"])]: remaining admissible candidates of degree $(degree(Dg)): ", Dg)
    end
end
main()
