# Exact (number field) version of exc2.jl: for each prime ideal (P1(a), P2(a,b)) of exact_sets.json, work in
# L = Q[a,b]/(P1, P2) (absolute or relative simple extensions) and decide exactly:
#   flag mode: lam from a nonzero B_i; if all B_i = 0 but some A_i != 0, only q (lam = oo, q_5 = 0) remains;
#   shape f: rank loss (all M_j = 0), f_1 f_5 = 0, or gcd(Phi, Phi') = 1 over L (no repeated scale);
#   pencil mode: G = gcd(Disc(lam), tail(lam)) (or Disc if the tail vanishes); exact degenerate part (rank loss,
#   f_1 f_5 = 0) removed; the remaining part must be constant.
# Anything else is reported as needing a place test.
# usage: julia exc2x.jl exact_sets.json chartdir [names...]
include("branch2.jl")
using JSON

const QAB, (a, b) = polynomial_ring(QQ, ["a", "b"])
parsepoly(s) = eval(Meta.parse(replace(s, "**" => "^", "/" => "//")))
parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
evterms(ts, a0, b0, K) = sum((K(parseq(t[3], t[4])) * a0^t[1] * b0^t[2] for t in ts); init = zero(K))

function sylv(x, y, R)
    m = length(x) - 1; n = length(y) - 1
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i+m-j] = x[j+1]
    end
    for i in 1:m, j in 0:n
        S[n+i, i+n-j] = y[j+1]
    end
    S
end
disc_of(M, R) = (c = [KC[j] * M[j] for j in 1:7];
                 det(sylv([(i + 1) * c[i+2] for i in 0:5], [(6 - i) * c[i+1] for i in 0:5], R)))
function tailq(f, q, R)
    Q = Qmat(f)
    J2q = [zero(R) for _ in 1:7]
    for i in 1:5
        J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
    end
    det_lap(hcat(Q, J2q))
end

function field_of(P1, P2)
    Qx, X = polynomial_ring(QQ, "X")
    p1 = sum(coeff(P1, i) * X^exponent_vector(P1, i)[1] for i in 1:length(P1))
    if degree(p1) == 1
        a0 = -coeff(p1, 0) // coeff(p1, 1)
        p2 = sum(coeff(P2, i) * a0^exponent_vector(P2, i)[1] * X^exponent_vector(P2, i)[2] for i in 1:length(P2))
        if degree(p2) == 1
            return QQ, a0, -coeff(p2, 0) // coeff(p2, 1)
        end
        @assert is_irreducible(p2)
        L, b0 = number_field(p2, "b")
        return L, L(a0), b0
    end
    # absolute primitive element theta = b + s a
    Qt, th = polynomial_ring(QQ, "th")
    Qta, A = polynomial_ring(Qt, "A")
    P1A = sum(coeff(P1, i) * A^exponent_vector(P1, i)[1] for i in 1:length(P1))
    for s in 1:20
        P2A = sum(coeff(P2, i) * A^exponent_vector(P2, i)[1] * (th - s * A)^exponent_vector(P2, i)[2] for i in 1:length(P2))
        m = resultant(P1A, P2A)
        m = m * inv(leading_coefficient(m))
        (degree(m) == degree(p1) * degree(P2, 2) && is_irreducible(m)) || continue
        K, t0 = number_field(m, "th")
        KA, AA = polynomial_ring(K, "AA")
        g1 = sum(coeff(P1, i) * AA^exponent_vector(P1, i)[1] for i in 1:length(P1))
        g2 = sum(coeff(P2, i) * AA^exponent_vector(P2, i)[1] * (t0 - s * AA)^exponent_vector(P2, i)[2] for i in 1:length(P2))
        g = gcd(g1, g2)
        degree(g) == 1 || continue
        a0 = -coeff(g, 0) * inv(coeff(g, 1))
        @assert iszero(evaluate(g1, a0)) && iszero(evaluate(g2, a0))
        return K, a0, t0 - s * a0
    end
    error("no primitive element found")
end

fdeg(K) = K === QQ ? 1 : degree(K)

function shape_verdict(f, K)
    M = signedM(f)
    all(iszero, M) && return "rank below six"
    iszero(f[1] * f[5]) && return "f_1 f_5 = 0"
    Kc, c = polynomial_ring(K, "c")
    Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
    G = gcd(Phi, derivative(Phi))
    degree(G) == 0 && return "no repeated scale (gcd(Phi, Phi') = 1)"
    return string("REPEATED SCALE: gcd degree ", degree(G), " (needs a place test)")
end

function main()
    sets = JSON.parsefile(ARGS[1]); dir = ARGS[2]; names = ARGS[3:end]
    for S in sets
        (isempty(names) || S["name"] in names) || continue
        chart = JSON.parsefile(joinpath(dir, string("chart", S["chart"], "_", S["flag"], ".json")))
        P1 = parsepoly(S["ideal"][1]); P2 = parsepoly(S["ideal"][2])
        K, a0, b0 = field_of(P1, P2)
        h = [evterms(x, a0, b0, K) for x in chart["h"]]
        q = [evterms(x, a0, b0, K) for x in chart["q"]]
        A = [evterms(x, a0, b0, K) for x in chart["A"]]
        B = [evterms(x, a0, b0, K) for x in chart["B"]]
        print("[", S["name"], "] mode ", S["mode"], ", field degree ", fdeg(K), ": ")
        if S["mode"] == "flag" && any(!iszero, B)
            i0 = findfirst(!iszero, B); lam = -A[i0] * inv(B[i0])
            @assert all(iszero(A[i] + lam * B[i]) for i in 1:length(A))
            println("lam determined; ", shape_verdict([h[i] + lam * q[i] for i in 1:5], K))
        elseif any(!iszero, A)
            println("all B_i = 0, some A_i != 0: only q (lam = oo) satisfies the flag; q_5 = ", q[5],
                    iszero(q[5]) ? " => excluded (f_5 = 0)" : " => CHECK q")
        else
            Kl, lam = polynomial_ring(K, "lam")
            f = [h[i] + lam * q[i] for i in 1:5]
            D = disc_of(signedM(f), Kl); T = tailq(f, [Kl(x) for x in q], Kl)
            G = iszero(T) ? D : gcd(D, T)
            M = signedM(f)
            Gr = reduce(gcd, vcat([G], M)); G15 = gcd(G, f[1] * f[5])
            E = lcm(Gr, G15); R = G
            while degree(gcd(R, E)) > 0
                R = divexact(R, gcd(R, E))
            end
            println("pencil point; tail ", iszero(T) ? "identically zero" : string("degree ", degree(T)),
                    "; Disc degree ", degree(D), "; candidate gcd degree ", degree(G), "; rank-loss part ", degree(Gr),
                    ", f_1 f_5 part ", degree(G15), "; remaining ", degree(R), "; q_5 = ", q[5],
                    degree(R) <= 0 ? " => excluded" : " => NEEDS A PLACE TEST")
        end
        flush(stdout)
    end
end
main()
