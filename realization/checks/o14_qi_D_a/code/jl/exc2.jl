# Branch 2 on the finite base sets of the exceptional charts 4-9 and the remaining point sets
# (realization/checks/o14_a2_endcharts_b/exact_sets.json: prime ideals (P1(a), P2(a,b)) from its exact
# decomposition; chart data data/chart*_F*.json: h, q, flag minors A_i + lam B_i).
# At a prime p where P1 has full degree and is squarefree and P2(a0, .) has full degree and is squarefree at every
# residue root a0, every residue point (a0, b0) is tested (all of them, over extension fields):
#   mode "flag": lam = -A_i/B_i on a nonzero residue B_i; shape h + lam q; branch-2 test;
#   mode "pencil": lam among the residue roots of gcd(tail(lam), Disc(lam)) (both of full degree) and lam = oo
#   (shape q, reported).
# usage: julia exc2.jl exact_sets.json chartdir name1 name2 ...
include("branch2.jl")
using JSON

const QAB, (a, b) = polynomial_ring(QQ, ["a", "b"])
parsepoly(s) = eval(Meta.parse(replace(s, "^" => "^")))
parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))
evterms(ts, a0, b0, K) = sum((K(numerator(parseq(t[3], t[4]))) * inv(K(denominator(parseq(t[3], t[4])))) * a0^t[1] * b0^t[2] for t in ts); init = zero(K))

function test_point(K, fb)
    st, cands = repeated_scales(K, fb)
    st == :candidates || return (st, [])
    res = []
    for (c0, g, fphys, K2) in cands
        all(iszero, g) && (push!(res, (:zero_partner, nothing)); continue)
        pt = prefix_test(K2, g, fphys)
        push!(res, (all(r[2] for r in pt) ? :excluded : :survives, [(r[1], r[2], r[3]) for r in pt]))
    end
    (all(r[1] == :excluded for r in res) ? :all_excluded : :not_excluded, res)
end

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

redpoly(P, F) = [(exponent_vector(P, i), F(numerator(coeff(P, i))) * inv(F(denominator(coeff(P, i))))) for i in 1:length(P)]
evred(rp, a0, b0) = sum((c * a0^e[1] * b0^e[2] for (e, c) in rp); init = zero(parent(a0)))

function run_set(S, chart, pstart)
    name = S["name"]; mode = S["mode"]
    P1 = parsepoly(S["ideal"][1]); P2 = parsepoly(S["ideal"][2])
    @assert degree(P1, 2) == 0
    println("[", name, "] mode ", mode, ", deg_a P1 = ", degree(P1, 1), ", deg_b P2 = ", degree(P2, 2))
    p = pstart; tries = 0
    while tries < 6
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p); Fx, X = polynomial_ring(F, "X")
        r1 = redpoly(P1, F); r2 = redpoly(P2, F)
        P1b = sum((c * X^e[1] for (e, c) in r1); init = zero(Fx))
        (degree(P1b) == degree(P1, 1) && degree(gcd(P1b, derivative(P1b))) == 0) || continue
        good = true; pts = []
        for (g1, _) in factor(P1b)
            K1, a0 = degree(g1) == 1 ? (F, -coeff(g1, 0) * inv(coeff(g1, 1))) : finite_field(g1, "a")
            K1x, Y = polynomial_ring(K1, "Y")
            P2b = sum((c * a0^e[1] * Y^e[2] for (e, c) in r2); init = zero(K1x))
            if !(degree(P2b) == degree(P2, 2) && degree(gcd(P2b, derivative(P2b))) == 0)
                good = false; break
            end
            for (g2, _) in factor(P2b)
                K2, b0 = degree(g2) == 1 ? (K1, -coeff(g2, 0) * inv(coeff(g2, 1))) : finite_field(g2, "b")
                push!(pts, (K2, K2(a0), b0))
            end
        end
        good || continue
        tries += 1
        allok = true
        for (K, a0, b0) in pts
            h = [evterms(x, a0, b0, K) for x in chart["h"]]
            q = [evterms(x, a0, b0, K) for x in chart["q"]]
            A = [evterms(x, a0, b0, K) for x in chart["A"]]
            B = [evterms(x, a0, b0, K) for x in chart["B"]]
            if mode == "flag"
                i0 = findfirst(!iszero, B)
                if i0 === nothing
                    println("   p = ", p, ": residue point with all B_i = 0: inconclusive"); allok = false; continue
                end
                lam = -A[i0] * inv(B[i0])
                f = [h[i] + lam * q[i] for i in 1:5]
                st, res = test_point(K, f)
                println("   p = ", p, ": point over degree ", absolute_degree(K), ": ", st,
                        isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [z[3] for z in r[2]]) for r in res]))
                st in (:all_excluded, :no_repeated_scale) || (allok = false)
            else
                Kl, L = polynomial_ring(K, "L")
                fl = [h[i] + L * q[i] for i in 1:5]
                D = disc_of(signedM(fl), Kl); T = tailq(fl, [Kl(x) for x in q], Kl)
                G = iszero(T) ? D : gcd(D, T)
                println("   p = ", p, ": pencil point over degree ", absolute_degree(K), ": flag A,B all zero ",
                        all(iszero, A) && all(iszero, B), ", tail degree ", iszero(T) ? "identically 0" : degree(T),
                        ", Disc degree ", degree(D), ", gcd degree ", degree(G), ", q_5 = ", q[5])
                for (g, e) in factor(G)
                    K3, l0 = degree(g) == 1 ? (K, -coeff(g, 0) * inv(coeff(g, 1))) : finite_field(g, "l")
                    f = [K3(h[i]) + l0 * K3(q[i]) for i in 1:5]
                    st, res = test_point(K3, f)
                    println("      lam root of degree ", degree(g), " mult ", e, ": f_1 f_5 = 0: ", iszero(f[1] * f[5]), "; ", st,
                            isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [z[3] for z in r[2]]) for r in res]))
                    (st in (:all_excluded, :no_repeated_scale)) || (allok = false)
                end
            end
        end
        println("   => ", allok ? "EXCLUDED at this prime (all residue points)" : "not settled at this prime")
        allok && return true
    end
    false
end

function main()
    sets = JSON.parsefile(ARGS[1]); dir = ARGS[2]
    names = ARGS[3:end]
    for S in sets
        (isempty(names) || S["name"] in names) || continue
        chart = JSON.parsefile(joinpath(dir, string("chart", S["chart"], "_", S["flag"], ".json")))
        ok = run_set(S, chart, 100000)
        println("   RESULT ", S["name"], ": ", ok ? "EXCLUDED" : "NOT SETTLED")
        flush(stdout)
    end
end
main()
