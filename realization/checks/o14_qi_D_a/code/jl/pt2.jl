# Branch 2 at finite base points over a number field K = Q(theta) (specs in the format of
# realization/checks/o14_a2_endcharts_b2/specs: m = minimal polynomial of theta, a(theta), b(theta), h, q).
# mode "pencil": f = h + lam q with lam free (or restricted by the tail determinant if "tail" is set);
#   exact Disc(lam) over K, factor; each factor: rank loss / f_1 f_5 = 0 exactly, else place test.
# mode "point": shape from the flag minors (F2/F4) at the point; exact gcd(Phi, Phi') over K.
# usage: julia pt2.jl spec.json mode [flag] [tail]
include("branch2.jl")
using JSON

parseq(s) = (x = split(s, "/"); length(x) == 1 ? QQ(parse(BigInt, x[1])) : QQ(parse(BigInt, x[1]), parse(BigInt, x[2])))
plist(x) = x isa String ? [parseq(strip(s, ['\'', ' ', '[', ']'])) for s in split(strip(x, ['[', ']']), ",")] : [parseq(s) for s in x]
terms(x) = x isa String ? JSON.parse(replace(x, "'" => "\"")) : x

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

function sylv(a, b, R)
    m = length(a) - 1; n = length(b) - 1
    S = zero_matrix(R, m + n, m + n)
    for i in 1:n, j in 0:m
        S[i, i+m-j] = a[j+1]
    end
    for i in 1:m, j in 0:n
        S[n+i, i+n-j] = b[j+1]
    end
    S
end
disc_of(M, R) = (a = [KC[j] * M[j] for j in 1:7];
                 det(sylv([(i + 1) * a[i+2] for i in 0:5], [(6 - i) * a[i+1] for i in 0:5], R)))

evalterm(ts, a0, b0, K) = sum((parseq(t[3] * "/" * t[4]) * a0^t[1] * b0^t[2] for t in ts); init = zero(K))

function flag_minors(flag, f, h, q, K)
    if flag == "F2"
        col(v, sh) = [(i - sh >= 1 && i - sh <= 5) ? v[i-sh] : zero(parent(v[1])) for i in 1:6]
        Jf = [i >= 2 ? f[i-1] * inv(K(i)) : zero(parent(f[1])) for i in 1:6]
        A = hcat(col(h, 0), col(q, 0), col(h, 1), col(q, 1), Jf)
        return [det_lap(A[[r for r in 1:6 if r != d], :]) for d in 1:6]
    else
        tfp = [j * f[j] for j in 1:5]
        A = hcat(h, q, tfp)
        return [det_lap(A[[r1, r2, r3], :]) for r1 in 1:5 for r2 in r1+1:5 for r3 in r2+1:5]
    end
end

function tailq(f, q, R)     # det[Q(f), J^2 q] with columns as in Qmat (constant scalings)
    Q = Qmat(f)
    J2q = [zero(R) for _ in 1:7]
    for i in 1:5
        J2q[i+2] = q[i] * div(420, (i + 1) * (i + 2))
    end
    det_lap(hcat(Q, J2q))
end

# a place of K: prime p, simple root theta0 of m mod p; returns F, reduction map on K elements
function place_of(K, m, pstart)
    p = pstart
    while true
        p = Int(next_prime(ZZ(p) + 1))
        F = GF(p); Fx, X = polynomial_ring(F, "X")
        den = denominator(m)
        mb = sum(F(numerator(coeff(m, i) * den)) * X^i for i in 0:degree(m))
        degree(mb) == degree(m) || continue
        rts = [r for r in roots(mb) if !iszero(evaluate(derivative(mb), r))]
        isempty(rts) && continue
        th0 = rts[1]
        red(x) = (K === QQ ? (F(numerator(x)) * inv(F(denominator(x)))) :
                  (d = denominator(x); pz = numerator(x * d); iszero(F(d)) && error("bad prime");
                   sum(F(coeff(pz, i)) * th0^i for i in 0:degree(pz); init = zero(F)) * inv(F(d))))
        return p, F, red
    end
end

function main()
    spec = JSON.parsefile(ARGS[1]); mode = ARGS[2]
    flag = length(ARGS) >= 3 ? ARGS[3] : ""
    usetail = length(ARGS) >= 4 && ARGS[4] == "tail"
    Qx, X = polynomial_ring(QQ, "X")
    m = Qx(plist(spec["m"]))
    K, th = degree(m) == 1 ? (QQ, -coeff(m, 0) // coeff(m, 1)) : number_field(m, "th")
    polyK(cs) = sum(c * th^(i - 1) for (i, c) in enumerate(cs))
    a0 = polyK(plist(spec["a"])); b0 = polyK(plist(spec["b"]))
    h = [evalterm(terms(x), a0, b0, K) for x in terms(spec["h"])]
    q = [evalterm(terms(x), a0, b0, K) for x in terms(spec["q"])]
    println("[", spec["name"], "] base field degree ", degree(m), ", mode ", mode)
    if mode == "pencil"
        Kl, lam = polynomial_ring(K, "lam")
        f = [Kl(h[i]) + lam * q[i] for i in 1:5]
        if !isempty(flag)
            mins = flag_minors(flag, f, [Kl(x) for x in h], [Kl(x) for x in q], K)
            println("  flag minors identically zero in lam: ", all(iszero, mins), "; degrees ", [degree(x) for x in mins])
        end
        M = signedM(f)
        D = disc_of(M, Kl)
        println("  q_5 = ", q[5], " (lam = infinity gives the quartic q)")
        T = tailq(f, [Kl(x) for x in q], Kl)
        println("  tail determinant degree in lam: ", iszero(T) ? "identically zero" : degree(T))
        G = usetail ? gcd(D, T) : D
        println("  Disc degree ", degree(D), usetail ? string(", gcd with tail degree ", degree(G)) : "")
        if degree(G) <= 0
            println("  => no finite lam with a repeated scale", iszero(G) ? " (G IS ZERO!)" : ""); return
        end
        # exact degenerate part: rank loss or f_1 f_5 = 0
        Grank = reduce(gcd, vcat([G], M))
        G15 = gcd(G, f[1] * f[5])
        E = lcm(Grank, G15)
        Gr = G
        while degree(gcd(Gr, E)) > 0
            Gr = divexact(Gr, gcd(Gr, E))
        end
        println("  exact degenerate part: rank-loss gcd degree ", degree(Grank), ", f_1 f_5 gcd degree ", degree(G15),
                "; remaining part degree ", degree(Gr))
        degree(Gr) <= 0 && (println("  => EXCLUDED (every root is exactly degenerate)"); return)
        settled = false; pst = 100000
        for attempt in 1:6
            p, F, red = place_of(K, m, pst); pst = p
            Fl, L = polynomial_ring(F, "L")
            Pb = sum(red(coeff(Gr, i)) * L^i for i in 0:degree(Gr))
            degree(Pb) == degree(Gr) || continue
            allok = true
            for (P, e) in factor(Pb)
                if degree(P) == 1
                    KK = F; l0 = -coeff(P, 0) * inv(coeff(P, 1))
                else
                    KK, l0 = finite_field(P, "l")
                end
                fb = [KK(red(h[i])) + l0 * KK(red(q[i])) for i in 1:5]
                st, res = test_point(KK, fb)
                println("     p = ", p, ": residue root of degree ", degree(P), " mult ", e, ": ", st,
                        isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [z[3] for z in r[2]]) for r in res]))
                st in (:all_excluded, :no_repeated_scale) || (allok = false)
            end
            if allok
                settled = true; break
            end
        end
        println(settled ? "  => EXCLUDED at a degree-one place of the base field" : "  => NOT SETTLED")
    else
        mins_l = flag_minors(flag, [h[i] for i in 1:5], h, q, K)   # at lam = 0: A_i
        mins_1 = flag_minors(flag, [h[i] + q[i] for i in 1:5], h, q, K)
        A = mins_l; B = [mins_1[i] - mins_l[i] for i in 1:length(A)]
        i0 = findfirst(!iszero, B)
        if i0 === nothing
            println("  all B_i = 0; all A_i = 0: ", all(iszero, A), "; only the projective point q (lam = oo) can satisfy the flag; q_5 = ", q[5]); return
        end
        lam = -A[i0] * inv(B[i0])
        @assert all(iszero(A[i] + lam * B[i]) for i in 1:length(A))
        f = [h[i] + lam * q[i] for i in 1:5]
        println("  lam = ", lam, "; f_1 f_5 = ", f[1] * f[5])
        M = signedM(f)
        if all(iszero, M)
            println("  rank below six => excluded"); return
        end
        Kc, c = polynomial_ring(K, "c")
        Phi = sum(KC[j] * M[j] * c^(j - 1) for j in 1:7)
        G = gcd(Phi, derivative(Phi))
        println("  deg Phi = ", degree(Phi), ", Phi(0) = ", coeff(Phi, 0), ", gcd(Phi, Phi') degree ", degree(G),
                degree(G) > 0 ? string(" : ", G) : "")
        degree(G) == 0 && println("  => no repeated scale: excluded (exact)")
    end
end
main()
