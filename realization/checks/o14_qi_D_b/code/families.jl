# Q18: the branch-2 test on the five rational one-parameter families of the one-end charts (exact over Q), with a
# degree-one place per irreducible factor of the scale discriminant.
#   julia families.jl spec1.json spec2.json ...
# Specs: the team's family specs (realization/checks/o14_a2_endcharts_b/specs): chart shape f*(a,b) ("fstar"),
# component equation linear in the fibre variable ("curve", "swap"). The shape on the family is
# f(a) = C1(a)^db f*(a, -C0(a)/C1(a)) with its polynomial content removed (the same construction as the team's
# exact_family.jl; this file is my own implementation).
#
# [P] Eliminant: Mt = M / gcd(M) (the gcd vanishes only where rank Q(f) < 6). Phi_s = sum_{j=lo..hi} K_j Mt_j c^(j-lo)
# with lo, hi the first and last nonzero Mt_j. Disc = Res_c(Phi_s, Phi_s') / (K_hi Mt_hi), the discriminant of the
# binary form of degree hi - lo; it vanishes wherever Phi_s has a repeated root in P^1, in particular at every
# branch-2 solution (repeated nonzero physical scale). Each irreducible factor P of Disc is tested at a degree-one
# place (simple root a0 of P mod p), at which the first and last coefficients of Phi_s that are nonzero modulo P
# (exactly) are units: then every characteristic-zero repeated root is a unit and reduces to a residue repeated root,
# and br2_test (br2.jl) tests all of those against the eight opposite prefixes.
using Nemo
include("br2.jl"); include("util.jl")

function family_shape(spec)
    fs = [QP(x) for x in spec["fstar"]]; C = QP(spec["curve"])
    sw = get(spec, "swap", false)
    R, a = polynomial_ring(QQ, "a")
    bi(P) = [sw ? (j, i, n, d) : (i, j, n, d) for (i, j, n, d) in P.t]
    Ct = bi(C)
    @assert maximum(t[2] for t in Ct) == 1
    C1 = sum((QQ(n, d) * a^i for (i, j, n, d) in Ct if j == 1); init=zero(R))
    C0 = sum((QQ(n, d) * a^i for (i, j, n, d) in Ct if j == 0); init=zero(R))
    db = maximum(maximum([t[2] for t in bi(x)]; init=0) for x in fs)
    f = [sum((QQ(n, d) * a^i * (-C0)^j * C1^(db - j) for (i, j, n, d) in bi(x)); init=zero(R)) for x in fs]
    cont = reduce(gcd, f)
    f = [divexact(x, cont) for x in f]
    # integral primitive
    den = lcm([denominator(coeff(x, i)) for x in f for i in 0:degree(x)])
    f = [x * den for x in f]
    num = gcd([numerator(coeff(x, i)) for x in f for i in 0:degree(x)])
    f = [x * QQ(1, num) for x in f]
    return f, cont, R
end

function QmatR(f)
    R = parent(f[1])
    Q = zero_matrix(R, 7, 6)
    for j in 1:5
        Q[j, 1] = f[j]; Q[j+1, 2] = f[j]; Q[j+2, 3] = f[j]
        Q[j+1, 4] = f[j] * QQ(1, j + 1); Q[j+2, 5] = f[j] * QQ(1, j + 1)
        Q[j+2, 6] = f[j] * QQ(1, (j + 1) * (j + 2))
    end
    Q
end
signedMR(f) = (Q = QmatR(f); [(-1)^(j - 1) * det(delrow(Q, j)) for j in 1:7])

redp(P, K) = (Kx = polynomial_ring(K, "x"; cached=false)[1];
              Kx([K(numerator(coeff(P, i))) * inv(K(denominator(coeff(P, i)))) for i in 0:degree(P)]))
evp(P, a0) = (K = parent(a0); s = zero(K); for i in degree(P):-1:0; s = s * a0 + K(numerator(coeff(P, i))) * inv(K(denominator(coeff(P, i)))); end; s)

const PRIMES = [p for p in 1000003:2:1003000 if is_prime(ZZ(p))]

# test one irreducible factor P of the eliminant at up to `tries` degree-one places
function place_test(P, f, Mt; tries=12, strong=false, label="")
    lo = findfirst(m -> !iszero(rem(m, P)), Mt); hi = findlast(m -> !iszero(rem(m, P)), Mt)
    lo === nothing && return (:rankloss_exact, nothing)
    notes = []
    for p in PRIMES
        length(notes) >= tries && break
        K = GF(p)
        any(iszero(K(denominator(coeff(P, i)))) for i in 0:degree(P)) && continue
        Pp = redp(P, K)
        degree(Pp) == degree(P) || continue
        dP = derivative(Pp)
        rts = [r for (L, r, e) in roots_closure(Pp) if L === K && !iszero(dP(r))]
        isempty(rts) && continue
        a0 = rts[1]
        fv = [evp(x, a0) for x in f]; Mv = [evp(x, a0) for x in Mt]
        res = br2_test(fv; lo=lo, hi=hi, M=Mv, strong=strong)
        push!(notes, (p, a0, res[1]))
        res[1] == :excluded && return (:excluded, (p, a0, lo, hi, res[2]))
        if res[1] == :passes
            return (:passes, (p, a0, lo, hi, res[2]))
        end
    end
    return (:undecided, notes)
end

function run_family(path; strong=false)
    spec = JSON.parsefile(path)
    name = spec["name"]
    f, cont, R = family_shape(spec)
    println("[$name] shape degree $(maximum(degree.(f))), removed content $(factor(cont))"); flush(stdout)
    M = signedMR(f)
    gM = reduce(gcd, M)
    Mt = [divexact(m, gM) for m in M]
    println("  gcd of the seven M_j (rank below six there): ", factor(gM))
    lo = findfirst(!iszero, Mt); hi = findlast(!iszero, Mt)
    Rc, c = polynomial_ring(R, "c")
    Phis = sum(KC[j] * Mt[j] * c^(j - lo) for j in lo:hi)
    t0 = time()
    S = resultant(Phis, derivative(Phis))
    D = divexact(S, KC[hi] * Mt[hi])
    println("  outer coefficients lo = $lo, hi = $hi; discriminant degree $(degree(D)) ($(round(time()-t0; digits=1)) s)")
    flush(stdout)
    iszero(D) && (println("  DISCRIMINANT IDENTICALLY ZERO"); return)
    nf = 0; nex = 0
    for (P, e) in factor(D)
        degree(P) == 0 && continue
        nf += 1
        st, info = place_test(P, f, Mt; strong=strong)
        st == :excluded && (nex += 1)
        lab = degree(P) <= 3 ? string(P) : "degree $(degree(P))"
        println("   factor $lab (multiplicity $e): $st $info"); flush(stdout)
    end
    println("RESULT [$name]: $nex of $nf irreducible factors excluded")
end

for path in ARGS
    run_family(path)
end
