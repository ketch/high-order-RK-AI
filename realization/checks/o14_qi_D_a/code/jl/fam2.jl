# Branch 2 on the rational families of the ordinary charts (the parametrizations of the A2 check
# realization/checks/o14_a2_endcharts_b/specs: fstar(a,b) on a curve linear in one coordinate).
# Exact over QQ: shape f(x) on the family, homogeneous scale discriminant Disc(x) (Res_{5,5}(dPhi/dc, dPhi/dc0)),
# its factorization; each irreducible factor: exact rank-loss test (divides all seven M_j), else a place test.
# usage: julia fam2.jl spec.json pstart
include("branch2.jl")
using JSON

parseq(n, d) = QQ(parse(BigInt, n), parse(BigInt, d))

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
function disc_of(M, R)
    a = [KC[j] * M[j] for j in 1:7]
    det(sylv([(i + 1) * a[i+2] for i in 0:5], [(6 - i) * a[i+1] for i in 0:5], R))
end

function family_shape(spec)
    Qx, x = polynomial_ring(QQ, "x")
    fs = spec["fstar"]; cur = spec["curve"]; sw = get(spec, "swap", false)
    # terms (i, j) = powers of (a, b); after swap the fibre variable is a
    tr(t) = sw ? (t[2], t[1]) : (t[1], t[2])
    Cd = Dict{Int,typeof(x)}()
    for t in cur
        (i, j) = tr(t)                       # i: base power, j: fibre power
        Cd[j] = get(Cd, j, zero(Qx)) + parseq(t[3], t[4]) * x^i
    end
    @assert maximum(keys(Cd)) == 1
    C0 = get(Cd, 0, zero(Qx)); C1 = Cd[1]
    D = maximum(tr(t)[2] for p in fs for t in p)
    f = typeof(x)[]
    for p in fs
        s = zero(Qx)
        for t in p
            (i, j) = tr(t)
            s += parseq(t[3], t[4]) * x^i * (-C0)^j * C1^(D - j)
        end
        push!(f, s)
    end
    g = reduce(gcd, f)
    f = [divexact(y, g) for y in f]
    f, g, C0, C1, Qx
end

function main()
    spec = JSON.parsefile(ARGS[1]); pstart = parse(Int, ARGS[2])
    f, g, C0, C1, Qx = family_shape(spec)
    println("[", spec["name"], "] fibre = -C0/C1 with C0 = ", C0, ", C1 = ", C1, "; removed content ", factor(g))
    println("  shape degrees ", [degree(y) for y in f])
    M = signedM(f)
    cM = reduce(gcd, M)
    println("  common content of the seven M_j: ", iszero(cM) ? "M = 0" : factor(cM))
    D = disc_of(M, Qx)
    if iszero(D)
        println("  scale discriminant identically zero"); return
    end
    println("  scale discriminant degree ", degree(D))
    for (L, e) in factor(D)
        degree(L) == 0 && continue
        ranklost = all(iszero(rem(m, L)) for m in M)
        f1f5 = iszero(rem(f[1], L)) || iszero(rem(f[5], L))
        println("  factor ", degree(L) <= 4 ? string(L) : string("of degree ", degree(L)), " multiplicity ", e,
                ": rank loss (L | all M_j) = ", ranklost, ", L | f_1 f_5 = ", f1f5)
        ranklost && continue
        # place test
        Lz = L * denominator(L)
        p = pstart; done = false; tries = 0
        while !done && tries < 6
            p = Int(next_prime(ZZ(p) + 1))
            F = GF(p); Fx, xx = polynomial_ring(F, "x")
            Lb = sum(F(numerator(coeff(Lz, i))) * xx^i for i in 0:degree(Lz))
            degree(Lb) == degree(L) || continue
            any(iszero(F(denominator(coeff(y, i)))) for y in f for i in 0:degree(y)) && continue
            rts = [r for r in roots(Lb) if !iszero(evaluate(derivative(Lb), r))]
            isempty(rts) && continue
            tries += 1
            a0 = rts[1]
            fb = [sum(F(numerator(coeff(y, i))) * inv(F(denominator(coeff(y, i)))) * a0^i for i in 0:degree(y); init = zero(F)) for y in f]
            st, res = test_point(F, fb)
            println("     p = ", p, " x0 = ", a0, ": ", st, isempty(res) ? "" : string(" ", [(r[1], r[2] === nothing ? nothing : [z[3] for z in r[2]]) for r in res]))
            done = st in (:all_excluded, :no_repeated_scale)
        end
        println("     => ", done ? "EXCLUDED" : "NOT SETTLED")
    end
end
main()
