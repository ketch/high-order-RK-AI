# Checker B (o14_bb_inputs_b), item 2: irreducibility over Q of the table curve C(a, D) (first form of the round-5
# source table), and its exact bidegree.  Then deg a = [Q(C):Q(a)] = deg_D C and deg D = deg_a C on the normalization.
#
# usage: julia irred_C.jl TABLE p nspec seed
# Certificate: (1) exact over Q: the gcd of the coefficients of C as a polynomial in D (elements of Q[a]) is 1, and
# likewise in the other variable, so C has no factor in one variable only; (2) for each direction, at nspec random
# values v0 in F_p at which the specialization keeps its full degree and is squarefree, the multiset of irreducible
# factor degrees is computed; if C = G H over Z, both factors keep their degree in the free variable under such a
# specialization, so deg G is a subset sum at every v0.  If the intersection of the subset-sum sets is {0, full},
# no factorization with both factors of positive degree in that variable exists.
using Nemo, Random

tablef = ARGS[1]; p = parse(Int, ARGS[2]); nspec = parse(Int, ARGS[3]); seed = parse(Int, ARGS[4])
S, (a, D) = polynomial_ring(QQ, ["a", "D"])
function read_C(path)
    io = open(path); cnt = parse(Int, strip(readline(io)))
    C = zero(S)
    for _ in 1:cnt
        i, j, nu, de = split(readline(io))
        C += QQ(parse(BigInt, nu), parse(BigInt, de)) * a^parse(Int, i) * D^parse(Int, j)
    end
    close(io); C
end
C = read_C(tablef)
da, dD = degree(C, 1), degree(C, 2)
println("exact bidegree (a, D) = ", (da, dD), "; terms ", length(C))
Ra, x = polynomial_ring(QQ, "x")
function coeffs_in(C, k)   # coefficients of C as polynomial in variable k, as univariate polys in the other variable
    other = 3 - k
    dk = degree(C, k)
    cs = [zero(Ra) for _ in 0:dk]
    for (c, e) in zip(coefficients(C), exponent_vectors(C))
        cs[e[k]+1] += c * x^e[other]
    end
    cs
end
for k in 1:2
    g = reduce(gcd, coeffs_in(C, k))
    println("gcd of the coefficients of C as a polynomial in ", k == 1 ? "a" : "D", ": ", g)
end
F = Nemo.Native.GF(p); Rp, y = polynomial_ring(F, "y")
tf(q) = F(numerator(q)) * inv(F(denominator(q)))
function spec(C, k, v)   # fix variable k = v, polynomial in the other variable over F_p
    other = 3 - k
    r = zero(Rp)
    for (c, e) in zip(coefficients(C), exponent_vectors(C))
        r += tf(c) * F(v)^e[k] * y^e[other]
    end
    r
end
function subset_sums(ds)
    s = Set([0])
    for d in ds
        s = union(s, Set(x + d for x in s))
    end
    s
end
rng = MersenneTwister(seed)
for k in 1:2
    full = k == 1 ? dD : da
    inter = Set(0:full); used = 0; pats = String[]
    while used < nspec
        v = rand(rng, 1:p-1)
        g = spec(C, k, v)
        (degree(g) == full && degree(gcd(g, derivative(g))) == 0) || continue
        ds = sort(vcat([fill(degree(f), e) for (f, e) in factor(g)]...))
        inter = intersect(inter, subset_sums(ds)); used += 1
        length(pats) < 6 && push!(pats, string(ds))
    end
    println("fix ", k == 1 ? "a" : "D", ": ", used, " full-degree squarefree specializations; first patterns ", join(pats, " "),
            "; intersection of subset sums ", sort(collect(inter)))
end
