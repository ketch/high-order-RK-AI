# Combine exact values H(m X0 + b, X0) (from hline.jl, mode exact) into the factorization of H on the line
# k = m X + b:  H|line = prod_i L_i|line^{e_i} * G, with e = (82, 82, 50, 7, 7, 19, 3) for (k, X, delta, L11, L22,
# L25, L3).  G is interpolated exactly from 613 nodes and checked at all remaining nodes (>= 1642 in all; H|line has
# degree <= 1641 by the fixed-degree Sylvester structure). Then: degree of G, gcd with the forced factors,
# irreducibility of G over Q by degree patterns modulo primes.
# usage: julia hline_combine.jl m b file1 file2 ...
include(joinpath(@__DIR__, "setup.jl"))
qparse(s) = (p = split(replace(s, "//" => "/"), "/"); QQ(parse(BigInt, p[1]), length(p) > 1 ? parse(BigInt, p[2]) : 1))
m = qparse(ARGS[1]); b = qparse(ARGS[2])
names = ["k", "X", "delta", "L11", "L22", "L25", "L3"]
expo = Dict("k" => 82, "X" => 82, "delta" => 50, "L11" => 7, "L22" => 7, "L25" => 19, "L3" => 3)
k, X = kk, XX
Lpoly = Dict{String,typeof(k)}()
for ln in readlines("work/forced.txt")
    nm, d, ps = split(ln, " ", limit = 3)
    Lpoly[nm] = eval(Meta.parse(replace(ps, "k" => "kk", "X" => "XX")))
    totdeg_kX(Lpoly[nm]) == parse(Int, d) || error("parse $nm")
end
Rx, x = polynomial_ring(QQ, "x")
# restriction of a polynomial in (k, X) to the line, as a polynomial in x = X
function restrict(p)
    r = zero(Rx)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        r += cf * (m * x + b)^ex[1] * x^ex[2]
    end
    r
end
Lr = Dict(nm => restrict(Lpoly[nm]) for nm in names)
println("line k = ", m, " X + ", b)
for nm in names
    f = factor(Lr[nm])
    println("  ", rpad(nm, 6), " total degree ", totdeg_kX(Lpoly[nm]), ", degree on line ", degree(Lr[nm]),
            ", factor degrees on line ", sort([(degree(g), e) for (g, e) in f]))
end
for i in 1:7, j in i+1:7
    degree(gcd(Lr[names[i]], Lr[names[j]])) == 0 || println("  WARNING: common factor of ", names[i], " and ", names[j])
end
for nm in names
    degree(gcd(Lr[nm], derivative(Lr[nm]))) == 0 || println("  WARNING: ", nm, " not squarefree on the line")
end
Pi = prod(Lr[nm]^expo[nm] for nm in names)
println("degree of prod L_i^e_i on the line: ", degree(Pi))
# read values
xs = QQFieldElem[]; hs = QQFieldElem[]
for fn in ARGS[3:end], ln in readlines(fn)
    a, v = split(ln)
    push!(xs, QQ(parse(BigInt, a))); push!(hs, qparse(v))
end
println("nodes read: ", length(xs), " (distinct: ", length(unique(xs)), ")")
length(unique(xs)) >= 1642 || error("need at least 1642 distinct nodes")
gs = QQFieldElem[]
for (xi, hi) in zip(xs, hs)
    pv = evaluate(Pi, xi)
    iszero(pv) && error("node on a forced factor: $xi")
    push!(gs, hi // pv)
end
function newton_interp(xv, yv)
    n = length(xv); a = copy(yv)
    for j in 2:n, i in n:-1:j
        a[i] = (a[i] - a[i-1]) // (xv[i] - xv[i-j+1])
    end
    p = Rx(a[n])
    for i in n-1:-1:1
        p = p * (x - xv[i]) + a[i]
    end
    p
end
t0 = time()
G = newton_interp(xs[1:613], gs[1:613])
println("interpolated G from 613 nodes in ", round(time() - t0, digits = 1), " s; degree ", degree(G))
bad = count(i -> evaluate(G, xs[i]) != gs[i], 614:length(xs))
println("check at the other ", length(xs) - 613, " nodes: mismatches = ", bad)
bad == 0 || error("G does not interpolate: exponents or degree wrong")
println("=> H|line = prod L_i|line^e_i * G exactly over Q (agreement at ", length(xs), " nodes, both sides of degree <= 1641)")
for nm in names
    println("  gcd(G, ", nm, "|line) degree ", degree(gcd(G, Lr[nm])))
end
println("gcd(G, G') degree: ", degree(gcd(G, derivative(G))))
# integer primitive form
den = reduce(lcm, [denominator(coeff(G, i)) for i in 0:degree(G)])
Gz = map_coefficients(c -> numerator(c * den), G)   # in ZZ[x]? coefficients are QQ with denominator 1
Zx, z = polynomial_ring(ZZ, "z")
Gzz = Zx([ZZ(numerator(coeff(G, i) * den)) for i in 0:degree(G)])
Gzz = divexact(Gzz, content(Gzz))
println("primitive G: degree ", degree(Gzz), ", max coefficient digits ", maximum(ndigits(coeff(Gzz, i)) for i in 0:degree(Gzz)))
open("work/G_line_$(ARGS[1])_$(ARGS[2]).txt", "w") do io
    for i in 0:degree(Gzz)
        println(io, coeff(Gzz, i))
    end
end
# irreducibility by degree patterns
dG = degree(Gzz)
possible = Set(0:dG)
nprimes = 0
p = 1_000_003
while length(possible) > 2 && nprimes < 60
    global p = next_prime(p + 1)
    F = GF(p); Fx, y = polynomial_ring(F, "y")
    Gp = Fx([F(coeff(Gzz, i)) for i in 0:dG])
    degree(Gp) == dG || continue
    degree(gcd(Gp, derivative(Gp))) == 0 || continue
    fdeg = [degree(g) for (g, e) in factor(Gp) for _ in 1:e]
    sums = Set([0])
    for d in fdeg
        sums = union(sums, Set(s + d for s in sums))
    end
    global possible = intersect(possible, sums)
    global nprimes += 1
    println("  p = ", p, ": factor degrees ", sort(fdeg), "; remaining possible factor degrees ", length(possible))
end
println(possible == Set([0, dG]) ? "G IRREDUCIBLE over Q (degree-pattern certificate, $nprimes primes)" : "irreducibility NOT certified: $(sort(collect(possible)))")
