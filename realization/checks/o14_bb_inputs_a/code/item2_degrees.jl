# Checker A, B-B inputs, item 2: degrees of the functions (a, D, c) on the normalization Sigma of the source curve
# C(a, D) = 0 (own code; Nemo). For the I-alpha table the first variable is D and the second T (export.py).
#
#  1. C irreducible over Q (FLINT factorization of the bivariate polynomial, exact) and its bidegree:
#     then deg(first variable) = deg_2 C and deg(second variable) = deg_1 C on Sigma.
#  2. deg c, c = U/V (the table's global scale formula): c generates Q(Sigma) over Q(a) if its characteristic
#     polynomial chi(X) in Q(a)[D]/C is squarefree; checked at specializations a = a0 modulo p (a squarefree
#     reduction implies a squarefree chi). Then deg c = [Q(a,c):Q(c)] = deg_a of the primitive integer form G(a,X) of
#     chi, found by rational reconstruction of the 54 coefficients of chi from values at many a0 modulo p, with
#     hold-out points [M].
# usage: julia --project=ENV item2_degrees.jl TABLE p NPOINTS NHOLD [factor]
using Nemo

tablef = ARGS[1]; p = parse(Int, ARGS[2]); N = parse(Int, ARGS[3]); NH = parse(Int, ARGS[4])
dofactor = length(ARGS) >= 5 && ARGS[5] == "factor"

function read_forms(path)
    L = readlines(path); pos = 1; forms = Vector{Vector{NTuple{4,BigInt}}}()
    for k in 1:11
        n = parse(Int, strip(L[pos])); pos += 1
        push!(forms, [Tuple(parse.(BigInt, split(L[pos+i]))) for i in 0:n-1]); pos += n
    end
    forms
end
forms = read_forms(tablef)
Cterms, Uterms, Vterms = forms[1], forms[2], forms[3]
d1 = Int(maximum(t[1] for t in Cterms)); d2 = Int(maximum(t[2] for t in Cterms))
println("C: bidegree (", d1, ", ", d2, ") in (first, second) variable; ", length(Cterms), " terms")

# exact content of C in the first variable (gcd of the coefficients of the powers of the second variable)
Qa, A = polynomial_ring(QQ, "a")
coefD = [zero(Qa) for _ in 0:d2]
for (i, j, nu, de) in Cterms
    coefD[j+1] += QQ(nu, de) * A^i
end
cont = reduce(gcd, coefD)
println("content of C in the first variable (gcd over Q[a]): ", cont)

if dofactor
    t0 = time()
    R2, (a2, D2) = polynomial_ring(QQ, ["a", "D"])
    C2 = sum(QQ(nu, de) * a2^i * D2^j for (i, j, nu, de) in Cterms)
    fac = factor(C2)
    println("[X] FLINT factorization of C over Q: ", [(total_degree(f), degrees(f), e) for (f, e) in fac],
            " unit ", unit(fac), "; ", round(time() - t0, digits = 1), " s")
end

F = GF(p)
Fx, x = polynomial_ring(F, "D")
evalform(terms, a0) = sum((F(nu) * inv(F(de)) * a0^i) * x^j for (i, j, nu, de) in terms)
function chi_at(a0)
    Cf = evalform(Cterms, a0)
    (degree(Cf) == d2 && degree(gcd(Cf, derivative(Cf))) == 0) || return nothing
    Rq, pr = residue_ring(Fx, Cf)
    Vv = pr(evalform(Vterms, a0))
    cv = try
        pr(evalform(Uterms, a0)) * inv(Vv)
    catch
        return nothing
    end
    M = zero_matrix(F, d2, d2)
    e = one(Rq)
    for k in 1:d2
        cl = lift(e * cv)
        for r in 1:d2
            M[k, r] = coeff(cl, r - 1)
        end
        e *= pr(x)
    end
    Fz, X = polynomial_ring(F, "X")
    ch = charpoly(Fz, M)
    return ch
end

# rational reconstruction of a univariate function from values: Euclid on (prod(a - a_i), interpolant)
Fa, aa = polynomial_ring(F, "a")
function ratrec(xs, ys)
    m = prod(aa - xi for xi in xs)
    P = interpolate(Fa, xs, ys)
    r0, r1 = m, P; t0, t1 = zero(Fa), one(Fa)
    n = length(xs)
    while degree(r1) >= div(n, 2)
        q, r = divrem(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - q * t1
    end
    iszero(t1) && error("ratrec failed")
    l = leading_coefficient(t1)
    return divexact(r1, l), divexact(t1, l)      # numerator, monic-normalized denominator
end

function collect_points(Ntot)
    xs = elem_type(F)[]; vals = Vector{Vector{elem_type(F)}}(); sqf = 0; tried = 0; a0i = 2
    while length(xs) < Ntot
        tried += 1
        a0 = F(a0i); a0i += 1
        ch = chi_at(a0)
        ch === nothing && continue
        degree(gcd(ch, derivative(ch))) == 0 && (sqf += 1)
        push!(xs, a0); push!(vals, [coeff(ch, k) for k in 0:d2])
    end
    return xs, vals, sqf, tried
end
xs, vals, sqf, tried = collect_points(N + NH)
println("specializations used: ", length(xs), " of ", tried, " tried; chi squarefree at ", sqf, " of them [M]")
fit = xs[1:N]; hold = N+1:N+NH
nums = []; dens = []
for k in 0:d2-1
    nk, dk = ratrec(fit, [v[k+1] for v in vals[1:N]])
    push!(nums, nk); push!(dens, dk)
end
L = reduce(lcm, dens)
G = [divexact(L * nums[k+1], dens[k+1]) for k in 0:d2-1]
push!(G, L)
g = reduce(gcd, G)
G = [divexact(v, g) for v in G]
degs = [degree(v) for v in G]
okhold = all(evaluate(G[k+1], xs[h]) == vals[h][k+1] * evaluate(G[end], xs[h]) for k in 0:d2, h in hold)
println("[M] primitive relation G(a, X) = sum_k G_k(a) X^k for c over Q(a): deg_X = ", d2, ", deg_a = ", maximum(degs),
        " (deg of leading coefficient G_", d2, " = ", degs[end], ", of G_0 = ", degs[1], "); hold-out points agree: ", okhold,
        "; max numerator+denominator degree in the fit ", maximum(degree(nums[k]) + degree(dens[k]) for k in 1:d2), " of ", N, " points")
