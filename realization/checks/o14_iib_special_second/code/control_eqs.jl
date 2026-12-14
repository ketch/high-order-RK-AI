# Positive controls for base.jl:
#  (1) row 1 of sec6 equals the README form D r_0 - 2 r_1 - beta n_1 (r_j = j T n_{j-1} + (s-2-j) n_j, r_0 = A.r);
#  (2) the identities modulo Delta stated in sec7 (n_j = X^{j-1} n_1, T = X, s = 2, beta = 0 on Delta = 0);
#  (3) comparison with the round-8 input file iib (data only): each of our polynomials is a constant multiple of
#      one polynomial in the file (reports which).
include("base.jl")

println("content of raw moments: ", NUcontent)
println("degrees of n_j in (k,X): ", [(degree(n, VK), degree(n, VX)) for n in NU])
println("E content gE = ", factor(CC.gE))
println("cofactor content gU = ", factor(CC.gU))
println("deg E in D,k,X: ", degree(CC.E, VD), " ", degree(CC.E, VK), " ", degree(CC.E, VX))
println("deg u in D,k,X: ", degree(CC.u, VD), " ", degree(CC.u, VK), " ", degree(CC.u, VX))
println("deg P6 in c, D: ", degree(P6raw, VC), " ", degree(P6raw, VD), "   deg P7 in c, D: ", degree(P7raw, VC), " ", degree(P7raw, VD))

# (1)
n0 = nu0()
r(j) = j == 0 ? sum(theta[i] * c^i * r(i) for i in 1:6) : j * T * (j == 1 ? n0 : NU[j-1]) + (s - 2 - j) * NU[j]
readme_row1 = D * r(0) - 2 * r(1) - b * NU[1]
println("(1) sec6 row1 - README row1 == 0: ", iszero(ROWS[1] - readme_row1))
for j in 2:6
    rj = j * D * r(j - 1) - (j + 1) * r(j) - b * NU[j]
    println("    row $j equal README form: ", iszero(ROWS[j] - rj))
end

# (2) substitute k = K(X) = (4X^3-9X^2+5X)/(6X^2-15X+10): clear denominators
den = 6X^2 - 15X + 10
numK = 4X^3 - 9X^2 + 5X
function onDelta(p)   # p(k,...) * den^deg_k with k -> numK/den
    dk = degree(p, VK)
    acc = zero(QR)
    for i in 0:dk
        acc += coeff(p, [VK], [i]) * numK^i * den^(dk - i)
    end
    acc
end
println("(2) n_j - X^{j-1} n_1 on Delta: ", [iszero(onDelta(NU[j] - X^(j - 1) * NU[1])) for j in 2:6])
println("    tn - X u on Delta: ", iszero(onDelta(CC.tn - X * CC.u)), "   sn - 2u: ", iszero(onDelta(CC.sn - 2 * CC.u)),
        "   bn: ", iszero(onDelta(CC.bn)))
println("    Delta irreducible: ", length(factor(Delta)) == 1)

# (3) iib file
function read_iib(path)
    L = [strip(l) for l in readlines(path) if !isempty(strip(l))]
    polys = Vector{Vector{Tuple{Int,Int,QQFieldElem}}}()
    i = 1
    while i <= length(L)
        parts = split(L[i])
        if length(parts) == 1
            n = parse(Int, parts[1]); terms = Tuple{Int,Int,QQFieldElem}[]
            for j in 1:n
                a, bb, nn, dd = split(L[i+j])
                push!(terms, (parse(Int, a), parse(Int, bb), QQ(parse(BigInt, nn), parse(BigInt, dd))))
            end
            push!(polys, terms); i += n + 1
        else
            break
        end
    end
    polys, L[i:end]
end
if length(ARGS) >= 1
    polys, rest = read_iib(ARGS[1])
    println("iib: ", length(polys), " polynomials; trailing lines: ", length(rest))
    # two conventions for the exponent pair: (k,X) or (X,k)
    mk(terms, swap) = sum((swap ? X^e1 * k^e2 : k^e1 * X^e2) * cf for (e1, e2, cf) in terms; init = zero(QR))
    ours = Dict{String,typeof(k)}()
    for j in 1:6
        ours["n$j"] = NU[j]
    end
    for i in 0:3
        ours["E$i"] = coeff(CC.E, [VD], [i])
    end
    for (nm, p) in (("t", CC.tn), ("s", CC.sn), ("b", CC.bn), ("u", CC.u))
        for i in 0:3
            q = coeff(p, [VD], [i])
            iszero(q) || (ours["$nm$i"] = q)
        end
    end
    ours["Delta"] = Delta
    for swap in (false, true)
        found = String[]
        for (idx, terms) in enumerate(polys)
            P = mk(terms, swap)
            iszero(P) && continue
            for (nm, q) in ours
                iszero(q) && continue
                if total_degree(q) == total_degree(P)
                    lt = leading_coefficient(P) // leading_coefficient(q)
                    if P == lt * q
                        push!(found, "F[$(idx-1)]=$(nm)*$(lt)")
                    end
                end
            end
        end
        println("swap=$swap matches: ", join(found, ", "))
    end
end
