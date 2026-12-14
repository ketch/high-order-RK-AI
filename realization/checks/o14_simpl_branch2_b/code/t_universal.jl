# Claim 1 bookkeeping: cofactor orders in w1, w5; degree of D; divisibility by w1^10 w5^5; degree 45.
include("common.jl")
C, v, nz = load_regular(ARGS[1])
println("C bidegree (k,x): ", degree(C, 1), " ", degree(C, 2), "  terms ", length(C))
for i in 1:5
    println("v$i bidegree: ", degree(v[i], 1), " ", degree(v[i], 2))
end
println("K end polynomial check: ", check_K())
m = cofactors(W)
ordw(p, i) = minimum(e[i] for e in exponent_vectors(p))
println("cofactor total degrees: ", [total_degree(x) for x in m])
println("w1-orders of m_0..m_6: ", [ordw(x, 1) for x in m])
println("w5-orders of m_0..m_6: ", [ordw(x, 5) for x in m])
println("number of terms of m_j: ", [length(x) for x in m])
RA, a, dsc = sextic_disc()
println("sextic disc: terms ", length(dsc), " total degree ", total_degree(dsc))
# weights check: every monomial has sum e = 10, sum i e_i = 30
ok = all(sum(e) == 10 && sum((i - 1) * e[i] for i in 1:7) == 30 for e in exponent_vectors(dsc))
println("disc monomials: sum e = 10 and sum i e_i = 30: ", ok)
t0 = time()
coeffs7 = [KVEC[j] * m[j] for j in 1:7]
D = evaluate(dsc, coeffs7)
println("D: terms ", length(D), " total degree ", total_degree(D), " homogeneous ",
        all(sum(e) == 60 for e in exponent_vectors(D)), "  time ", round(time() - t0, digits=1))
println("ord_w1 D = ", ordw(D, 1), "  ord_w5 D = ", ordw(D, 5))
Dstar = divexact(D, W[1]^10 * W[5]^5)
println("D_*: terms ", length(Dstar), " homogeneous degree 45: ", all(sum(e) == 45 for e in exponent_vectors(Dstar)))
open("Dstar.txt", "w") do io
    println(io, Dstar)
end
