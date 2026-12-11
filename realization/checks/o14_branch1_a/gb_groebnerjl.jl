# gb_groebnerjl.jl P: reduced Groebner basis of J = homog(W, D, E, R1) modulo the prime P with
# Groebner.jl (F4; not Singular), degrevlex Y > c > b > h; writes the leading exponent vectors to
# lmjl_P.txt and compares them with Singular's (lm_Q.txt for every Q given after P).
using AbstractAlgebra, Groebner
include(joinpath(@__DIR__, "bbcert.jl"))
p = parse(Int, ARGS[1])
K = GF(p)
R, (Y, c, b, h) = polynomial_ring(K, ["Y", "c", "b", "h"]; internal_ordering = :degrevlex)
P = Dict(split(l)[1] => join(split(l)[2:end], "") for l in eachline("b1_polys.txt") if !isempty(strip(l)) && split(l)[1] in ("W", "Ds", "Es"))
function homogpoly(d::Dict)
    deg = maximum(sum(k) for k in keys(d))
    C = MPolyBuildCtx(R)
    for (k, v) in d
        isone(denominator(v)) || error("non-integral coefficient")
        push_term!(C, K(numerator(v) % p), [k[1], k[2], k[3], deg - sum(k)])
    end
    finish(C)
end
F = [homogpoly(BB.parse_poly(P[n])) for n in ("W", "Ds", "Es")]
push!(F, homogpoly(BB.parse_poly(read("R1_Q.txt", String))))
println("degrees ", total_degree.(F)); flush(stdout)
t = time()
G = groebner(F; ordering = DegRevLex())
println("Groebner.jl: ", length(G), " elements, seconds ", round(time() - t, digits = 1))
L = sort([Tuple(first(exponent_vectors(leading_monomial(g)))) for g in G])
open("lmjl_$p.txt", "w") do io
    for e in L; println(io, join(e, " ")); end
end
for q in ARGS[2:end]
    Ls = sort([Tuple(parse.(Int, split(l))) for l in eachline("lm_$q.txt") if !isempty(strip(l))])
    println("leading monomials equal to Singular's modulo ", q, ": ", L == Ls, " (", length(Ls), ")")
end
