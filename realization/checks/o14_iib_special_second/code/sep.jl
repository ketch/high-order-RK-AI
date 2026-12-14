# Separation of the transverse and chart places from the other listed groups: their supports (roots k or y of
# the squarefree polynomial h modulo p) are coprime to the base polynomials of the Newton centres, charts,
# recurrence centres and arcs. Coprimality modulo p implies that the characteristic-zero lifts (which reduce to
# roots of h) differ from the roots of these base polynomials (which have unit leading coefficients mod p).
include("base.jl")
include("modalg.jl")
const centres = read_centres(ARGS[1])
Qk, kq = polynomial_ring(QQ, "k")
function readbase(path)
    a = parse.(BigInt, split(readline(path)))
    n = a[1]
    Qk([QQ(a[2+2i], a[3+2i]) for i in 0:n-1])
end
bases = Dict(
    "k" => kq, "k-1" => kq - 1, "k-2" => kq - 2, "2k-3" => 2kq - 3, "3k-5" => 3kq - 5, "6k-5" => 6kq - 5,
    "p35" => 6kq^2 - 7kq - 6, "p45" => 22kq^3 - 23kq^2 - 11kq - 13, "p46" => 18kq^2 - 17kq - 17,
    "v" => 40kq^4 - 254kq^3 + 627kq^2 - 700kq + 300, "z" => 4050kq^4 - 17583kq^3 + 27814kq^2 - 18325kq + 3850,
    "q" => 6kq^2 - 15kq + 10, "r" => 9kq^2 - 23kq + 15, "j" => 18kq^3 - 39kq^2 + 25kq - 3,
    "arc0" => 6kq^3 - 9kq^2 + kq + 1, "cn" => readbase(ARGS[2]), "ct" => readbase(ARGS[3]))
for tag in ("ed", "uc", "ns", "di", "ti", "dz", "tz")
    G = Alg(polyFromAsc(centres[tag][1]))
    bad = [nm for (nm, g) in bases if coprime_with(G, g) != true]
    println("$tag (k-support of degree $(degree(G.h))): coprime to all $(length(bases)) base polynomials: ", isempty(bad), isempty(bad) ? "" : "  failing: $bad")
end
# chart supports in y: xx (y = k, X = inf) must avoid k = 1; ki (X = y) must avoid X = 1; kx (X/k = y) avoid 3/2, 0
for (tag, polys) in (("xxf", ["k-1" => kq - 1, "k" => kq]), ("xxi", ["k-1" => kq - 1, "k" => kq]),
                     ("kif", ["y-1" => kq - 1, "y" => kq]), ("kxf", ["2y-3" => 2kq - 3, "y" => kq]), ("kxi", ["2y-3" => 2kq - 3, "y" => kq]))
    G = Alg(polyFromAsc(centres[tag][1]))
    println("$tag: ", join(["coprime to $nm: $(coprime_with(G, g))" for (nm, g) in polys], ", "))
end
# disjointness of the supports of the transverse groups among themselves (as k-supports; a common k would not by
# itself identify places, but disjoint supports make it immediate)
tags = ("ed", "uc", "ns", "di", "ti", "dz", "tz")
for i in 1:length(tags), j in i+1:length(tags)
    g = gcd(polyFromAsc(centres[tags[i]][1]), polyFromAsc(centres[tags[j]][1]))
    degree(g) > 0 && println("supports $(tags[i]) and $(tags[j]) share $(degree(g)) roots modulo p")
end
println("done")
