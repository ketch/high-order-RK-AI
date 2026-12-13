# Task 2: the round-7 base supports avoid k = 0, 1, 2, the roots of q = 6k^2 - 15k + 10 (and k = infinity).
# Modular supports (13,829 layer; scale-zero groups zero0, zero1 with parameter k) at p = 1,000,003 from our
# round-7 check data; exact supports over Q.
using Nemo
p = 1000003
F = GF(p); Fk, k = polynomial_ring(F, "k")
q = 6k^2 - 15k + 10
function chk(name, h)
    vals = [evaluate(h, F(a)) for a in 0:2]
    g = gcd(h, q)
    println(rpad(name, 28), " degree ", degree(h), "  h(0),h(1),h(2) nonzero: ", all(!iszero, vals), "  gcd with q: ", degree(g))
end
dir = ARGS[1]
L = readlines(joinpath(dir, "points-1000003.txt"))
parse(Int, L[1]) == p || error("prime")
chk("13,829 layer (h)", Fk([F(parse(Int, x)) for x in split(L[2])]))
B = readlines(joinpath(dir, "boundary.txt"))
for (i, l) in enumerate(B)
    if startswith(l, "group zero0") || startswith(l, "group zero1")
        hl = B[i+1]; startswith(hl, "h ") || error("format")
        chk(strip(l), Fk([F(parse(Int, x)) for x in split(hl)[2:end]]))
    end
end
Qk, x = polynomial_ring(QQ, "x"); qq = 6x^2 - 15x + 10
for (nm, f) in [("sextic (zero2)", 360x^6 - 918x^5 + 585x^4 + 66x^3 - 9x^2 - 6x + 1), ("cubic s=7", 10x^3 - 7x^2 + 7x - 1),
                ("cubic s=9", 6x^3 - 9x^2 - 3x + 1), ("third (2k-1)(3k^2-3k-1)", (2x - 1) * (3x^2 - 3x - 1)),
                ("inf 3,5", 6x^2 - 7x - 6), ("inf 4,5", 22x^3 - 23x^2 - 11x - 13), ("inf 4,6", 18x^2 - 17x - 17),
                ("inf 3,6 / X=0 (k=5/3)", 3x - 5), ("X=0 and X=2 (k=3/2)", 2x - 3)]
    println(rpad(nm, 28), " [Q] f(0),f(1),f(2) nonzero: ", all(!iszero, [evaluate(f, QQ(a)) for a in 0:2]), "  gcd with q: ", degree(gcd(f, qq)))
end
