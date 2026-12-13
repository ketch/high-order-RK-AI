# Checker B, round 7, task 3: structure of the zero section (row 0) of the fitted characteristic array [M].
# usage: julia t3_fitted.jl p ARRAY.bin POINTS.txt [BOUNDARY.txt]
using Nemo
p = parse(Int, ARGS[1])
nr, nc = parse.(Int, split(readline(ARGS[2] * ".shape")))
raw = Vector{UInt32}(undef, nr * nc)
open(ARGS[2]) do io; read!(io, raw); end
F = GF(p); Rk, k = polynomial_ring(F, "k")
row(r) = Rk([F(Int(raw[r*nc+j])) for j in 1:nc])          # r = 0..nr-1
N = [row(r) for r in 0:nr-1]
degs = degree.(N)
e = maximum(degs)
println("p = ", p, ": array ", nr, " x ", nc, "; maximal base degree e = ", e, "; deg row 0 = ", degs[1],
        " => order at k = infinity of the zero section e - deg N_0 = ", e - degs[1])
g = reduce(gcd, N)
println("gcd of all ", nr, " rows: ", g)
println("gcd(row 0, row ", nr - 1, ") = ", gcd(N[1], N[end]))
pl = readlines(ARGS[3])
parse(Int, pl[1]) == p || error("prime mismatch")
topoly(v) = Rk([F(x) for x in v])
h = topoly(parse.(Int, split(pl[2])))
# remove a factor with a stated exact multiplicity
function remove!(Rem, f, m, name)
    q = Rem
    for i in 1:m
        qq, r = divrem(q, f)
        iszero(r) || (println("  ", rpad(name, 34), " FAILS: divisible only ", i - 1, " times (stated ", m, ")"); return Rem, false)
        q = qq
    end
    extra = degree(gcd(q, f))
    println("  ", rpad(name, 34), " degree ", degree(f), " x multiplicity ", m, " = ", degree(f) * m,
            extra == 0 ? "  exact (no further common factor)" : "  MULTIPLICITY HIGHER (gcd degree $extra remains)")
    return q, extra == 0
end
Z(v) = Rk([F(x) for x in v])     # ascending integer coefficients
Rem = N[1]
println("Dividing row 0 by the simple layer and the boundary supports:")
Rem, _ = remove!(Rem, h, 1, "simple layer h")
# rational boundary supports (README round 7): base polynomial in k, multiplicity in the zero section
supports = [("sextic (s = 0 group, 12 branches x 2)", [1, -6, -9, 66, 585, -918, 360], 4),
            ("10k^3-7k^2+7k-1 (3 x 2)", [-1, 7, -7, 10], 2),
            ("6k^3-9k^2-3k+1 (3 x 3)", [1, -3, -9, 6], 3),
            ("(2k-1)(3k^2-3k-1) (24 x 2)", [1, 1, -9, 6], 16),
            ("6k^2-7k-6 (inf, 3,5)", [-6, -7, 6], 1),
            ("22k^3-23k^2-11k-13 (inf, 4,5)", [-13, -11, -23, 22], 2),
            ("18k^2-17k-17 (inf, 4,6)", [-17, -17, 18], 8),
            ("3k-5 (inf 3,6: 8; X=0: 24)", [-5, 3], 32),
            ("2k-3 (X=0: 24; X=2: 8)", [-3, 2], 32)]
fixed = 0
for (nm, cs, m) in supports
    global Rem, fixed
    Rem, ok = remove!(Rem, Z(cs), m, nm)
    fixed += (length(cs) - 1) * m
end
println("  fixed boundary degree removed: ", fixed)
if length(ARGS) >= 4
    bl = readlines(ARGS[4])
    for (gname, idx) in (("zero0", 1), ("zero1", 2))
        i = findfirst(==("group " * gname), bl)
        hb = Z(parse.(Int, split(bl[i+1])[2:end]))
        global Rem
        Rem, _ = remove!(Rem, divexact(hb, leading_coefficient(hb)), 2, "residue support " * gname * " squared")
    end
end
println("remaining degree ", degree(Rem))
sq = factor_squarefree(Rem)
mults = Dict{Int,Int}()
for (f, m) in sq
    mults[m] = get(mults, m, 0) + degree(f)
end
println("squarefree decomposition of the remainder (multiplicity => total degree): ", sort(collect(mults)))
for (nm, cs) in (("k", [0, 1]), ("k-1", [-1, 1]), ("k-2", [-2, 1]), ("6k^2-15k+10", [10, -15, 6]))
    f = Z(cs); m = 0; q = Rem
    while iszero(rem(q, f)); q = divexact(q, f); m += 1; end
    println("  multiplicity of ", rpad(nm, 14), m)
end
rest = Rem
for (cs, m) in (([0, 1], 140), ([-1, 1], 104), ([-2, 1], 9), ([10, -15, 6], 42))
    global rest
    rest = divexact(rest, Z(cs)^m)
end
println("after removing k^140 (k-1)^104 (k-2)^9 (6k^2-15k+10)^42: degree ", degree(rest))
if degree(rest) > 0
    sq2 = factor_squarefree(rest)
    println("  its squarefree decomposition: ", sort([(m, degree(f)) for (f, m) in sq2]))
    for (f, m) in sq2
        println("  multiplicity ", m, ": squarefree part of degree ", degree(f), ", coprime to h: ", degree(gcd(f, h)) == 0)
    end
end
# totals
println("total: deg h ", degree(h), " + fixed ", fixed, " + double layer ", (degree(N[1]) - degree(h) - fixed - 337),
        " + 337 = ", degree(N[1]), "; plus ", e - degs[1], " at infinity = ", e)
