# Exact data for step (1) of the completeness argument (poles of k and X): factor over Q the leading coefficient
# of C in X (finite k over X = infinity), in k (finite X over k = infinity) and the top homogeneous form (k and X
# both infinite, slope y = X/k), and compare the large factors with the chart supports modulo p (centres.json).
using Nemo
include("base.jl")
include("modalg.jl")
include("loadC.jl")
Cm = Cmat(readC(ARGS[1]), :Xmajor)
const centres = read_centres(ARGS[2])
Qy, y = polynomial_ring(QQ, "y")
lcX = Qy([QQ(Cm[i+1, 325]) for i in 0:420])            # coefficient of X^324, polynomial in k
lck = Qy([QQ(Cm[421, j+1]) for j in 0:324])            # coefficient of k^420, polynomial in X
dmax = maximum(i + j for i in 0:420, j in 0:324 if !iszero(Cm[i+1, j+1]))
top = Qy([(0 <= dmax - j <= 420 && j <= 324) ? QQ(Cm[dmax-j+1, j+1]) : QQ(0) for j in 0:min(324, dmax)])   # in y = X/k
function show_factors(nm, f)
    fs = factor(f)
    println("$nm: degree $(degree(f)); factors (degree^multiplicity): ",
            join(sort(["$(degree(g))^$e" for (g, e) in fs]), " "))
    fs
end
function cmp_support(nm, fs, tag)
    hp = polyFromAsc(centres[tag][1])
    for (g, e) in fs
        degree(g) == degree(hp) || continue
        gp = Fy([qq2Fp(coeff(g, i)) for i in 0:degree(g)])
        same = iszero(gp * leading_coefficient(hp) - hp * leading_coefficient(gp))
        println("   factor of degree $(degree(g)) (multiplicity $e) reduces modulo p to the $tag support: $same")
    end
end
println("total degree of C: $dmax")
fX = show_factors("lc_X(C)(k)", lcX); cmp_support("lcX", fX, "xxf"); cmp_support("lcX", fX, "xxi")
for (g, e) in fX
    degree(g) <= 2 && println("   small factor: $g ^ $e")
end
fk = show_factors("lc_k(C)(X)", lck); cmp_support("lck", fk, "kif")
for (g, e) in fk
    degree(g) <= 2 && println("   small factor: $g ^ $e")
end
ft = show_factors("top form H(y), y = X/k", top); cmp_support("top", ft, "kxf"); cmp_support("top", ft, "kxi")
for (g, e) in ft
    degree(g) <= 2 && println("   small factor: $g ^ $e")
end
