# Derive the I-alpha source curve C(D,T), compare with ChatGPT's ia.json curve, and compute the (D,c) model.
# Usage: julia derive.jl C_iajson.txt outdir
include(joinpath(@__DIR__, "common.jl"))

println("K = ", Kpoly, "  K'(0)=", Kprime[1], " K(1)=", sum(Kpoly), " kappa=B(K,1)=", kappa)
println("K' coefficients: ", Kprime)
s, beta, n = ialpha_source()
println("s = ", s); println("beta = ", beta)
for j in 0:6; println("n_", j, " = ", n[j]); end
# cleared moments n_j D^2 T^2 for j=1..6: bidegree
for j in 1:6
    x = n[j] * fD^2 * fT^2
    @assert isone(denominator(x)) || is_constant(denominator(x))
    nu = numerator(x) * QQ(1) // leading_coefficient(denominator(x))
    println("n_", j, "*D^2T^2 bidegree (", degree(numerator(x), 1), ",", degree(numerator(x), 2), ")")
end
Rc, c, P, Q = scale_polys(s, beta, n)
Pc = clear_poly(P); Qc = clear_poly(Q)
println("deg_c P = ", length(Pc) - 1, ", deg_c Q = ", length(Qc) - 1)
for (nm, L) in (("P", Pc), ("Q", Qc))
    println(nm, " coefficient bidegrees: ", [(degree(x, 1), degree(x, 2)) for x in L])
end
# resultant in c over Z[D,T]
Sc, cc = polynomial_ring(QQR, :c)
Pz = sum(Pc[k+1] * cc^k for k in 0:length(Pc)-1)
Qz = sum(Qc[k+1] * cc^k for k in 0:length(Qc)-1)
t0 = time()
Rs = resultant(Pz, Qz)
println("Res_c(P,Q) bidegree (", degree(Rs, 1), ",", degree(Rs, 2), ")  time ", round(time() - t0, digits=1), " s")
fac = factor(Rs)
for (g, e) in fac
    println("  factor bidegree (", degree(g, 1), ",", degree(g, 2), ") mult ", e, (total_degree(g) <= 2 ? string("  ", g) : ""))
end
Cmine = [g for (g, e) in fac if degree(g, 1) == 36 && degree(g, 2) == 18]
@assert length(Cmine) == 1
Cm = Cmine[1]
# compare with ia.json curve (terms "i j coeff")
Cj = zero(QQR)
for line in eachline(ARGS[1])
    i, j, v = split(line)
    global Cj += QQ(parse(BigInt, v)) * Dv^parse(Int, i) * Tv^parse(Int, j)
end
ratio = Cj // Cm
println("ia.json curve / my factor = ", ratio)
@assert is_constant(numerator(FF(Cj) // FF(Cm))) && is_constant(denominator(FF(Cj) // FF(Cm)))
# irreducibility over Q of ia.json curve
fj = factor(Cj)
println("factorization of ia.json curve over Q: ", [(degree(g, 1), degree(g, 2), e) for (g, e) in fj], " unit ", unit(fj))

# ---------------- (D,c) model: Res_T(P,Q) ----------------
const QQ3, (D3, T3, c3) = polynomial_ring(QQ, [:D, :T, :c])
toQ3(x, k) = evaluate(x, [D3, T3]) * c3^k
P3 = sum(toQ3(Pc[k+1], k) for k in 0:length(Pc)-1)
Q3 = sum(toQ3(Qc[k+1], k) for k in 0:length(Qc)-1)
const QQ2, (D2, c2) = polynomial_ring(QQ, [:D, :c])
St, tt = polynomial_ring(QQ2, :T)
asT(F3) = begin
    res = zero(St)
    for (cf, ex) in zip(coefficients(F3), exponent_vectors(F3))
        res += cf * D2^ex[1] * c2^ex[3] * tt^ex[2]
    end
    res
end
t0 = time()
RT = resultant(asT(P3), asT(Q3))
println("Res_T(P,Q) bidegree (", degree(RT, 1), ",", degree(RT, 2), ")  time ", round(time() - t0, digits=1), " s")
fT = factor(RT)
for (g, e) in fT
    println("  factor (D,c) bidegree (", degree(g, 1), ",", degree(g, 2), ") mult ", e, (total_degree(g) <= 2 ? string("  ", g) : ""))
end
# write the (18,18) factor(s) and my C
outdir = ARGS[2]
open(joinpath(outdir, "C_checked.txt"), "w") do io
    for (cf, ex) in zip(coefficients(Cj), exponent_vectors(Cj))
        println(io, ex[1], " ", ex[2], " ", numerator(cf))
    end
end
k = 0
for (g, e) in fT
    if degree(g, 1) == 18 && degree(g, 2) == 18
        global k += 1
        open(joinpath(outdir, "Dc_model_$k.txt"), "w") do io
            for (cf, ex) in zip(coefficients(g), exponent_vectors(g))
                println(io, ex[1], " ", ex[2], " ", cf)
            end
        end
    end
end
println("wrote ", k, " (18,18) factor(s)")
# P, Q cleared coefficient lists for later use
open(joinpath(outdir, "PQ_mine.txt"), "w") do io
    for (nm, L) in (("P", Pc), ("Q", Qc)), (k, x) in enumerate(L), (cf, ex) in zip(coefficients(x), exponent_vectors(x))
        println(io, nm, " ", k - 1, " ", ex[1], " ", ex[2], " ", cf)
    end
end
println("done")
