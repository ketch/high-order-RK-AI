# Exact factorization over Q of R_int (runs/chart<i>/Rint.txt): squarefree decomposition, then each part factored
# (FLINT). Writes runs/chart<i>/factors.txt: lines "multiplicity degree c0 c1 ... cd".
#   julia factorR.jl <i>
using Nemo
function main()
    i = parse(Int, ARGS[1])
    Zx, k = polynomial_ring(ZZ, "k")
    cs = [ZZ(parse(BigInt, l)) for l in readlines("runs/chart$i/Rint.txt")]
    R = Zx(cs)
    println("chart $i: degree $(degree(R)), max coefficient bits $(maximum(nbits(abs(c)) for c in cs))"); flush(stdout)
    t0 = time()
    fl = factor(R)
    println("chart $i: factored in $(round(time() - t0; digits=1)) s; unit/content ", unit(fl))
    tot = 0
    open("runs/chart$i/factors.txt", "w") do io
        for (g, e) in fl
            tot += e * degree(g)
            println(io, e, " ", degree(g), " ", join([string(coeff(g, j)) for j in 0:degree(g)], " "))
            println("  factor degree $(degree(g)), multiplicity $e", degree(g) <= 4 ? ": $g" : "")
        end
    end
    println("chart $i: total degree check $(tot) == $(degree(R))")
    # reconstruct exactly
    P = Zx(1)
    for (g, e) in fl
        P *= g^e
    end
    println("chart $i: unit times the product of the factors (with multiplicities) equals R: ", unit(fl) * P == R)
end
main()
