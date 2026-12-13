# control: Antic number-field arithmetic with the actual non-monic fibre polynomial C(a0, D) versus rem in QQ[D]
using Nemo, Random
include(joinpath(@__DIR__, "src_own.jl"))
function read_C(path)
    io = open(path); cnt = parse(Int, strip(readline(io)))
    terms = Tuple{Int,Int,ZZRingElem,ZZRingElem}[]
    for _ in 1:cnt
        i, j, nu, de = split(readline(io))
        push!(terms, (parse(Int, i), parse(Int, j), ZZ(parse(BigInt, nu)), ZZ(parse(BigInt, de))))
    end
    close(io); terms
end
R, Dx = polynomial_ring(QQ, "D")
Ct = read_C(ARGS[1]); a0 = QQ(-2)
C0 = sum((QQ(nu, de) * a0^i) * Dx^j for (i, j, nu, de) in Ct)
println("lc C0 = ", leading_coefficient(C0), "  max bits num ", maximum(nbits(numerator(coeff(C0,i))) for i in 0:54))
K, g = number_field(C0, "D"; check = false, cached = false)
rng = MersenneTwister(1)
rp() = R([QQ(rand(rng, -10^30:10^30), rand(rng, 1:10^5)) for _ in 1:54])
for t in 1:5
    x = rp(); y = rp()
    e = K(x) * K(y)
    r = rem(x * y, C0)
    println("product test ", t, ": ", R([coeff(e, i) for i in 0:53]) == r)
end
x = rp(); e = K(x)^7; r = powermod(x, 7, C0); println("power test: ", R([coeff(e, i) for i in 0:53]) == r)
