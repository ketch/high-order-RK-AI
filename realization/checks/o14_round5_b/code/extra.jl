# Divide the reconstructed numerator by F mod p; list the remaining factors, recognize small rational roots,
# and write the cofactor for roots.jl.
# usage: julia extra.jl p recon_num_file eliminantfile outfile
using Nemo
p = parse(Int, ARGS[1])
F = Nemo.Native.GF(p)
R, x = polynomial_ring(F, "D")
rd(fn) = [parse(BigInt, strip(l)) for l in eachline(fn) if !isempty(strip(l))]
a = sum(F(c) * x^(i - 1) for (i, c) in enumerate(rd(ARGS[2])))
Fm = sum(F(c) * x^(i - 1) for (i, c) in enumerate(rd(ARGS[3])))
q, r = divrem(a, Fm)
println("remainder zero: ", iszero(r), "; cofactor degree ", degree(q))
function ratrec(v::Int, p::Int)   # small a/b == v mod p
    r0, r1 = p, v; t0, t1 = 0, 1
    while r1 * r1 * 2 > p
        qq = div(r0, r1)
        r0, r1 = r1, r0 - qq * r1
        t0, t1 = t1, t0 - qq * t1
    end
    return (r1, t1)
end
small = Dict("D" => x, "D-1" => x - 1, "2D^2+3D+2" => 2x^2 + 3x + 2,
             "sextic 36D^6-60D^5-39D^4+20D^3+321D^2-470D+200" => 36x^6 - 60x^5 - 39x^4 + 20x^3 + 321x^2 - 470x + 200)
for (nm, h) in small
    v = 0; qq = q
    while iszero(rem(qq, h))
        qq = divexact(qq, h); v += 1
    end
    println("order of ", nm, " in the cofactor: ", v)
end
for (h, e) in factor(q)
    if degree(h) == 1
        root = lift(-coeff(h, 0) * inv(coeff(h, 1)))
        nn, dd = ratrec(Int(root), p)
        println("linear factor, multiplicity ", e, ": root ", root, " = ", nn, "/", dd, " (small-rational guess)")
    else
        println("factor of degree ", degree(h), ", multiplicity ", e, ": ", h)
    end
end
open(ARGS[4], "w") do io
    for i in 0:degree(q)
        println(io, lift(coeff(q, i)))
    end
end
