# Exact resultants Res_X(C, E3) and Res_X(C, n6) over Z[k] (completeness argument, steps 2: the E3 and n6 columns).
# Factor out the known bases with their multiplicities and compare the remaining squarefree part with the
# transverse supports modulo p.
include("base.jl")
include("modalg.jl")
include("loadC.jl")
include("nfext.jl")
Cm = Cmat(readC(ARGS[1]), :Xmajor)
const centres = read_centres(ARGS[2])
Zk, kz = polynomial_ring(ZZ, "k")
ZkX, Xz = polynomial_ring(Zk, "X")
Cz = sum(Zk([Cm[i+1, j+1] for i in 0:420]) * Xz^j for j in 0:324)
function toZkX(p)       # p in QR, polynomial in k, X only; cleared of denominators
    den = reduce(lcm, [denominator(cf) for cf in coefficients(p)])
    acc = zero(ZkX)
    for (cf, ex) in zip(coefficients(p), exponent_vectors(p))
        @assert all(ex[3:7] .== 0)
        acc += Zk(numerator(cf * den)) * kz^ex[1] * Xz^ex[2]
    end
    acc
end
for (nm, f, bases) in (("E3", E3, [("k", kz), ("k-1", kz - 1), ("6k-5", 6kz - 5), ("2k-3", 2kz - 3), ("9k^2-23k+15", 9kz^2 - 23kz + 15),
                                    ("q", 6kz^2 - 15kz + 10), ("j", 18kz^3 - 39kz^2 + 25kz - 3)]),
                       ("n6", N6, [("k", kz), ("k-1", kz - 1), ("k-2", kz - 2), ("6k-5", 6kz - 5), ("2k-3", 2kz - 3), ("3k-5", 3kz - 5),
                                   ("9k^2-23k+15", 9kz^2 - 23kz + 15), ("p35", 6kz^2 - 7kz - 6), ("p45", 22kz^3 - 23kz^2 - 11kz - 13),
                                   ("v", 40kz^4 - 254kz^3 + 627kz^2 - 700kz + 300), ("z", 4050kz^4 - 17583kz^3 + 27814kz^2 - 18325kz + 3850)]))
    t0 = time()
    R = resultant(Cz, toZkX(f))
    println("$nm: Res_X(C, $nm) degree $(degree(R)) ($(round(time()-t0, digits=1)) s)"); flush(stdout)
    rest = R
    for (bn, b) in bases
        e = 0
        while true
            q, r = divrem(rest, b)
            iszero(r) || break
            rest = q; e += 1
        end
        println("   multiplicity of $bn: $e")
    end
    # remaining part: squarefree decomposition degrees
    g = gcd(rest, derivative(rest))
    println("   remaining degree $(degree(rest)); gcd with derivative of degree $(degree(g))")
    sq = divexact(rest, g)
    flush(stdout)
    # compare with transverse supports modulo p
    Rp = Fy([Fp(mod(BigInt(coeff(rest, i)), PR)) for i in 0:degree(rest)])
    for tag in (nm == "E3" ? ("ed", "di") : ("ns",))
        hp = polyFromAsc(centres[tag][1])
        q, r = divrem(Rp, hp)
        println("   $tag support (degree $(degree(hp))) divides the remaining part modulo p: $(iszero(r))")
        Rp = iszero(r) ? q : Rp
    end
    println("   after removing them modulo p: degree $(degree(Rp))")
    if nm == "n6"
        a = parse.(BigInt, split(readline(ARGS[3]))); nn = a[1]
        cnq = QQx([QQ(a[2+2i], a[3+2i]) for i in 0:nn-1])
        cnz = Zk([numerator(c * reduce(lcm, [denominator(coeff(cnq, i)) for i in 0:degree(cnq)])) for c in [coeff(cnq, i) for i in 0:degree(cnq)]])
        e = 0; rr = rest
        while true
            q, r = divrem(rr, cnz); iszero(r) || break; rr = q; e += 1
        end
        g2 = gcd(rr, derivative(rr))
        println("   multiplicity of the cn base (degree $(degree(cnz))): $e; cofactor degree $(degree(rr)), squarefree: $(degree(g2) == 0)")
    end
    flush(stdout)
end
