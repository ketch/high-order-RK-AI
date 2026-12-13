# Probe: actual degrees of S(k0, u) in u and S(k, u0) in k at random points, modulo p, and their factor patterns.
include("sval.jl")
function main()
    name, f, C = load_spec(ARGS[1]); i = parse(Int, ARGS[2]); p = parse(Int, ARGS[3])
    K = GF(p)
    DU = 360; DK = Dict(1 => 609, 2 => 639, 3 => 654)[i]
    Kx, X = polynomial_ring(K, "X")
    FP = Native.GF(p); Fx, _ = polynomial_ring(FP, "x")
    tofp(x) = FP(lift(ZZ, x))
    for (mode, D) in (("u", DU), ("k", DK))
        fixed = K(rand(1000:10^9))
        xs = [K(j + 2) for j in 1:D+1]
        ys = elem_type(K)[]
        for x in xs
            k0, u0 = mode == "u" ? (fixed, x) : (x, fixed)
            fv = [evalQP(y, k0, u0) for y in f]
            push!(ys, Sval(fv, contM(i, k0), k0^2))
        end
        P = interpolate(Fx, [tofp(x) for x in xs], [tofp(y) for y in ys])
        fl = factor(P)
        println("$name: S at fixed $(mode == "u" ? "k" : "u"): degree in $mode = $(degree(P)) (formal $D); factors (deg, mult): ",
                sort([(degree(g), e) for (g, e) in fl]))
        flush(stdout)
    end
end
main()
