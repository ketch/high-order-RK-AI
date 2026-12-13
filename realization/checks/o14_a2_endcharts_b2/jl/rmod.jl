# DELTA * R(k), R = Res_u^(7,DU)(C, S), modulo primes (sval.jl), by D+1 values (D the proven degree bound) and interpolation;
# 20 further values are compared as a consistency check. Writes runs/chart<i>/R_p<p>.txt (coefficients 0..D).
#   julia rmod.jl specs/chart<i>.json <i> <factor:0|1> p1 p2 ...
include("sval.jl")
const DEGS = Dict(1 => (609, 360), 2 => (639, 360), 3 => (654, 360))   # formal (k,u) degrees of S (bound.py)

function rmod(i, f, C, p; dofactor=false)
    K = GF(p)
    Ku, _ = polynomial_ring(K, "u")
    DK, DU = DEGS[i]
    D = 11 * DU + 7 * DK
    xs = elem_type(K)[]; ys = elem_type(K)[]
    k0i = 2
    t0 = time()
    while length(xs) < D + 21
        k0 = K(k0i); k0i += 1
        v = Rval(i, f, C, k0, DU, Ku)
        v === nothing && continue
        push!(xs, k0); push!(ys, v)
    end
    # integer scaling: R_int = DELTA * R, DELTA = (c^33 / 3600^6)^7, c = 60^2 * 420 (NOTES.md Section 3)
    DELTA = (ZZ(1512000)^33 ÷ ZZ(3600)^6)^7
    @assert DELTA * ZZ(3600)^42 == ZZ(1512000)^231
    dl = K(DELTA)
    ys = [y * dl for y in ys]
    FP = Native.GF(p); Fx, _ = polynomial_ring(FP, "x")
    tofp(x) = FP(lift(ZZ, x))
    P = interpolate(Fx, [tofp(x) for x in xs[1:D+1]], [tofp(y) for y in ys[1:D+1]])
    ok = all(evaluate(P, tofp(xs[j])) == tofp(ys[j]) for j in D+2:length(xs))
    println("chart$i p=$p: degree $(degree(P)) (bound $D), extra points consistent: $ok, $(round(time() - t0; digits=1)) s")
    @assert ok
    mkpath("runs/chart$i")
    open("runs/chart$i/R_p$p.txt", "w") do io
        println(io, join([string(lift(ZZ, coeff(P, j))) for j in 0:D], " "))
    end
    if dofactor
        fl = factor(P)
        println("  factors mod p (degree, multiplicity): ", sort([(degree(g), e) for (g, e) in fl]))
    end
    flush(stdout)
end

function main()
    name, f, C = load_spec(ARGS[1]); i = parse(Int, ARGS[2]); dof = ARGS[3] == "1"
    for (n, ps) in enumerate(ARGS[4:end])
        rmod(i, f, C, parse(Int, ps); dofactor=(dof && n == 1))
    end
end
main()
