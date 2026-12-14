# Values H(k0) = Res_x(C(k0,x), Dbin(k0,x)) mod p at fixed x-degrees 29 and 480, for k0 = r mod NJ.
# Dbin(k,x) = Dbin(K_1 m_0(v(k,x)), ..., K_7 m_6(v(k,x))) with the RAW signed cofactors; bidegree <= (840, 480),
# so H has degree <= 29*840 + 480*48 = 47400 in k.
# Usage: julia hvals.jl chart.txt p r NJ out.txt
include("common.jl")

function main()
    chart = read_chart(ARGS[1]); p = parse(Int, ARGS[2]); r = parse(Int, ARGS[3]); NJ = parse(Int, ARGS[4])
    out = ARGS[5]
    @assert !isfile(out)
    kc = KernelConsts(p)
    Cm = dense_modp(chart["C"], p); @assert size(Cm) == (49, 30)
    Vm = [dense_modp(chart["v$l"], p) for l in 1:5]; @assert all(size(V) == (15, 9) for V in Vm)
    F = Native.GF(p); Rx, X = polynomial_ring(F, "x")
    NX = 481
    invs = [invmod(i, p) for i in 1:NX]
    Q = zeros(Int, 7, 6); W = zeros(Int, 6, 6); S = zeros(Int, 10, 10)
    m = zeros(Int, 7); a = zeros(Int, 7); v = zeros(Int, 5)
    vals = zeros(Int, NX); cx = zeros(Int, 30); vx = zeros(Int, 5, 9)
    io = open(out, "w")
    nskip = 0; ngood = 0
    t0 = time()
    for k0 in r:NJ:p-1
        # specialize C and v at k0
        for j in 1:30
            acc = 0
            for i in 49:-1:1
                acc = (acc * k0 + Cm[i, j]) % p
            end
            cx[j] = acc
        end
        if cx[30] == 0
            println(io, "$k0 skip lc"); nskip += 1; continue
        end
        for l in 1:5, j in 1:9
            acc = 0
            for i in 15:-1:1
                acc = (acc * k0 + Vm[l][i, j]) % p
            end
            vx[l, j] = acc
        end
        for x0 in 0:NX-1
            for l in 1:5
                acc = 0
                for j in 9:-1:1
                    acc = (acc * x0 + vx[l, j]) % p
                end
                v[l] = acc
            end
            minors_int!(m, v, kc, Q, W)
            for i in 1:7
                a[i] = mulm(kc.K[i], m[i], p)
            end
            vals[x0+1] = dbin_int(a, p, S)
        end
        # Newton divided differences on nodes 0..480 (differences are integers 1..480)
        dd = copy(vals)
        for lev in 1:NX-1
            for i in NX:-1:lev+1
                dd[i] = mulm(mod(dd[i] - dd[i-1], p), invs[lev], p)
            end
        end
        # convert the Newton form to monomial coefficients
        coef = hornerize(dd, p)
        Dx = Rx([F(c) for c in coef])
        Cpol = Rx([F(c) for c in cx])
        # check the interpolant reproduces three of the values
        for x0 in (0, 240, 480)
            @assert evaluate(Dx, F(x0)) == F(vals[x0+1])
        end
        if iszero(Dx)
            h = zero(F)
        else
            h = leading_coefficient(Cpol)^(480 - degree(Dx)) * resultant(Cpol, Dx)
        end
        println(io, "$k0 $(lift(ZZ, h))")
        ngood += 1
        if ngood % 500 == 0
            flush(io); println("k0 = $k0, good $ngood, skipped $nskip, $(round(time() - t0, digits=1)) s"); flush(stdout)
        end
    end
    close(io)
    println("done: good $ngood, skipped $nskip, $(round(time() - t0, digits=1)) s")
end

"Monomial coefficients of the Newton form with nodes 0, 1, 2, ... and divided differences dd."
function hornerize(dd::Vector{Int}, p::Int)
    n = length(dd)
    c = zeros(Int, n)
    c[1] = dd[n]
    d = 0
    for i in n-1:-1:1
        node = i - 1
        # c <- c * (x - node) + dd[i]
        c[d+2] = c[d+1]
        for t in d:-1:1
            c[t+1] = mod(c[t] - mulm(node, c[t+1], p), p)
        end
        c[1] = mod(-mulm(node, c[1], p), p)
        c[1] = mod(c[1] + dd[i], p)
        d += 1
    end
    return c
end

main()
