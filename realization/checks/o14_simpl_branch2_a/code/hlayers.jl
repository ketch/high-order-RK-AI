# Interpolate H(k) mod p from the values of hvals.jl, check the degree bound 47400, and give its squarefree layers.
# Write the irreducible factors of the multiplicity-one layer to a file (one factor per line, coefficients ascending).
# Usage: julia hlayers.jl p out_factors.txt hv_files...
include("common.jl")

function main()
    p = parse(Int, ARGS[1]); out = ARGS[2]; files = ARGS[3:end]
    @assert !isfile(out)
    F = Native.GF(p); R, k = polynomial_ring(F, "k")
    xs = fpFieldElem[]; ys = fpFieldElem[]
    seen = Set{Int}(); nskip = 0
    for fn in files, line in eachline(fn)
        s = split(line)
        k0 = parse(Int, s[1])
        @assert !(k0 in seen); push!(seen, k0)
        if s[2] == "skip"
            nskip += 1; continue
        end
        push!(xs, F(k0)); push!(ys, F(parse(BigInt, s[2])))
    end
    println("values: $(length(xs)) good k0, $nskip skipped (leading x-coefficient of C zero), $(length(seen)) total")
    @assert length(seen) == p
    t0 = time()
    H = interpolate(R, xs, ys)
    println("interpolant through all $(length(xs)) points: degree $(degree(H)) ($(round(time()-t0,digits=1)) s)")
    @assert degree(H) <= 47400  # the proved bound; with more than 47401 points this certifies the values
    @assert length(xs) > 47401 + 1000
    # spot check
    for i in 1:997:length(xs)
        @assert evaluate(H, xs[i]) == ys[i]
    end
    fs = factor_squarefree(H)
    layers = Dict{Int,Any}()
    for (f, e) in fs
        layers[e] = haskey(layers, e) ? layers[e] * f : f
    end
    tot = 0
    for e in sort(collect(keys(layers)))
        println("  layer multiplicity $e: degree $(degree(layers[e]))")
        tot += e * degree(layers[e])
    end
    println("sum of multiplicity x degree = $tot (deg H = $(degree(H)))")
    @assert tot == degree(H)
    println("order of k = 0 in H: ", findfirst(i -> !iszero(coeff(H, i)), 0:degree(H)) - 1)
    H1 = layers[1]
    @assert gcd(H1, derivative(H1)) == 1
    fac = factor(H1)
    degs = sort([degree(f) for (f, e) in fac])
    println("multiplicity-one layer: degree $(degree(H1)), irreducible factors of degrees $degs")
    io = open(out, "w")
    for (f, e) in fac
        @assert e == 1
        println(io, join([string(lift(ZZ, coeff(f, i))) for i in 0:degree(f)], " "))
    end
    close(io)
    # save H itself for later use
    io = open(out * ".H", "w")
    println(io, join([string(lift(ZZ, coeff(H, i))) for i in 0:degree(H)], " "))
    close(io)
end

main()
