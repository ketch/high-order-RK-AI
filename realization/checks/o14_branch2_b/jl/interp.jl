# Combine the values H(k0) from hloop.jl, interpolate the polynomial of degree <= 47400 on the
# first 47401 good points (FLINT fast interpolation), and check it at every remaining good point.
# usage: julia interp.jl p outcoeffile valuefiles...
using Nemo
const p = parse(Int, ARGS[1])
const NH = 47400
xs = UInt[]; ys = UInt[]; skipped = Dict{String,Int}()
for fn in ARGS[3:end], l in eachline(fn)
    w = split(l)
    if w[2] == "skip"
        skipped[join(w[3:end], " ")] = get(skipped, join(w[3:end], " "), 0) + 1
    else
        push!(xs, parse(UInt, w[1])); push!(ys, parse(UInt, w[2]))
    end
end
println("good points: ", length(xs), "; skipped: ", skipped)
@assert length(unique(xs)) == length(xs)
@assert length(xs) >= NH + 1
F = Nemo.Native.GF(p); R, k = polynomial_ring(F, "k")
P = R()
n = NH + 1
ccall((:nmod_poly_interpolate_nmod_vec_fast, Nemo.libflint), Nothing,
      (Ref{fpPolyRingElem}, Ptr{UInt}, Ptr{UInt}, Int), P, xs[1:n], ys[1:n], n)
println("degree of interpolant: ", degree(P))
bad = 0
for i in n+1:length(xs)
    P(F(xs[i])) == F(ys[i]) || (global bad += 1)
end
println("checked at ", length(xs) - n, " further points, mismatches: ", bad)
@assert bad == 0
open(ARGS[2], "w") do io
    for i in 0:degree(P); println(io, Int(coeff(P, i).data)); end
end
