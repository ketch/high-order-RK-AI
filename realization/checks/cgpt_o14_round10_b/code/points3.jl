# Check B, round 10: F_p points (p = 1,000,003) of the round-7 scale-zero groups (ChatGPT's round-7 boundary.json,
# data only) and of the two cubics with X = 1 - k, s = 7, 9 (round 7 README), for modbranch.jl.
using Nemo
const p = 1000003
F = Nemo.Native.GF(p); Fk, kz = polynomial_ring(F, "k")
d = Dict{Tuple{String,String},Any}()
for l in eachline(ARGS[1])
    s = split(l); d[(s[1], s[2])] = Fk(elem_type(F)[F(parse(Int, x)) for x in s[3:end]])
end
out = open(ARGS[2], "w"); nper = parse(Int, ARGS[3])
lift(r) = Nemo.lift(ZZ, r)
for g in ["zero0", "zero1", "zero2", "third"]
    h = d[(g, "h")]
    for r in sort([lift(x) for x in roots(h)])[1:min(end, nper)]
        k0 = haskey(d, (g, "k")) ? evaluate(d[(g, "k")], F(r)) : F(r)
        println(out, "$(g)_$r $(lift(k0)) $(lift(evaluate(d[(g, "x")], F(r)))) 120")
    end
end
for (tag, poly) in [("s7", 10 * kz^3 - 7 * kz^2 + 7 * kz - 1), ("s9", 6 * kz^3 - 9 * kz^2 - 3 * kz + 1)]
    for r in roots(poly); println(out, "$(tag)_$(lift(r)) $(lift(r)) $(lift(1 - r)) 120"); end
end
close(out)
