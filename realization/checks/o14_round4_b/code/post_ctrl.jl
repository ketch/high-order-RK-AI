# Post-processing of the same-end positive control (checker B).
# Usage: julia post_ctrl.jl p polysfile mainfile1,mainfile2 ctrlfile1 [ctrlfile2 ...]
using Nemo
include(joinpath(@__DIR__, "postlib.jl"))

p = parse(Int, ARGS[1]); polysfile = ARGS[2]; mainfiles = split(ARGS[3], ","); cfiles = ARGS[4:end]
Fp = Nemo.Native.GF(p)
R, X = polynomial_ring(Fp, "w")
good, _ = readnodes(mainfiles)
nodes = sort(collect(keys(good)))
xs = [Fp(w) for w in nodes]
Af, Bf = recon(R, X, xs, [Fp(good[w][1]) for w in nodes], "prod h(f)/f1")
Ag, Bg = recon(R, X, xs, [Fp(good[w][2]) for w in nodes], "prod h(g)/g1")
cg, cb = readnodes(cfiles)
cn = sort([w for w in keys(cg)])
println("control nodes: $(length(cn)) good, $(length(cb)) rejected")
cx = [Fp(w) for w in cn]
polys = Dict{String,typeof(X)}()
for l in eachline(polysfile)
    s = split(l)
    polys[s[1]] = R([Fp(parse(BigInt, c)) for c in s[2:end]])
end
P = typeof(X)[]
for k in 1:3
    vals = [Fp(cg[w][k]) * Bf(Fp(w))^2 * Bg(Fp(w))^69 for w in cn]
    n = 11636
    Pk = interpolate(R, cx[1:n], vals[1:n])
    ok = all(Pk(cx[i]) == vals[i] for i in (n + 1):length(cx))
    println("[M] ctrl z=$k: degree $(degree(Pk)) (bound 11635), agrees at $(length(cx) - n) extra nodes: $ok")
    ok || error("control interpolation failed")
    push!(P, Pk)
end
G = gcd(gcd(P[1], P[2]), P[3])
NQ = polys["NQ"]
println("[M] gcd of the three same-end control norms: degree $(degree(G)); equals NQ up to scalar: ",
        degree(G) == degree(NQ) && G * leading_coefficient(NQ) == NQ * leading_coefficient(G))
println("    factor pattern: ", factstr(G))
