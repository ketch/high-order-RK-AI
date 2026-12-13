# Check B, round 10: choose F_p-rational sample points (p = 1,000,003) of the listed families, for modbranch.jl.
# Sources: ChatGPT's support polynomials and residues (centres.json, main.json; data only) for the families
# whose support we did not recompute, and explicit bases for the charts. Our modbranch.jl then checks
# independently that each point lies on our curve and computes all local data itself.
# usage: points.jl CENTRES.txt cn.dat ct.dat NPER OUT
using Nemo
const p = 1000003
F = Nemo.Native.GF(p)
Fk, kz = polynomial_ring(F, "k")
data = Dict{String,Vector{Any}}()
for l in eachline(ARGS[1])
    s = split(l)
    v = get!(data, s[1], Any[])
    push!(v, Fk(elem_type(F)[F(parse(Int, x)) for x in s[3:end]]))
end
nper = parse(Int, ARGS[4])
out = open(ARGS[5], "w")
S = 120
rootsF(f) = sort([lift(r) for r in roots(f)])[1:min(end, nper)]
lift(r) = Nemo.lift(ZZ, r)
for key in ["ed", "uc", "ns", "di", "ti", "dz", "tz", "main"]
    v = data[key]; h = v[1]
    X = key == "main" ? v[2] : v[3]
    for r in rootsF(h)
        println(out, "$(key)_$r $r $(lift(evaluate(X, F(r)))) $S")
    end
end
# chart families: one tree per base point; print the y residues that ChatGPT lists
for (key, kspec, xspec) in [("af", "$(lift(F(5) * inv(F(6))))", "0"), ("onef", "1", "0"), ("bXf", "$(lift(F(3) * inv(F(2))))", "2")]
    ys = [lift(r) for r in roots(data[key][1])]
    println(out, "$(key) $kspec $xspec $S")
    println("$key: ChatGPT y residues in F_p: ", ys)
end
for ks in [lift(r) for r in roots(9 * kz^2 - 23 * kz + 15)]
    println(out, "rf_$ks $ks $(lift(F(5) - 3 * F(ks))) $S")
end
println("r0f y: ", [lift(r) for r in roots(data["r0f"][1])], "  r1f y: ", [lift(r) for r in roots(data["r1f"][1])])
for key in ["xxf", "xxi"]
    for r in rootsF(data[key][1]); println(out, "$(key)_$r $r inf $S"); end
end
for r in rootsF(data["kif"][1]); println(out, "kif_$r inf $r $S"); end
println(out, "kx inf inf $S")
println("kxf y: ", [lift(r) for r in roots(data["kxf"][1])], "  kxi y: ", [lift(r) for r in roots(data["kxi"][1])])
# arcs at the pole supports of c (round-10 data files cn.dat, ct.dat: f, then K, X, D, s, beta in Q[k]/f)
function datrows(file)
    it = Iterators.Stateful(parse.(BigInt, split(read(file, String))))
    rows = Any[]
    while !isempty(it)
        n = popfirst!(it); push!(rows, Fk([F(popfirst!(it)) * inv(F(popfirst!(it))) for _ in 1:n]))
    end
    rows
end
for (tag, file) in [("cn", ARGS[2]), ("ct", ARGS[3])]
    rows = datrows(file)
    for r in rootsF(rows[1]); println(out, "arc$(tag)_$r $r $(lift(evaluate(rows[3], F(r)))) $S"); end
end
for r in rootsF(6 * kz^3 - 9 * kz^2 + kz + 1); println(out, "arc0_$r $r $(lift(1 - F(r))) $S"); end
for r in rootsF(18 * kz^3 - 39 * kz^2 + 25 * kz - 3); println(out, "j_$r $r $(lift(inv(F(2)))) $S"); end
for r in rootsF(6 * kz^2 - 15 * kz + 10); println(out, "q_$r $r $r $S"); end
close(out)
