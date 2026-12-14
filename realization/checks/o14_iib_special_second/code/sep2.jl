# Separation of the round-7 zero-scale groups: every base polynomial of the other listed centres (Newton,
# recurrence, charts, arcs) is a unit at k on each zero-scale residue algebra; zero0 and zero2 are told apart by s.
include("base.jl")
include("modalg.jl")
function read_bnd(path)
    out = Dict{String,Dict{String,Vector{BigInt}}}(); cur = ""
    for l in eachline(path)
        p = split(l)
        if p[1] == "group"; cur = p[2]; out[cur] = Dict{String,Vector{BigInt}}()
        else out[cur][p[1]] = parse.(BigInt, p[2:end]) end
    end
    out
end
B = read_bnd(ARGS[1])
Qk, kq = polynomial_ring(QQ, "k")
function readbase(path)
    a = parse.(BigInt, split(readline(path))); n = a[1]
    Qk([QQ(a[2+2i], a[3+2i]) for i in 0:n-1])
end
bases = Dict("k-2" => kq - 2, "2k-3" => 2kq - 3, "3k-5" => 3kq - 5, "6k-5" => 6kq - 5,
    "p35" => 6kq^2 - 7kq - 6, "p45" => 22kq^3 - 23kq^2 - 11kq - 13, "p46" => 18kq^2 - 17kq - 17,
    "v" => 40kq^4 - 254kq^3 + 627kq^2 - 700kq + 300, "z" => 4050kq^4 - 17583kq^3 + 27814kq^2 - 18325kq + 3850,
    "q" => 6kq^2 - 15kq + 10, "r" => 9kq^2 - 23kq + 15, "j" => 18kq^3 - 39kq^2 + 25kq - 3,
    "arc0" => 6kq^3 - 9kq^2 + kq + 1, "cub7" => 10kq^3 - 7kq^2 + 7kq - 1, "cub9" => 6kq^3 - 9kq^2 - 3kq + 1,
    "cn" => readbase(ARGS[2]), "ct" => readbase(ARGS[3]))
for name in ("zero0", "zero1", "zero2", "third")
    g = B[name]
    G = Alg(polyFromAsc(g["h"]))
    kk_ = haskey(g, "k") ? el(G, polyFromAsc(g["k"])) : el(G, yv)
    bad = String[]
    for (nm, f) in bases
        val = sum(G.A(qq2Fp(coeff(f, i))) * kk_^i for i in 0:degree(f))
        isunitA(G, val) || push!(bad, nm)
    end
    sv = el(G, polyFromAsc(isempty(g["s"]) ? [0] : g["s"]))
    println("$name: all $(length(bases)) base polynomials units at k: $(isempty(bad)) $(bad); s unit: $(isunitA(G, sv)); s zero: $(iszeroA(G, sv))")
end
