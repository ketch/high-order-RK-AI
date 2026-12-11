# Compare our node values at p (after our own normalization) with the values of
# realization/one_more/order14_24_finish (workstation files n_p_*.txt, m_p_*.txt).
# Usage: julia compare_finish.jl p ourfile finish_n_glob_dir
using Nemo
include(joinpath(@__DIR__, "postlib.jl"))
p = parse(Int, ARGS[1]); ours = ARGS[2]; fdir = ARGS[3]
Fp = Nemo.Native.GF(p)
R, X = polynomial_ring(Fp, "w")
good, bad = readnodes([ours])
nodes = sort(collect(keys(good)))
xs = [Fp(w) for w in nodes]
Af, Bf = recon(R, X, xs, [Fp(good[w][1]) for w in nodes], "prod h(f)/f1")
Ag, Bg = recon(R, X, xs, [Fp(good[w][2]) for w in nodes], "prod h(g)/g1")
nf = Dict{Int,Vector{BigInt}}(); mf = Dict{Int,Vector{BigInt}}()
for fn in readdir(fdir; join = true)
    b = basename(fn)
    (startswith(b, "n_$(p)_") || startswith(b, "m_$(p)_")) || continue
    d = startswith(b, "n_") ? nf : mf
    for l in eachline(fn)
        s = split(l); s[2] == "0" || continue
        d[parse(Int, s[1])] = parse.(BigInt, s[3:end])
    end
end
# ours: (column, exponent of Pf, exponent of Pg) ; theirs: (dict, column)
pairs = [("NQ", 3, 2, 4, nf, 1), ("NIL", 4, 0, 69, nf, 2), ("NIR", 5, 69, 0, nf, 3),
         ("mix1", 6, 69, 4, mf, 1), ("mix2", 7, 69, 4, mf, 2), ("mix3", 8, 69, 4, mf, 3),
         ("reg1", 10, 69, 69, mf, 4), ("reg2", 11, 69, 69, mf, 5), ("reg3", 12, 69, 69, mf, 6)]
for (name, k, ef, eg, d, j) in pairs
    ratios = Set{typeof(Fp(0))}(); n = 0
    for w in nodes
        haskey(d, w) || continue
        x = Fp(w)
        ourv = Fp(good[w][k]) * Bf(x)^ef * Bg(x)^eg
        theirs = Fp(d[w][j])
        iszero(theirs) && continue
        push!(ratios, ourv * inv(theirs)); n += 1
    end
    println("[M] $name: $n common nodes, number of distinct ratios ours/finish = $(length(ratios))")
end
