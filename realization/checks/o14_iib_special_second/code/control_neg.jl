# Negative controls: perturbed data must be rejected by the same tests used in transverse.jl.
include("base.jl")
include("modalg.jl")
const centres = read_centres(ARGS[1])
for (tag, idx) in (("ns", 3), ("ed", 4), ("uc", 8))
    arr = centres[tag]
    G = Alg(polyFromAsc(arr[1]))
    dat = [el(G, polyFromAsc(a)) for a in arr[2:end]]
    vals = copy(dat)
    vals[idx-1] = vals[idx-1] + one(G.A)          # shift one coordinate by 1
    nz = count(j -> !iszeroA(G, evA(G, Prep(ROWS[j]), vals)), 1:6)
    nz0 = count(j -> !iszeroA(G, evA(G, Prep(ROWS[j]), dat)), 1:6)
    println("$tag: unperturbed rows not vanishing: $nz0; with coordinate $(idx-1) shifted by 1: $nz rows do not vanish (expected > 0)")
end
