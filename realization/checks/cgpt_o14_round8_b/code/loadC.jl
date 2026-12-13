# load the exact curve C (data/C.txt: rows X^j, j = 0..324, each k^i, i = 0..420)
function loadC(file = joinpath(@__DIR__, "..", "data", "C.txt"))
    v = [parse(BigInt, l) for l in eachline(file)]
    length(v) == 421 * 325 || error("bad size")
    C = Matrix{BigInt}(undef, 421, 325)   # C[i+1, j+1] = coefficient of k^i X^j
    q = 0
    for j in 1:325, i in 1:421
        q += 1; C[i, j] = v[q]
    end
    C
end
