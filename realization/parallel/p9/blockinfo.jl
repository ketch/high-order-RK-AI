# For BLOCK=1 (real 2x2 block of C per level) and XICV=1 (xi = C v) points: per level, the discriminant
# (c1-c2)^2 + 4 e f of the block (negative: complex-conjugate eigenvalue pair; zero: Jordan block) and its eigenvalues.
# A point with all discriminants > 0 (and eigenvector components of v nonzero) is equivalent to an actual real method.
# Usage: BLOCK=1 XICV=1 julia blockinfo.jl p widths file...
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; block = true, xicv = get(ENV, "XICV", "0") == "1", xifree = get(ENV, "XIFREE", "0") == "1")
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(M, z); mr = maximum(abs, resid(M, z))
    np = length(M.jpairs); out = String[]
    for (k, (i, j)) in enumerate(M.jpairs)
        d = (c[i] - c[j])^2 + 4 * e[k] * e[np+k]
        push!(out, @sprintf("L%d %+.1e", M.lev[i], d / max(1e-300, (abs(c[i]) + abs(c[j]))^2)))
    end
    @printf("%s res %.1e max|z| %.2g  rel. discriminants: %s\n", match(r"_k\d+", fn).match, mr, maximum(abs, z), join(out, " "))
end
