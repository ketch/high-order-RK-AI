# For relaxed solutions (after diagonalizing each level when JORDAN=1): list the stages where exactly one of c_i, xi_i
# is (relatively) small, i.e. the stages that block the rescaling to an actual method. Usage as classify.jl.
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1")
tol = 1e-6
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(M, z); mr = maximum(abs, resid(M, z))
    mr < 1e-11 || continue
    xi = copy(xi); k = 0
    for L in 1:length(widths)
        idx = findall(==(L), M.lev)
        if length(idx) == 2 && !isempty(e)
            k += 1; i, j = idx; g = c[i] - c[j]; abs(e[k]) > 1e-10 && (xi[j] -= e[k] / g * xi[i])
        end
    end
    xm = maximum(abs, xi)
    bad = [(M.lev[i], c[i], xi[i] / xm) for i in 1:M.s if (abs(c[i]) < tol) != (abs(xi[i]) < tol * xm)]
    @printf("%-14s res %.1e blocking stages (level, c, xi/max): %s\n", match(r"_k\d+", fn).match, mr,
            join([@sprintf("(L%d, %.1e, %.1e)", t...) for t in bad], " "))
end
