# Print the per-level structure of saved c-free points (nodes, Jordan coupling e, start vector xi, weights b).
# Usage: julia show_jx.jl p widths file...   (ENV XIFREE, JORDAN as in the search)
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1")
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(M, z)
    println(basename(fn), "  max res ", maximum(abs, resid(M, z)), "  max|A| ", maximum(abs, A))
    k = 0
    for L in 1:length(widths)
        idx = findall(==(L), M.lev)
        ee = ""
        if length(idx) == 2 && !isempty(e); k += 1; ee = @sprintf(" e=%+.3e", e[k]); end
        println("  L$L c=", round.(c[idx], digits = 4), ee, " xi=", round.(xi[idx], digits = 4), " xi./c=",
                round.(xi[idx] ./ c[idx], digits = 4), " b=", round.(b[idx], digits = 4))
    end
end
