# For relaxed solutions: level of the stage with the smallest |c| among stages with xi != 0, and per level the
# node gap and coupling e (JORDAN) or nothing. Usage as classify.jl.
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1")
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(M, z)
    xm = maximum(abs, xi); i0 = argmin([abs(xi[i]) > 1e-8xm ? abs(c[i]) : Inf for i in 1:M.s])
    gaps = String[]; k = 0
    for L in 1:length(widths)
        idx = findall(==(L), M.lev); length(idx) == 2 || continue
        g = abs(c[idx[1]] - c[idx[2]]); ee = isempty(e) ? 0.0 : e[k += 1]
        push!(gaps, @sprintf("%.0e/%.0e", g, abs(ee)))
    end
    @printf("%-28s min|c| %.1e at L%d (c=%.2g xi=%.2g)  gap/e: %s\n", replace(basename(fn), r"^sol_p9_w22222222_A0-99_C99_" => ""),
            abs(c[i0]), M.lev[i0], c[i0], xi[i0], join(gaps, " "))
end
