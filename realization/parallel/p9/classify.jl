# Classify relaxed solutions (XIFREE and/or JORDAN) by how far they are from an actual method.
# For each level with 2 stages: node gap |c1-c2| and coupling e; if diagonalizable (gap > 0), diagonalize the level
# (similarity inside the level, keeps the grading) and transform xi. Then eta_i = xi_i / c_i must be finite and
# nonzero at every stage for the point to rescale to an actual method (A' = D^-1 A D, b' = b D, D = diag(eta)).
# Prints: min node gap on Jordan levels (|e| > 1e-8), min |c_i| among stages with |xi_i| > 1e-8 (c = 0 but xi != 0),
# min |xi_i| / max |xi| (eta = 0), and the max |eta|, min |eta| over stages with c_i != 0.
# Usage: julia classify.jl p widths file...  (ENV XIFREE, JORDAN as in the search)
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1", block = get(ENV, "BLOCK", "0") == "1", xicv = get(ENV, "XICV", "0") == "1")
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(M, z); mr = maximum(abs, resid(M, z))
    xi = copy(xi); jgap = Inf; k = 0
    for L in 1:length(widths)
        idx = findall(==(L), M.lev)
        if length(idx) == 2 && !isempty(e)
            k += 1; i, j = idx; g = c[i] - c[j]
            if abs(e[k]) > 1e-8
                # C_L = [c_i 0; e c_j]; eigenvector for c_i: (1, e/(c_i-c_j)); x = S y with S = [1 0; e/g 1]
                abs(g) < 1e-6 && (jgap = min(jgap, abs(g)))
                xi[j] -= e[k] / g * xi[i]   # y = S^-1 x
            end
        end
    end
    xmax = maximum(abs, xi)
    c0 = minimum([abs(c[i]) for i in 1:M.s if abs(xi[i]) > 1e-8 * xmax]; init = Inf)
    eta = [xi[i] / c[i] for i in 1:M.s]
    @printf("%-50s res %.1e  jordan-gap %.1e  min|c| (xi!=0) %.1e  min|xi|/max %.1e  |eta| in [%.2e, %.2e]  max|z| %.2g\n",
            replace(basename(fn), r"^sol_p9_w22222222_A0-99_C99_" => ""), mr, jgap, c0, minimum(abs, xi) / xmax,
            minimum(abs, eta), maximum(abs, eta), maximum(abs, z))
end
