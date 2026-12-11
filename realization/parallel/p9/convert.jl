# Convert a BLOCK=1 XICV=1 point to an actual c-free point (xi = c) when every level block has real eigenvalues:
# diagonalize each level block (similarity S inside the level), then rescale stage i by eta_i = xi'_i / lambda_i.
# Writes file.actual (layout of cfree.jl with xi = c) and prints the residual of the actual system there, the
# eigenvalues, eta range and max |coefficient|. Usage: julia convert.jl p widths file...
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
MB = Model(p, widths; block = true, xicv = true); M0 = Model(p, widths)
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); c, b, A, xi, e = unpack(MB, z); s = MB.s
    np = length(MB.jpairs); Cm = diagm(c)
    for (k, (i, j)) in enumerate(MB.jpairs); Cm[j, i] += e[k]; Cm[i, j] += e[np+k]; end
    S = zeros(s, s); lam = zeros(s); ok = true
    for L in 1:length(widths)
        idx = findall(==(L), MB.lev)
        F = eigen(Cm[idx, idx])
        if any(x -> abs(imag(x)) > 0, F.values); ok = false; break; end
        S[idx, idx] .= real.(F.vectors); lam[idx] .= real.(F.values)
    end
    if !ok; println(basename(fn), ": complex eigenvalues, skipped"); continue; end
    Si = inv(S); A1 = Si * A * S; b1 = b' * S; x1 = Si * xi
    eta = x1 ./ lam
    D = Diagonal(eta); A2 = inv(D) * A1 * D; b2 = vec(b1 * D)
    z0 = vcat(lam, b2, [A2[i, j] for (i, j) in M0.apos])
    r = resid(M0, z0); offmask = maximum(abs, [A2[i, j] for i in 1:s, j in 1:s if !(M0.lev[j] < M0.lev[i])]; init = 0.0)
    @printf("%s: actual residual %.2e  off-schedule entries %.1e  |eta| in [%.2e, %.2e]  max|z| %.3g  nodes %s\n",
            basename(fn), maximum(abs, r), offmask, minimum(abs, eta), maximum(abs, eta), maximum(abs, z0),
            join([@sprintf("%.4g", x) for x in lam], ","))
    open(fn * ".actual", "w") do io; for v in z0; println(io, v); end; end
end
