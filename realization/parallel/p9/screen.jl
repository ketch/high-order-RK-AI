# Float64 Gauss-Newton screen (minimum-norm step from a truncated SVD, step halving) of saved c-free points,
# all conditions. Prints, per file: residuals per iteration, numerical rank, max |z|, smallest same-level node gap.
# Usage: julia screen.jl p widths file...   (ENV XIFREE, JORDAN as in the search)
using LinearAlgebra, ForwardDiff, Printf
include(joinpath(@__DIR__, "cfree.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1", block = get(ENV, "BLOCK", "0") == "1", xicv = get(ENV, "XICV", "0") == "1")
cx = get(ENV, "COMPLEX", "0") == "1"
rf(z) = cx ? resid_c(M, z) : resid(M, z)
for fn in ARGS[3:end]
    z = parse.(Float64, readlines(fn)); hist = Float64[]
    r = rf(z); push!(hist, norm(r))
    rk = 0
    for it in 1:6
        J = ForwardDiff.jacobian(rf, z); F = svd(J); rk = count(>(1e-10 * F.S[1]), F.S)
        dz = F.V[:, 1:rk] * ((F.U[:, 1:rk]' * r) ./ F.S[1:rk])
        lam = 1.0; z0 = copy(z); best = hist[end]
        for _ in 0:15
            zn = z0 .- lam .* dz; rn = norm(rf(zn))
            if rn < best; z = zn; best = rn; break; end
            lam /= 2
        end
        r = rf(z); push!(hist, norm(r)); hist[end] >= hist[end-1] && break
    end
    zc = cx ? Complex.(z[1:M.nz], z[M.nz+1:end]) : z
    c, b, A, xi, e = unpack(M, zc)
    gap = minimum([abs(c[i] - c[j]) for i in 1:M.s for j in i+1:M.s if M.lev[i] == M.lev[j]]; init = Inf)
    @printf("%s  2-norm %s  rank %d/%d  max|z| %.3g  min same-level gap %.2e  max|b| %.3g  max|imag| %.2g  min|c| %.2e\n", basename(fn),
            join([@sprintf("%.1e", h) for h in hist], " "), rk, length(z), maximum(abs, z), gap, maximum(abs, b), maximum(abs, imag.(zc)), minimum(abs, c))
end
