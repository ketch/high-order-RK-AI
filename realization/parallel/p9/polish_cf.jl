# Gauss-Newton polish of a c-free point (cfree.jl) in BigFloat: truncated column-pivoted QR, step halving.
# Quadratic convergence to ~1e-(0.8*digits) = evidence of a regular nearby solution; a slow decrease = border point.
# Usage: julia polish_cf.jl p widths solfile [iters] [bits]   (ENV XIFREE, JORDAN as in the search; all conditions)
using LinearAlgebra, ForwardDiff, Printf
include(joinpath(@__DIR__, "cfree.jl"))
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ","))
iters = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 25; bits = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 256
setprecision(BigFloat, bits)
M = Model(p, widths; xifree = get(ENV, "XIFREE", "0") == "1", jordan = get(ENV, "JORDAN", "0") == "1", block = get(ENV, "BLOCK", "0") == "1", xicv = get(ENV, "XICV", "0") == "1")
cx = get(ENV, "COMPLEX", "0") == "1"
z = parse.(BigFloat, readlines(ARGS[3])); @assert length(z) == (cx ? 2 : 1) * M.nz
rf(z) = cx ? resid_c(M, z) : resid(M, z)
res = maximum(abs, rf(z))
for it in 1:iters
    r = rf(z); global res = maximum(abs, r)
    J = ForwardDiff.jacobian(rf, z)
    F = qr(J, ColumnNorm()); dR = abs.(diag(F.R)); Qr = (F.Q' * r)[1:length(dR)]
    best = res; bestz = copy(z)
    for tau in (BigFloat(10)^-25, BigFloat(10)^-15, BigFloat(10)^-10, BigFloat(10)^-6)
        rk = count(>(tau * dR[1]), dR)
        dz = zeros(BigFloat, length(z)); dz[F.p[1:rk]] .= UpperTriangular(F.R[1:rk, 1:rk]) \ Qr[1:rk]
        lam = BigFloat(1); done = false
        for _ in 0:10
            zn = z .- lam .* dz; rn = maximum(abs, rf(zn))
            rn < best && (best = rn; bestz = zn)
            rn < res / 2 && (done = true; break)
            lam /= 2
        end
        done && break
    end
    @printf("iter %2d max|res| %.3e -> %.3e  max|z| %.3g\n", it, Float64(res), Float64(best), Float64(maximum(abs, bestz)))
    best >= res && (println("no decrease; stop"); break)
    global z = bestz; best < BigFloat(2)^(-0.85 * bits) && (global res = best; break)
end
sv = svdvals(Float64.(ForwardDiff.jacobian(rf, z)))
@printf("final max|res| %.3e; numerical rank %d of %d; smallest sv %s\n", Float64(maximum(abs, rf(z))),
        count(>(1e-10 * sv[1]), sv), length(z), string(round.(sv[end-3:end], sigdigits = 3)))
zc = cx ? Complex.(z[1:M.nz], z[M.nz+1:end]) : z
c, b, A, xi, e = unpack(M, zc)
println("c = ", round.(ComplexF64.(c), digits = 5)); println("b = ", round.(ComplexF64.(b), digits = 5))
println("max |imag| = ", Float64(maximum(abs, imag.(zc))), "  min |c| = ", Float64(minimum(abs, c)),
        "  min same-level gap = ", Float64(minimum([abs(c[i] - c[j]) for i in 1:M.s for j in i+1:M.s if M.lev[i] == M.lev[j]])))
open(ARGS[3] * ".polished", "w") do io; for v in z; println(io, string(v)); end; end
isempty(e) || println("e = ", round.(Float64.(e), sigdigits = 4))
