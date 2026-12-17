# Stage 13 of order 9 near the degenerate points (x, k) = (c_11, 0), (c_12, 0): for fixed offsets x = c_m + h, solve for
# k (Levenberg-Marquardt in k alone, 4 equations) and report the residual: a curve of exact zeros through (c_m, 0)
# shows a one-parameter family of stages 13 of order 9.   julia d9line.jl SEED NEND     (run in a copy of ../order20c)
ARGS_IN = copy(ARGS); include("d9end_lib.jl")
using Printf, Random
function main(args)
    seed = parse(Int,args[1]); ne = parse(Int,args[2]); Random.seed!(seed)
    w = parse.(Float64, split(readlines("solutions_p4.txt")[1])); g0 = w[24:29]; fE = g -> endof(g).E[2:3]
    for e in 1:ne
        g = e == 1 ? g0 : g0 .+ 0.03*randn(6); g, n = try; lm(fE, g; maxit=200)[1:2]; catch; (g, Inf); end
        n < 1e-12 || continue; Z = endof(g); Z.d > 0 || continue; F8 = [Z.n11, Z.n12]
        @printf("end %d: c11, c12 = %.5f %.5f\n", e, Z.ev[1], Z.ev[2])
        for (m, cm) in ((11, Z.ev[1]), (12, Z.ev[2])), h in (1e-3, -1e-3, 1e-2, -1e-2, 0.05, -0.05, 0.2, -0.2)
            best = (Inf, 0.0)
            for k0 in (-0.03h, 0.0, 0.03h, 0.3h, -0.3h)
                f = u -> stres(F8, Vector{Float64}[], 9, zero(u[1])+cm+h, u[1])[1]
                q, r, it = try; lm(f, [k0]; maxit=200, tol=1e-14); catch; ([k0], Inf, 0); end
                r < best[1] && (best = (r, q[1]))
            end
            s = svd(stres(F8, Vector{Float64}[], 9, cm+h, best[2])[2]).S
            @printf("  near c_%d: h %+.0e  best k %+.3e  residual %.1e  sv_8 %.1e sv_9 %.1e  k/h %.4f\n", m, h, best[2], best[1], s[8], s[9], best[2]/h)
        end
    end
end
main(ARGS_IN)
