# Per-level discriminants (c1-c2)^2 + 4ef of the C blocks of a BLOCK=1 XICV=1 point read in BigFloat, with the residual.
# Usage: julia discbig.jl p widths file [bits]
include(joinpath(@__DIR__, "cfree.jl")); using Printf
p = parse(Int, ARGS[1]); widths = parse.(Int, split(ARGS[2], ",")); setprecision(BigFloat, length(ARGS) > 3 ? parse(Int, ARGS[4]) : 256)
M = Model(p, widths; block = true, xicv = true)
z = parse.(BigFloat, readlines(ARGS[3])); c, b, A, xi, e = unpack(M, z); np = length(M.jpairs)
@printf("%s  max res %.3e  max|z| %.3g\n", ARGS[3], Float64(maximum(abs, resid(M, z))), Float64(maximum(abs, z)))
for (k, (i, j)) in enumerate(M.jpairs)
    d = (c[i] - c[j])^2 + 4 * e[k] * e[np+k]; tr = c[i] + c[j]
    @printf("  L%d disc %+.3e  trace %+.4e  det %+.3e  e %+.3e f %+.3e\n", M.lev[i], Float64(d), Float64(tr),
            Float64(c[i]*c[j] - e[k]*e[np+k]), Float64(e[k]), Float64(e[np+k]))
end
