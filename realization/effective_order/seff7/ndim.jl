# Local dimension of the Newton-chart solutions found by nvp.jl: singular values of the VP Jacobian (27 unknowns at
# s = 7) at each stored solution, and the component of the null space along c_2.
# Usage: julia ndim.jl trees.json s solfile
include(joinpath(@__DIR__, "nvp_lib.jl"))
fn = ARGS[1]; s = parse(Int, ARGS[2]); sf = ARGS[3]
D, _ = load_trees(fn, s); P = build_proj(D)
nz = (s - 1) + sum(i - 2 for i in 3:s) + (s - 1)
nr0 = sum(size(P.NT[n], 1) for n in 2:D.p)
g!(r, y) = vp_resid!(r, y, D, P, s)
for ln in readlines(sf)
    startswith(ln, "#") && continue
    z = parse.(Float64, split(ln))
    J = ForwardDiff.jacobian(g!, zeros(nr0), z)
    F = svd(J)
    sv = F.S
    nullity = count(<(1e-7 * sv[1]), sv)
    Vn = F.V[:, end-nullity+1:end]
    c2comp = nullity > 0 ? norm(Vn[1, :]) : 0.0
    @printf("c2 %.1e  nullity %d (threshold 1e-7 rel)  sv tail %s  |c2 part of null space| %.2e\n", z[1], nullity,
            join([@sprintf("%.1e", v) for v in sv[end-min(end-1, nullity+2):end]], " "), c2comp)
end
