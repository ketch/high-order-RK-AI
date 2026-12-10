# Generic number of independent effective-order conditions under the D(1) ansatz (eosearch2.jl "d1"):
# rank of the Jacobian of the variable-projection residual at random points (Float64 SVD, gap reported).
# Usage: julia rankd1.jl trees.json s [d1|full] [npoints]
include(joinpath(@__DIR__, "eosearch2.jl"))
using Random
fn = ARGS[1]; s = parse(Int, ARGS[2]); D1MODE[] = (length(ARGS) < 3 || ARGS[3] == "d1")
npt = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 3
D, _ = load_trees(fn, s); P = build_proj(D)
nr = sum(size(P.NT[n], 1) for n in 2:D.p)
nz = D1MODE[] ? s * (s - 1) ÷ 2 - 1 : s * (s - 1) ÷ 2 + s - 1
g! = (r, y) -> vp_resid!(r, y, D, P, s)
rng = MersenneTwister(7)
for k in 1:npt
    z = 0.5 .* randn(rng, nz)
    J = ForwardDiff.jacobian(g!, zeros(nr), z)
    sv = svdvals(J)
    rk = count(>(1e-9 * sv[1]), sv)
    println("p=$(D.p) s=$s d1=$(D1MODE[]) nz=$nz nres=$nr rank=$rk  sv[rk]=$(sv[rk]) sv[rk+1]=$(rk < length(sv) ? sv[rk+1] : 0)")
end
