# julia pencil.jl q ords H: after a seed of order q and random stages with the orders ords, all nodes y for which a stage of order H with zero parameters exists (u_H = 2 u_(H-1)):
# roots y of det [J U(H-1); (t-y) U(H-1)] on U(H). Trivial roots: 0, 1 and nodes of earlier stages.
include("game.jl")
q = parse(Int, ARGS[1]); ords = parse.(Int, split(ARGS[2], ",")); H = parse(Int, ARGS[3])
for s in 1:4
    rng = MersenneTwister(s); c = Ctx(Float64, H+3); U0 = seedU(c, q, H); u = length.(U0); nf, left = nfree(u, ords); v = randn(rng, nf); i = 0; uu = copy(u)
    for o in ords; v[i+1] = -.2+1.4rand(rng); i += uu[o+1]-2uu[o]; for j in 0:o; uu[j+1] = max(0, uu[j+1]-1); end; end
    _, U, info, _ = stages(c, U0, ords, v, 0); V = U[H]; B = U[H+1]; co(h) = [dot(h, b) for b in B]; m = length(V); @assert length(B) == 2m
    A = reduce(hcat, vcat([co(J(c, f)) for f in V], [co(c.TM*f) for f in V])); C = reduce(hcat, vcat([zeros(2m) for f in V], [co(f) for f in V]))
    e = eigvals(A, C); println("u before ", u[end-3:end], " left ", left[end-3:end], " nodes ", round.([a[2] for a in info], digits=5), "  roots ", round.(filter(z -> abs(z) < 1e4, e), digits=5))
end
