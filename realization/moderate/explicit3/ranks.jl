# generic ranks: how many parameters of the stages are visible in L = U(e), and the generic rank of the equations.   julia ranks.jl
include("game.jl")
BLAS.set_num_threads(1)
function test(q, e, ords, I, nm)
    c = Ctx(Float64, e+3); U0 = seedU(c, q, e); nf, u = nfree(length.(U0), ords); w = u[e+1]; rng = MersenneTwister(5); amb = length(U0[e+1])
    best = 0; bf = 0; s1 = s2 = Float64[]
    for t in 1:4
        v = vcat(.8, .1 .+ .9rand(rng, nm), 1.5rand(rng, I), .7randn(rng, nf))
        P(z) = (U = stages(c, U0, ords, z, 0)[2][e+1]; M = zeros(eltype(z), c.N+1, c.N+1); for l in U; M = M .+ l*l'; end; vec(M))
        s = svdvals(ForwardDiff.jacobian(P, v[2+nm+I:end])); k = count(s .> 1e-9*s[1]); k > best && (best = k; s1 = s)
        s = svdvals(ForwardDiff.jacobian(z -> second(c, U0, ords, e, nm, I, z), v)); k = count(s .> 1e-9*s[1]); k > bf && (bf = k; s2 = s)
    end
    @printf("q %d e %d w %d ords %s: stage parameters %d, visible in U(e) %d (Grassmannian %d); equations %d, generic rank %d, unknowns %d; last sv %.0e %.0e\n", q, e, w, ords, nf, best, w*(amb-w), w+w*(w+1)÷2, bf, 1+nm+I+nf, s1[min(end,best)]/s1[1], s2[bf]/s2[1])
end
test(8, 8, [6,7,7,8,8,8], 6, 4)
test(10, 9, [7,8,8,9,9,9], 6, 4)
test(8, 9, [6,7,7,8,8,8,9,9,9,9], 6, 4)
test(8, 9, [6,7,7,8,8,8,9,9,9], 6, 4)
test(10, 9, [7,8,8,9,9], 6, 4)
test(6, 8, [4,5,5,6,6,6,7,7,7,7][2:end], 6, 4)
