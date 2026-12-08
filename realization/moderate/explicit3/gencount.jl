# effective surplus = unknowns - gauge freedoms - generic rank, for structures of gen.jl.   julia gencount.jl
include("gen.jl"); BLAS.set_num_threads(1)
F0 = Dict(7=>(18,4), 8=>(22,5), 9=>(26,5), 10=>(30,6)); SQ = Dict(4=>5, 6=>8, 8=>12, 10=>16, 12=>20, 14=>26); MKS = Dict(7=>[.11,.618], 8=>[.4634,.6773,.2633], 9=>Float64[], 10=>[.404,.910,.565,.165])
function cnt(q, e, K, ords, nt)
    p = setup(Float64, q, e, K, ords, nt, MKS[K]); rng = MersenneTwister(2); rk = 0; lm = 0; D = nothing
    for t in 1:3; v = start(p, rng); D = resid(p, v; detail=true); s = svdvals(ForwardDiff.jacobian(z -> resid(p, z), v)); rk = max(rk, count(s .> 1e-10*s[1])); end
    g = length(ords)+sum(Int[count(>=(ords[k]), ords[1:k-1]) for k in eachindex(ords)]); n = nun(p); st = F0[K][1]+p.I+SQ[q]+length(ords)+nt
    @printf("order %d stages %d (K %d e %d q %d ords %s nt %d) w %d I %d R0 %d: unknowns %d gauge %d rank %d surplus %d left %s\n", K+e+3, st, K, e, q, ords, nt, D.w, p.I, SQ[q]+length(ords)+nt, n, g, rk, n-g-rk, D.w > p.I ? "w > I" : "")
end
for K in (7, 8, 9, 10)
    cnt(4, 5, K, [3,4][2:end], 2); cnt(4, 6, K, [4,5,5], 2); cnt(6, 6, K, [5], 2); cnt(6, 6, K, [5,6], 2)
    cnt(4, 7, K, [4,5,5,6,6,6], 2); cnt(6, 7, K, [5,6,6], 2); cnt(6, 7, K, [5,6,6], 3); cnt(4, 7, K, [4,5,5,6,6], 3)
    cnt(6, 8, K, [5,6,6,7,7,7], 3); cnt(6, 8, K, [5,6,6,7,7,7], 2); cnt(8, 8, K, [6,7,7], 2); cnt(8, 8, K, [6,7,7], 3)
    K >= 8 && (cnt(8, 9, K, [6,7,7,8,8,8], 3); cnt(8, 9, K, [6,7,7,8,8,8,9], 3); cnt(10, 9, K, [7,8,8], 2); cnt(10, 9, K, [7,8,8], 3))
    K >= 9 && (cnt(10, 10, K, [7,8,8,9,9,9], 3); cnt(10, 10, K, [7,8,8,9,9,9,10], 3); cnt(12, 10, K, [8,9,9], 2); cnt(12, 10, K, [8,9,9], 3))
    K >= 10 && (cnt(12, 11, K, [8,9,9,10,10,10], 3); cnt(12, 11, K, [8,9,9,10,10,10,11], 3); cnt(12, 11, K, [8,9,9,10,10,10,11,11], 3); cnt(14, 11, K, [9,10,10], 3))
end
