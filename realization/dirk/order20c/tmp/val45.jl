# val45.jl POOL : validation of op21.jl.  (1) l_1..l_5 of midr (mid45.jl) give W5 for which A_R, T_R are triangular with the given nodes; (2) W5 of rowsA satisfies left5 (live21.jl); (3) the same for 44 stages (mid5)
include("../op21.jl"); using Random; rng = MersenneTwister(3); P = [parse.(Float64,split(l)) for l in eachline(ARGS[1])]; ra() = rand(rng); kk() = .3randn(rng)
for t in 1:4
    w = nothing; while w===nothing; w = start(P,rng); end; a = [ra();kk();ra();kk();ra();randn(rng,2);kk();ra();randn(rng,3);kk();ra();randn(rng,4)]; R = right17(w); l = midr(R,a); p = pairR(compl(orth(W5of(l))),dataX(XV(R))); M = eigb(p.A,p.T); M===nothing && (println("complex"); continue)
    o = [argmin(abs.(M.l.-(1-x))) for x in a[[1,3,5,9,14]]]; println("right: nodes ",norm(M.l[o].-(1 .-a[[1,3,5,9,14]]))," flag ",norm(resO(M,o,1))," diag ",round.([M.A[i,i] for i in o],digits=4)," given ",round.([0;a[[2,4,8,13]]],digits=4))
    x = rand(rng,4); y = rand(rng,5); L = rowsA(x,y,.4randn(rng,10)); W = compl(orth(L.N)); println("left: ",norm(left5([x;y],W,0))," diag ",norm(diagL([x;y],W)-[L.A[i,i] for i in 1:5])/norm(L.A))
end
