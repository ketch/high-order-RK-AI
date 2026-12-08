# g2.jl SEED : g19 near its limits: prints for 12 LM runs the final residual vector, nodes, singular values (diagnosis)
include("../e19.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); BLAS.set_num_threads(1)
for q in 1:12
    v = [-.1+1.2rand(rng) for _ in 1:9]; r = trycatch(()->lm(g19,v;maxit=200,stepmax=.3)); r===nothing && (println("fail"); continue); w = r[1]; N = N3of(w[1:4],w[5:9]); k = midres(w[1:4],w[5:9],N.M,8)[2]
    @printf("res %.1e it %d x %s y %s k %s\n  r %s sv %s M %s\n",r[2],r[3],string(round.(w[1:4],digits=3)),string(round.(w[5:9],digits=3)),string(round.(k,digits=3)),string(round.(g19(w),sigdigits=1)),string(round.(svdvals(ForwardDiff.jacobian(g19,w)),sigdigits=1)),string(round.(svdvals(N.M),sigdigits=1))); flush(stdout)
end
