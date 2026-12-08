# pre.jl FILES.. : for points of the walk, the four whitened sums and singular values: where do the Newton runs stop?
include("../newtS.jl"); using Printf, Random; BLAS.set_num_threads(1); rng = MersenneTwister(1)
good(z) = (Q = live(z); sep(allnodes(Q))>5e-4 && maximum(abs,z)<12 && minimum(abs,Q.eta)>1e-12 && maximum(abs,Q.eta)<1e3)
W = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f) if length(split(l))==23] for f in ARGS]); W = W[max(1,length(W)-300):end]
for _ in 1:14
    z = rand(rng,W); a = trycatch(()->newtS(z;maxit=60,good=good)); a===nothing && continue; z2 = a[1]; Q = live(z2); b = [Q.b1;reverse(Q.eta)]; t = [Q.t;reverse(Q.tr./Q.eta)]; w = b.*t.^2; i = sortperm(abs.(w),rev=true)[1:4]; nd = allnodes(Q); s = sortperm(nd); dm = findmin(diff(nd[s])); lab = [1;11:14;15:32]
    @printf("r %.1e it %d sv %s sep %.0e (%d,%d) |b| %.0e..%.0e(%d) big bt2 %s at %s\n",a[2],a[3],string(round.(svdvals(a[4]),sigdigits=1)),dm[1],lab[s[dm[2]]],lab[s[dm[2]+1]],minimum(abs,b),maximum(abs,b),lab[argmax(abs.(b))],string(round.(w[i]/sum(abs,w),digits=2)),string(lab[i])); flush(stdout)
end
