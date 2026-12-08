# fd.jl : compares ForwardDiff Jacobians with central differences: gradient of |f|^2 (independent of the choice of bases)
include("../e19.jl"); include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(3); gr(f,v) = (2*ForwardDiff.jacobian(f,v)'*f(v), [(h = 1e-6; a = copy(v); b = copy(v); a[i] += h; b[i] -= h; (sum(abs2,f(a))-sum(abs2,f(b)))/2h) for i in eachindex(v)])
e = parse.(Float64,split(readline("pools/pool1.txt")))
for (nm,f,v) in (("g19",g19,1.1rand(rng,9)),("s19",s19,[1.1rand(rng,9);.3randn(rng,3)]),("strM.res",v->strM(v[1:4],v[5:9],v[10:12],8).res,[1.1rand(rng,9);.3randn(rng,3)]),("N3.e",v->[N3of(v[1:4],v[5:9]).e],1.1rand(rng,9)),("v19",v19,[1.1rand(rng,9);e[11:16];.1;.6]),("v20",v20,[1.1rand(rng,9);e[11:16];.1;.6;.3;.8;.1;.5;.2;.45;.9]),("resV",resV,[.5,.3,.6,.8,.1,.4,.1,.35,.2,.55,.2,.5,.7,.9,0.,.1,.1,.1]))
    a,b = gr(f,v); println(nm," ",round.(a,sigdigits=4),"\n   ",round.(b,sigdigits=4))
end
