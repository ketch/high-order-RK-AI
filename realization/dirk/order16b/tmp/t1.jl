include("../left.jl"); using Random
rng = MersenneTwister(1)
for k in 1:12
    c4 = sort(rand(rng,4)); rs = roots13(c4); println(round.(c4,digits=3)," roots ",round.(rs,digits=4))
    for x in rs[1:min(end,3)]
        c = [c4;x]; L = left5(c); E8 = hc([evp(x,8) for x in c]); N = normcols(E8*L.R); println("   e ",L.e,"  J,t invariance ",maximum(abs,N'*normcols(JJ(L.U)))," ",maximum(abs,N'*normcols(TT(L.U)))," t ",round.(L.t,digits=3))
    end
end
