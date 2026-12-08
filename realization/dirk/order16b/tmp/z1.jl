include("../zrec.jl"); using Random, Printf
rng = MersenneTwister(3); n = 0
while n<25
    c4 = .05 .+.9rand(rng,4); sep([0;c4])<.03 && continue
    for x in roots13(c4); c = [c4;x]; L = left5(c); (sep([0;c])>.02 && abs(L.e)<1e-12) || continue; global n += 1
        o = recz(rng,c;tries=40); print(round.(c,digits=3)," found ",length(o)); nok = 0; cx = 0.
        for p in o
            H = lefthalf(p,[.1,.15],c); r,A,err = tableau(H.nu,ORDL,H.x,H.k,13); sv = svdvals(ForwardDiff.jacobian(q->zres(q,zdata(c)),p)); cx = max(cx,norm(A*ones(13)-H.x)+(err<1e-6 ? 0 : 1)); nok==0 && print(" sv ",round.(sv[5:6],sigdigits=2)," err ",err," rowsum ",norm(A*ones(13)-H.x)," offZ ",maximum(abs,r[10:13,2:8])," maxA ",maximum(abs,A)); nok += 1
        end
        println()
    end
end
