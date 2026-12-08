include("../lin26.jl"); include("../poly16.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); n = 0; hist = Dict()
while n<120
    c4 = .02 .+.96rand(rng,4); sep([0;c4])<.04 && continue; rs = roots13(c4); for x in rs; c = [c4;x]; (sep([0;c])>.02 && abs(left5(c).e)<1e-12) || continue
        r = lm(leq,c;maxit=60,stepmax=.1); c = r[1]; (r[2]<1e-11 && sep([0;c])>.015 && maximum(abs.(c.-.5))<.7) || continue; global n += 1
        sv = svdvals(ForwardDiff.jacobian(leq,c)); m,X = mids(c;gr=range(-1.5,2.5,length=3000)); L = X.L; H = normcols(hc([L.t,c.*L.t,L.y])); k = unit(Kval(c)); a = [L.t c.*L.t L.y]\k
        key = (sv[3]<1e-3, length(m)); hist[key] = get(hist,key,0)+1
        (sv[3]<1e-3 || n<15) && println(round.([sort(c[1:4]);c[5]],digits=4)," it ",r[3]," sv3 ",round(sv[3],sigdigits=2)," mids ",length(m)," t ",round.(L.t[[sortperm(c[1:4]);5]],digits=3)," K = ",round.(a,digits=3), " sing.val(t,ct) ",round(svdvals(normcols([L.t c.*L.t]))[2],sigdigits=2))
    end
end
println(hist)
