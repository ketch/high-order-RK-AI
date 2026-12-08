# lt.jl LIVE [N] : test of live39 at zeros of the 39-stage live system (output of ym.jl): rank, moments sum b c^j, sum b c^j t, size of the four tree sums
include("../full39.jl"); @isdefined(raw4) || include("../fullS.jl"); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]
for l in rd(ARGS[1])[1:parse(Int,ARGS[2])]
    q = [l[1:26];.1;.15]; s = svdvals(ForwardDiff.jacobian(f39,q)); Q = live39(q); m,b = consist39(Q); println("res ",round(norm(f39(q)),sigdigits=2)," sv ",round.(s[19:23],sigdigits=2)," rows ",round(Q.err,sigdigits=2)," moments ",round(maximum(abs,m),sigdigits=2)," with t ",round(maximum(abs,b),sigdigits=2)," tree ",round.(precond(Q)*raw4(q;Q=Q),sigdigits=2)," |b| ",round.(extrema(abs.([Q.b1;Q.eta])),sigdigits=2))
end
