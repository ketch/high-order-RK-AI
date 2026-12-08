# t3.jl POOL(y1) : for ends of leftT.jl the rows r_7..r_10 vanish on stages 2,3,4,6 and m vanishes on the others, so sum |r_i| m^2 is at rounding level
include("../leftT.jl")
for l in first(readlines(ARGS[1]),3); q = parse.(Float64,split(l)); p = q[7:22]; nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10:12]...); r,A,_ = tableauR(nu,ORDL,x,k,10); c = A*ones(10); m = A*(c.^2)-c.^3/3; println("m ",round.(m,sigdigits=2)," rows on 2,3,4,6 ",maximum(abs,r[7:10,[2,3,4,6]])," others ",maximum(abs,r[7:10,:])," sums ",msqnum(p)[2]); end
