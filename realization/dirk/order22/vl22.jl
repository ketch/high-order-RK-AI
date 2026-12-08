# vl22.jl : visible system joined with the left end S'' (left43r.jl): v (31) = y (21, peel22.jl) | L (10); rank 13+11 = 24, seven parameters
@isdefined(resL) || include("left43r.jl"); @isdefined(natP) || include("solv.jl")
Fv(v) = [Fp(v[1:21]);resL(v[22:31],dof(v[1:13]))]
const RVL = 24
discL(v) = (M = zero43([v[22:31];zeros(16)];up=15).R.M2; (M[1,1]-M[2,2])^2/4+M[1,2]*M[2,1])
okn(y) = (n = nodp(y); sep(n)>1e-5 && maximum(abs.(n.-.5))<5)
