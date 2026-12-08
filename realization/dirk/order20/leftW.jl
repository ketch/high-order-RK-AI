# Left end of type S' (39 stages, NOTES.md, Section 6c): stages 2..13 with weight 0 (2..10 of leftT.jl, 11..13 of order 8), live stage 14 of order 8 (evaluation at x_1), live stages 15..17 of order 9 (evaluation at x_j minus s_j times evaluation at x_1).
# h (19) = g (6) | k13,x13 | x1,k14 | x2,s2,k15 | x3,s3,k16 | x4,s4,k17
@isdefined(right17) || include("right.jl"); @isdefined(gp) || include("leftT.jl")
function zeroW(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    p = gp(h[1:6];k3=k3,k4=k4); nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); R = right12U(ker(nu[7:10],6)); n13,e = stage13(R.P[:,1],R.P[:,2],nu[9],nu[10],h[7],h[8]); push!(E,e); (nu=nu, x=x, k=k, E=E, R=R, n13=n13)
end
rowsW(Z) = [Z.R.P[:,1],Z.R.P[:,2],Z.n13]
"residuals: E (4), 2, 4, 3, 2 numbers for the live stages"
function resW(h::AbstractVector{S}; up=4) where S
    Z = zeroW(h); rows = rowsW(Z); U7 = ker([Z.nu[9],Z.nu[10],rows...],7); e1 = unit(evp(h[9],9)); out = [Z.E;shift(JJ(U7),U7,h[10])'*e1[1:8]]; push!(rows,e1[1:8])
    for j in 2:up; i = 3j+5; U = ker(rows,8); n = evp(h[i],9)-h[i+1]*evp(h[9],9); n /= sqrt(sum(abs2,n)); out = [out;shift(JJ(U),U,h[i+2])'*n]; push!(rows,unit(n[1:8])); end
    out
end
"q (monic cubic, q0,q1,q2) with U(8) = <t prod(t-x_i) q>"
function qW(h); Z = zeroW(h); p = ker([rowsW(Z);[unit(evp(x,8)) for x in h[[9,11,14,17]]]],8)[:,1]; c = tab(basetype(eltype(h)))[5][1:8,1:8]*p; for x in h[[9,11,14,17]]; n = length(c); d = zeros(eltype(c),n-1); d[n-1] = c[n]; for i in n-2:-1:1; d[i] = c[i+1]+x*d[i+1]; end; c = d; end; c[1:3]/c[4]; end
nodesW(h) = (Z = zeroW(h); M = Z.R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (d, [Z.x;t+sqrt(max(d,0));t-sqrt(max(d,0));h[8];h[[9,11,14,17]]]))
