# Left end of type S'' (order 21, 43 stages; NOTES.md, Section 2): stages 2..16 with weight 0 (2..10 of leftT.jl; 11..13 of order 8; 14, 15 explicit, 16 implicit of order 9), live stage 17 of order 9 (evaluation at x_1), live stages 18..21 of order 10 (evaluation at x_j minus s_j times evaluation at x_1).
# h (26) = g (6) | k13,x13 | x14 | x15 | k16,x16 | x1,k17 | x2,s2,k18 | x3,s3,k19 | x4,s4,k20 | x5,s5,k21
@isdefined(right17) || include("right.jl"); @isdefined(gp) || include("leftT.jl")
function zero43(h::AbstractVector{S}; k3=S(.1), k4=S(.15), up=16) where S; p = gp(h[1:6];k3=k3,k4=k4); o = zero(S); right17([p[1:2];p[5:12];h[7:10];up>15 ? h[11:12] : S[o,o];o;o;o];k3=k3,k4=k4,up=up); end
const IX = [13,15,18,21,24]
r8of(Z) = [Z.R.P[:,1],Z.R.P[:,2],Z.n13]
"residuals: E (4, rank 3), then 2, 5, 4, 3, 2 numbers for the live stages"
function res43(h::AbstractVector{S}; up=5) where S
    Z = zero43(h); V8 = ker([r8of(Z);Z.N9],8); e1 = unit(evp(h[13],10)); out = [Z.E;shift(JJ(V8),V8,h[14])'*e1[1:9]]; rows = [Z.N9;[e1[1:9]]]
    for j in 2:up; i = 3j+9; U = ker(rows,9); n = evp(h[i],10)-h[i+1]*evp(h[13],10); n /= sqrt(sum(abs2,n)); out = [out;shift(JJ(U),U,h[i+2])'*n]; push!(rows,unit(n[1:9])); end
    out
end
const RL43 = [3+2,3+2+4,3+2+4+4,3+2+4+4+3,3+2+4+4+3+2]           # ranks for k18 = 0
"coefficients of q (monic cubic, q0,q1,q2) with U(9) = <t prod(t-x_i) q>"
function q43(h); Z = zero43(h); p = ker([Z.N9;[unit(evp(x,9)) for x in h[IX]]],9)[:,1]; c = tab(basetype(eltype(h)))[5][1:9,1:9]*p; for x in h[IX]; n = length(c); d = zeros(eltype(c),n-1); d[n-1] = c[n]; for i in n-2:-1:1; d[i] = c[i+1]+x*d[i+1]; end; c = d; end; c[1:3]/c[4]; end
"(discriminant for 11, 12; nodes 1..16+m)"
nodes43(h; m=5) = (Z = zero43(h); M = Z.R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (d, [Z.x;t+sqrt(max(d,0));t-sqrt(max(d,0));h[8];h[9];h[10];h[12];h[IX[1:m]]]))
"h without k18 (25 numbers) and back"
h25(h) = h[[1:16;18:26]]; h26(v) = [v[1:16];zero(v[1]);v[17:25]]
const ORDL43 = [99,2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9,10,10,10,10]
function leftpart43(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    Z = zero43(h;k3=k3,k4=k4); o = zero(S); e1,q1 = eig2(Z.R.M2,1); e2,q2 = eig2(Z.R.M2,-1); e(j) = unit(evp(h[IX[j]],10)-h[IX[j]+1]*evp(h[13],10))
    (nu=[Z.nu;[Z.R.P*q1];[Z.R.P*q2];[Z.n13];Z.N9;[unit(evp(h[13],9))];[e(j) for j in 2:5]], x=S[Z.x;e1;e2;h[8];h[9];h[10];h[12];h[IX]], k=S[Z.k;o;o;h[7];o;o;h[11];h[14];h[IX[2:5].+2]], ord=ORDL43)
end
