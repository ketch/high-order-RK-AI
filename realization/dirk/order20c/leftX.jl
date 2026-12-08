# Left end of type T'' for order 22 (NOTES.md, Section 7): 16 stages of weight 0 (2..10 of leftT.jl; 11..13 of order 8; 14..17 of order 9, as the stages 11'..17' of right17), F_10 = K^Z, then five live stages 18..22 of order 10, functionals = evaluations at x_1..x_5.
# h (25) = g (6) | k13,x13 | x14 | x15 | k16,x16 | k17,x17,s17 | x_1..x_5 | a_1..a_5
@isdefined(right17) || include("right.jl"); @isdefined(gp) || include("leftT.jl")
function zeroX(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S; p = gp(h[1:6];k3=k3,k4=k4); right17([p[1:2];p[5:12];h[7:15]];k3=k3,k4=k4); end
"E (4) and 5+4+3+2+1 numbers (up: number of live stages)"
function resX5(h::AbstractVector{S}; up=5) where S
    R = zeroX(h); rows = copy(R.N9); out = copy(R.E); for j in 1:up; U = ker(rows,9); e = evp(h[15+j],10); e /= sqrt(sum(abs2,e)); out = [out;shift(JJ(U),U,h[20+j])'*e]; push!(rows,e[1:9]); end; out
end
nodesX(h) = (R = zeroX(h); M = R.R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (d,[R.x;t+sqrt(max(d,0));t-sqrt(max(d,0));h[8];h[9];h[10];h[12];h[14];h[16:20]]))
const ORDLX = [99,2,3,4,5,5,6,6,7,7,8,8,8,9,9,9,9,10,10,10,10,10]
function leftpartX(h::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    R = zeroX(h;k3=k3,k4=k4); o = zero(S); e1,q1 = eig2(R.R.M2,1); e2,q2 = eig2(R.R.M2,-1); (nu=[R.nu;[R.R.P*q1];[R.R.P*q2];[R.n13];R.N9;[unit(evp(x,10)) for x in h[16:20]]], x=S[R.x;e1;e2;h[8];h[9];h[10];h[12];h[14];h[16:20]], k=S[R.k;o;o;h[7];o;o;h[11];h[13];h[21:25]], ord=ORDLX)
end
