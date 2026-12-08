# fam22.jl : the 10-parameter family of joint zeros (order 22, 47 stages, linear problems) in better coordinates than FJ47 (full47.jl):
# z (45) = v (31, vl22.jl: nodes, right end 16'..20' backwards, left end) | e (10: 1'..10') | k13', x13' | k3', k4'.   Rank 24+2+9 = 35.
@isdefined(FJ47) || include("full47.jl"); @isdefined(ends13) || include("down22.jl")
const C13 = Ref(zeros(7)); const SCZ = Ref(ones(1)); const RZ = 35
function Fz0(z::AbstractVector{S}; full=false) where S
    v = z[1:31]; P = Fp(v[1:21];full=true); r2 = resL(v[22:31],dof(v[1:13])); K = critV(P.P.V38); X = orth(hcat(up1(K.U),P.P.V38)); f,r13 = stepf(K.U,X,z[42],z[43],C13[]); U = critn(orth(hcat(K.U,f))).U; E,nu,_ = genE3(z[32:41]); Ue = ker(nu[7:10],6); r = S[P.res;r2;r13;E;vec(U-Ue*(Ue'*U))]; full ? (res=r, K=K, f=f) : r
end
Fz(z) = SCZ[].*Fz0(z)
const BLZ = [BLK;[98:113];[i:i for i in 114:116];[117:128]]
"normalization vectors and row scaling at z"
function setz!(z0); z = Float64.(z0); setref!(z); SCZ[] = ones(1); C13[] = unit(sin.(1.7(1:7).+.3)); for _ in 1:2; D = Fz0(z;full=true); C13[] = unit(D.f-D.K.U*(D.K.U'*D.f)); end; J = ForwardDiff.jacobian(Fz0,z); s = zeros(size(J,1)); for b in BLZ; s[b] .= 1/maximum(norm(J[i,:]) for i in b); end; SCZ[] = s; nothing; end
"input of live47"
function qofz(z::AbstractVector{S}) where S; x = eig2m(Fz0(z;full=true).K.m); S[z[1:13];z[32:43];x;z[20];z[21];z[18];z[19];z[16];z[17];z[14];z[15];z[44];z[45]]; end
"from and to w (53, full47.jl)"
zofw(w) = [w[1:13];w[[34,35,32,33,30,31,28,29]];w[38:47];w[14:23];w[24:25];w[36:37]]
function hofL2(L, d); D = resL(L,d;full=true).D; g = D.C*D.w; h = [L;D.k16;D.x16;d[1];dot(D.b,g)/dot(D.a,g);d[2];D.s2;zero(d[1])]; for m in 3:5; Z = zero43([h;zeros(eltype(h),26-length(h))]); U = ker([Z.N9;[unit(evp(x,9)) for x in h[IX[1:m-1]]]],9); JU = JJ(U); c = lsqv(hcat(evm(JU,h[13]),evm(U,d[m])),evm(JU,d[m])); h = [h;d[m];c]; end; h; end
wofz(z) = [qofz(z);lofh43(hofL2(z[22:31],dof(z[1:13])),1)]
"left end: discriminant of 11, 12, nodes 1..21"
function leftz(z); L = z[22:31]; Z = zero43([L;zeros(eltype(z),16)];up=15); M = Z.R.M2; d = disc2(M); t = (M[1,1]+M[2,2])/2; r = sqrt(max(d,zero(d))); (d,[Z.x;t+r;t-r;L[8];L[9];L[10];resL(L,dof(z[1:13]);full=true).D.x16;z[1:5]]); end
