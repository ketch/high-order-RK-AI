# left43r.jl : left end of type S'' with the ill-conditioned unknowns eliminated (NOTES.md, Section 3).  The functions up to next are those of tmp/sa.jl.
@isdefined(FJ43) || include("joint43.jl")
evm(M, x) = M'*evp(x,size(M,1))
"stages 1..15 given by V = V(8) (8 x 3).  q = (x1,x2).  u in V with u(x1) = (Ju)(x1) = 0, H = Ju.  Equations: H(x2) = 0 and compatibility of (k16, beta).  Returns all data of stage 16 and live stages 1, 2"
function eqS(q::AbstractVector{S}, V) where S
    x1,x2 = q; J1 = JJ(V); J2 = JJ(J1); T1 = TT(V); a = evm(V,x1); b = evm(J1,x1); u = S[a[2]*b[3]-a[3]*b[2],a[3]*b[1]-a[1]*b[3],a[1]*b[2]-a[2]*b[1]]; u = unit(u)
    H2 = dot(evm(J1,x2),u); s2 = dot(evm(J2,x2),u)/dot(evm(J2,x1),u); C = compl(reshape(u,3,1)); n0(M) = (JM = JJ(M); C'*(evm(JM,x2)-s2*evm(JM,x1))); A = n0(V); Bb = C'*a; Cc = n0(J1); D = C'*b; G = n0(T1)
    be = (G[1]*A[2]-G[2]*A[1])/(G[1]*Bb[2]+x1*Bb[1]*A[2]-G[2]*Bb[1]-x1*Bb[2]*A[1]); n = A-be*Bb; c = Cc-be*D; g = G-be*x1*Bb; m = n[1]^2+n[2]^2
    f2 = (c[1]*n[2]-c[2]*n[1])/(sqrt(sum(abs2,c)*m)+1e-300); (f=S[H2/(x2^2*(x2-x1)^2*sqrt(sum(abs2,evp(x2,4)))),f2], s2=s2, be=be, k16=dot(c,n)/m, x16=dot(g,n)/m, w=[-n[2],n[1]]/sqrt(m), C=C, V=V, b=b, a=a)
end
"V(8) after stage 15 and the rows 14, 15 for given x14, x15 (h0: first eight numbers)"
V15(h0, a) = (S = eltype(a); Z = zero43([S.(h0);a;zeros(S,16)];up=15); (ker([r8of(Z);Z.N9],8),Z.N9))
"live stage 3: v (5) = x1,x2,x3,x14,x15; four equations: eqS and rank 2 of [(Jf)(x1) f(x3) (Jf)(x3)], f in U(9) after stage 18, trivial zeros divided out"
function eq3(v::AbstractVector{S}, h0) where S
    V,N9 = V15(h0,v[4:5]); D = eqS(v[1:2],V); x1,x2,x3 = v; n2 = evp(x2,10)-D.s2*evp(x1,10); U = ker([N9;[unit(evp(x1,9)),unit(n2[1:9]),unit(compJ(n2))]],9); JU = JJ(U); P = compl(hcat(unit(evm(JU,x1)),unit(evm(U,x3)))); r = P'*evm(JU,x3); d = one(S); for y in (zero(S),x1,x2); d *= ((x3-y)^2+1e-12)/(1+(x3-y)^2); end; S[D.f;r/(d*sqrt(d))]
end
function next(h, m)           # candidates for live stage m (m = 3,4,5): matrix [(Jf)(x1) f(x) | (Jf)(x)], f in U(9)
    Z = zero43([h;zeros(26-length(h))]); U = ker([Z.N9;[unit(evp(x,9)) for x in h[IX[1:m-1]]]],9); JU = JJ(U); a = evm(JU,h[13]); x->(M = [a evm(U,x) evm(JU,x)])
end

"""L (10) = g (6), k13, x13, x14, x15;  d (8) = x (5) | q0,q1,q2.  Twelve numbers, rank 11: E (4, rank 3) | eqS (2) | live stage 3 (2) | live stage 4 (1) | p = t prod(t-x_i) q lies in U(9): rows 14, 15 and s_2 = F(x_2)/F(x_1) (3)"""
function resL(L::AbstractVector{S}, d; full=false) where S
    x = d[1:5]; Z = zero43([L;zeros(S,16)];up=15); V = ker([r8of(Z);Z.N9],8); D = eqS(x[1:2],V); x1,x2 = x; n2 = evp(x2,10)-D.s2*evp(x1,10); U = ker([Z.N9;[unit(evp(x1,9)),unit(n2[1:9]),unit(compJ(n2))]],9); out = S[Z.E;D.f]
    for j in 3:4; JU = JJ(U); P = compl(hcat(unit(evm(JU,x1)),unit(evm(U,x[j])))); r = P'*evm(JU,x[j]); t = one(S); for y in [zero(S);x[1:j-1]]; t *= ((x[j]-y)^2+1e-12)/(1+(x[j]-y)^2); end; out = [out;r/(t*sqrt(t))]; j==3 && (U = U*compl(reshape(evm(U,x[3]),4,1))); end
    p = unit(tophi(mulp(polyN(x),S[d[6:8];one(S)]))); F = Jv(p); a = dot(evp(x1,10),F); b = dot(evp(x2,10),F); out = [out;dot(Z.N9[1],p);dot(Z.N9[2],p);(b-D.s2*a)/sqrt(a^2+b^2)]; full ? (res=out, D=D) : out
end
"h (26) from a zero"
function hofL(L, d); D = resL(L,d;full=true).D; g = D.C*D.w; h = [L;D.k16;D.x16;d[1];dot(D.b,g)/dot(D.a,g);d[2];D.s2;0.]; for m in 3:5; M = next(h,m)(d[m]); c = M[:,1:2]\M[:,3]; h = [h;d[m];c]; end; h; end
"u (37) = z (13) | w (14) | L (10); rank 21+11 = 32, five parameters (k3', k4' are not included)"
Fr43(u, de) = [f43([u[1:27];u[1]*0+.1;u[1]*0+.15]);resL(u[28:37],dof(u[1:27])+de)]
const RR43 = 32
