# Live system (20,40), pattern with l_3 explicit: z (27) = u (7: x1..x4,y3,y4,y5, hsys.jl) | y2 | w (19: right end, right.jl; 14', 15' explicit, 16', 17' implicit)
# Equations: fh(u) = 0 (5) | E (4) | V(8) of the right part = <v> (7) | (t-y1)p_1 in M and J p_1 in <p_1>+M for p_1 = (t-y2)h (2).  Rank 18 by count.
@isdefined(fh) || include("hsys.jl"); @isdefined(eig2) || include("fullS.jl"); @isdefined(tang) || include("walk.jl")
fit(v, n) = length(v)>=n ? v[1:n] : [v;zeros(eltype(v),n-length(v))]
const RIGHT = Ref{Any}(right17)
"V(8) of the right part"
v8(R) = compl(hc([unit(a[1:8]) for a in [[R.R.P[:,1],R.R.P[:,2],R.n13];R.N9]]))[:,1]
"residuals of the join: 8 (rank 7) and 2; also y1, a11, a22, a21"
function join20(D, u, y2, R)
    S = promote_type(eltype(D.n),typeof(y2),eltype(R.N9[1])); sv = sg(8).*D.n; vr = v8(R); r = S[(sv-vr*dot(vr,sv))[i] for i in 1:8]          # 8 numbers, rank 7, independent of the signs of the functionals
    Vb = sg(9).*compl(hc(R.N9)); h = D.P[4]; s = 1/sqrt(sum(abs2,h)); q(f) = s*(Vb'*fit(f,9)); t1 = Tv(h); A = hcat(q(h),q(t1)); G = lsq(A,hcat(q(Tv(t1)),q(Jv(h)),q(Jv(t1))))
    g0,g1 = G[:,1]; d0,d1 = G[:,2]; e0,e1 = G[:,3]; y1 = g1-y2; a11 = e1-y2*d1                                    # t: h -> th -> g0 h + g1 th;  p_1 = th - y2 h
    (res=S[r;y2^2-g1*y2-g0;(e0-y2*d0)+y2*a11], y1=y1, a11=a11, a22=d0+d1*y2, a21=d1, disc=g1^2+4g0, g=(g0,g1), Vb=Vb, A=A)
end
function lin20(z)
    u = z[1:7]; D = dath(u); R = RIGHT[](z[9:end]); X = join20(D,u,z[8],R); (res=[fh(u);R.E;X.res], D=D, R=R, X=X)
end
f20(z) = lin20(z).res
const NZ20 = 27; const RK20 = 18
"nodes of 1'..17' in the variable t"
function rnodes(R, w); M = R.R.M2; t = (M[1,1]+M[2,2])/2; d = t^2-(M[1,1]*M[2,2]-M[1,2]*M[2,1]); (d, 1 .-[R.x;t+sqrt(max(d,0.));t-sqrt(max(d,0.));w[12:14];w[16];w[18]]); end
