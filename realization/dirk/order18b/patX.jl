# Pattern X of NOTES.md, Section 4: the linear problem (18,32), type S, in 11 unknowns and 7 equations.
# v = x1..x4 | a, b (q = t^2 + a t + b) | w1, w2, f, y1, y3.   Vectors: coordinates of base.jl, truncated ("mod 8": first 8).
@isdefined(leftL) || include("lin18.jl")
tmul(v::AbstractVector{S}) where S = Tv(v); cut(v,n) = length(v)>=n ? v[1:n] : pad(v,n)
"p, tp, t^2p, F, tF, JF mod 8; scaled so that |F| = 1 (p and F keep F = Jp)"
function words(x::AbstractVector{S}, q) where S
    p = tophi(mulp(polyN(x),q)); F = Jv(p); n = sqrt(sum(abs2,F)); p = p/n; F = F/n; (p=pad(p,8), tp=Tv(p), ttp=Tv(Tv(p))[1:8], F=F, tF=Tv(F)[1:8], JF=Jv(F)[1:8])
end
"M_3 = <JF - w, tF - y1 F - r, tu - y1 u - f r>, u = (t-y3)p, w = w1 F + w2 u, r = (1+f) w + (y3-y1) F"
function M3of(W, w1, w2, f, y1, y3)
    u = W.tp-y3*W.p; tu = W.ttp-y3*W.tp; w = w1*W.F+w2*u; r = (1+f)*w+(y3-y1)*W.F; (M=hcat(W.JF-w, W.tF-y1*W.F-r, tu-y1*u-f*r), u=u, w=w, r=r, k2=w1+f*w2, y2=y3+(1+f)*(w1+f*w2))
end
function datX(v::AbstractVector{S}) where S
    x = v[1:4]; W = words(x,S[v[6],v[5],one(S)]); X = M3of(W,v[7:11]...); M = orth(X.M); M7 = M[1:7,:]; J7 = Jmat(S)[1:7,1:8]*M; T7 = Tmat(S)[1:7,1:8]*M
    Y = orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF)); Qy = compl(Y); Nn = polyN(x); o = zero(S); e = one(S); h(i) = unit(pad(tophi(mulp(Nn, S[j==i ? e : o for j in 0:i])),8)); La = hcat(h(0),h(3),h(1),h(2)); G = Qy'*La; Lb = La*compl(G')           # part of L in Y (not used further)
    # L/W: complement of W in L
    L = leftL(x,S[v[6],v[5],one(S)]).L; W3 = orth(hcat(W.p,W.tp,W.F)); R = L*compl(L'*W3); b = Qy'*R; j = (Qy'*(Jmat(S)[1:8,1:8]*R))*inv2(b); m = (Qy'*(Tmat(S)[1:8,1:8]*R))*inv2(b)
    (W=W, X=X, M=M, M7=M7, J7=J7, T7=T7, j=j, m=m, b=b, R=R, Qy=Qy, L=L)
end
inv2(b) = [b[2,2] -b[1,2]; -b[2,1] b[1,1]]/(b[1,1]*b[2,2]-b[1,2]*b[2,1])
function resX(v::AbstractVector{S}) where S
    D = datX(v); JN = normcols(D.J7); TN = normcols(D.T7); Q = compl(orth(hcat(D.M7,JN[:,1],JN[:,2]))); c = D.m*D.j-D.j*D.m; n = sum(abs2,D.j)*sum(abs2,D.m)
    [vec(Q'*JN[:,3]); vec(Q'*TN); (c[1,1]*c[2,2]-c[1,2]*c[2,1])/n]
end
