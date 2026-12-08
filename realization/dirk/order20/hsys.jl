# Order 20, 40 stages: node system for the pattern in which the third middle stage from the right, l_3, is explicit (NOTES.md, Section 6b).
# v spans V(8) of the right part; phi(f) = int f(t) v(1-t) dt = n . (first eight coordinates of f).  h = t prod(t-x_i) prod_{j=3,4,5}(t-y_j) = p_2.
# u (7) = x1..x4 | y3, y4, y5.   Five equations: two for the existence of v, phi(J p_3) = phi(J^2 p_3) = 0, one for p_4.
@isdefined(v20b) || include("vis.jl")
"p_5, p_4, p_3, p_2 = h in phi coordinates (not normalized) from the roots"
function ph(u); g = polyN(u[1:4]); P = [tophi(g)]; for y in (u[7],u[6],u[5]); g = mulp(g,[-y,one(eltype(u))]); push!(P,tophi(g)); end; P; end
"nine vectors that n must annihilate"
function words9(h)
    a1 = Tv(h); a2 = Tv(a1); b0 = Jv(h); b1 = Tv(b0); c0 = Jv(b0); hc([unit(w[1:8]) for w in (h,a1,a2,b0,b1,c0,Tv(a2),Tv(b1)-Tv(c0),Tv(c0)-2Jv(c0))])
end
function dath(u::AbstractVector{S}) where S
    P = ph(u); W = words9(P[4]); n = compl(W[:,1:7])[:,1]; f(w) = dot(n,w[1:8]) ; f(w,m) = (k = min(8,length(w)); sum(n[i]*w[i] for i in 1:k))
    p5,p4,p3,h = P; s = 1/sqrt(sum(abs2,p4)); q(w) = s*f(w,8); J4 = Jv(p4); J3 = Jv(p3); J5 = Jv(p5)
    (n=n, e=[dot(n,W[:,8]),dot(n,W[:,9])], P4=q(p4), P3=q(p3), K1=q(J4), K2=q(Jv(J4)), L1=q(J3), L2=q(Jv(J3)), P=P, W=W, P5=q(p5), M1=q(J5), M2=q(Jv(J5)))
end
function fh(u)
    D = dath(u); d = u[6]-u[5]; a = sqrt(D.P3^2+D.L1^2+D.L2^2); b = D.K1^2+D.K2^2+D.P3^2+D.P4^2
    [D.e;D.L1/a;D.L2/a;(d*(D.K1^2-D.K2*D.P4)+D.K2*(D.K1-D.P3))/b]
end
"a44, a43, a55, a54, a53 on W = <v,sv,Jv>"
function abc(u)
    D = dath(u); a44 = D.K2/D.K1; a43 = (D.K1-a44*D.P4)/D.P3; y3,y4,y5 = u[5:7]
    # row 5: values on v, tv, J v of p5, p4, p3 and of J p5
    tv(P,Q,y) = P+y*Q; col(P,TP,JP) = [P,TP,JP]; c5 = col(D.P5,tv(D.P4,D.P5,y5),D.M1); c4 = col(D.P4,tv(D.P3,D.P4,y4),D.K1); c3 = col(D.P3,y3*D.P3,D.L1)
    r = col(D.M1,D.K1+y5*D.M1+D.M2,D.M2); (a44,a43,([c5 c4 c3]\r)...)
end
