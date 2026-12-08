# Order 20 with 39 stages, type S' (NOTES.md, Section 6c): linear live system, the analogue of pattern X (patX.jl) with nine coordinates, in terms of nodes.
# z (12) = x1..x4 | y4, y5, y6 | w1, w2, f, y1, y3.   p = t prod(t-x_i) (t-y4)(t-y5)(t-y6), F = Jp, U(8) = <p>, L = U(9) = t prod(t-x_i) P_4 + <F>, W = <p,tp,F>.
# Middle stages from right to left: l_1 = fF-u (explicit), l_2 = F (implicit), l_3 = p (explicit), l_4, l_5, l_6 implicit; t acts on L/W as on polynomials modulo q, so their nodes are the roots of q.
@isdefined(strM) || include("str.jl")
@isdefined(M3of) || include("patX.jl")
"p_4 = p/(t-y4), p_5 = p_4/(t-y5) and the words of p, all divided by |F|; nine coordinates"
function wordsY(u::AbstractVector{S}) where S
    g = polyN([u[1:4];u[7]]); p5 = tophi(g); g = mulp(g,[-u[6],one(S)]); p4 = tophi(g); g = mulp(g,[-u[5],one(S)]); p = tophi(g); F = Jv(p); n = sqrt(sum(abs2,F)); p = p/n; F = F/n
    (p=cut(p,9), tp=cut(Tv(p),9), ttp=Tv(Tv(p))[1:9], F=cut(F,9), tF=Tv(F)[1:9], JF=Jv(F)[1:9], p4=p4/n, p5=p5/n)
end
# order of the factors: p4 above has the roots x, y6, y5; p5 the roots x, y6.
"three equations for the seven nodes u: J p_4 in <p_4>+Y, J p_5 in <p_4,p_5>+Y, Y = <p,tp,t^2p,F,tF,JF>"
function flagY(W)
    Q = compl(orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF))); q(f) = Q'*cut(f,9); j(f) = Q'*cut(Jv(f),9); a = unit(q(W.p4)); C = compl(reshape(a,3,1)); b = unit(C'*q(W.p5)); J4 = j(W.p4); J5 = j(W.p5); c = C'*J5
    (res=[C'*J4/sqrt(sum(abs2,J4));(b[1]*c[2]-b[2]*c[1])/sqrt(sum(abs2,J5))], k4=dot(a,J4)/dot(a,q(W.p4)), k5=dot(b,c)/dot(b,C'*q(W.p5)))
end
rY3(u) = flagY(wordsY(u)).res
"M_3+JM_3+tM_3 has dimension 6 in eight coordinates: 6 numbers, rank 4 (two syzygies of the words of length 3; R l_2 adds one vector)"
function rankY(W, s)
    X = M3of(W,s...); S = eltype(X.M); M = orth(X.M); M8 = M[1:8,:]; JM = normcols(Jmat(S)[1:8,1:9]*M); TM = normcols(Tmat(S)[1:8,1:9]*M); n = compl(orth(hcat(M8,JM))); (res=vec(n'*TM), n=n, M=M, M8=M8, JM=JM, TM=TM, X=X)
end
"node system, rank 3+4 = 7, five parameters; n = V(8) of the right part after 16' (functionals on polynomials in t)"
function resY(z::AbstractVector{S}; full=false) where S
    W = wordsY(z[1:7]); A = flagY(W); B = rankY(W,z[8:12]); r = S[A.res;B.res]; full ? (res=r, W=W, A=A, B=B, n=B.n, X=B.X) : r
end
nodesY(z) = [0;1;z[1:7];z[11];z[12]+(1+z[10])*(z[8]+z[10]*z[9]);z[12]]
"first functional of V2: phi(t^k p) = y3^k, zero on all words of p with a factor J.  Nine vectors in eight coordinates: two equations for u (7) and y3.  a (8) = u | y3: five equations"
function rY5(a::AbstractVector{S}) where S
    W = wordsY(a[1:7]); p = W.p[1:8]; y = a[8]; v = Tv(p)-y*[p;zero(S)]; tv = Tv(v); F = W.F; tF = Tv(F); JF = Jv(F); A = hc([unit(x[1:8]) for x in (F,tF,JF,v,tv,Tv(tF),Tv(JF),Tv(tv),Jv(JF))]); n = compl(A[:,1:7])[:,1]; S[flagY(W).res;dot(n,A[:,8]);dot(n,A[:,9])]
end
