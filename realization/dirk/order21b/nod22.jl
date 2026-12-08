# nod22.jl : order 22 with 47 stages, node system (NOTES.md, Section 4).  Left end S'' (five live nodes x), right rows of order 10: 17'..20', M_4 = <their polynomials in t> (10 x 4), six middle stages l_1..l_6 as for 43 stages.
# u (13) = x1..x5 | y4, y5, y6 | w1, w2, f, y1, y3.   M_3 in ten coordinates; M_3+JM_3+tM_3 has dimension 7 in nine coordinates (two equations); n (9 x 2) = its annihilator; M_4 = annihilator of n, nJ, nt (contains M_3); then the flag (three equations).
@isdefined(rZ5) || include("pat43.jl")
function words22(u::AbstractVector{S}) where S
    g = polyN([u[1:5];u[8]]); p5 = tophi(g); g = mulp(g,[-u[7],one(S)]); p4 = tophi(g); g = mulp(g,[-u[6],one(S)]); p = tophi(g); F = Jv(p); n = sqrt(sum(abs2,F)); p = p/n; F = F/n; tp = Tv(p)
    (p=cut(p,10), tp=cut(tp,10), ttp=Tv(tp)[1:10], F=cut(F,10), tF=Tv(F)[1:10], JF=Jv(F)[1:10], p4=p4/n, p5=p5/n)
end
"Y = <p,tp,t^2p,F,tF,JF,g>: J p_4 in <p_4>+Y, J p_5 in <p_4,p_5>+Y (three equations)"
function flag22(W, g)
    Q = compl(orth(hcat(W.p,W.tp,W.ttp,W.F,W.tF,W.JF,g))); q(f) = Q'*cut(f,10); j(f) = Q'*cut(Jv(f),10); a = unit(q(W.p4)); C = compl(reshape(a,3,1)); b = unit(C'*q(W.p5)); J4 = j(W.p4); J5 = j(W.p5); c = C'*J5
    (res=[C'*J4/sqrt(sum(abs2,J4));(b[1]*c[2]-b[2]*c[1])/sqrt(sum(abs2,J5))], k4=dot(a,J4)/dot(a,q(W.p4)), k5=dot(b,c)/dot(b,C'*q(W.p5)))
end
const MIX = Matrix(qr([sin(1.9i*j+.5i+.3j) for i in 1:3, j in 1:3]).Q)
"M_4 (orthonormal) from n (9 x 2)"
M4ofn(n::AbstractMatrix{S}) where S = compl(normcols(hcat([n;zeros(S,1,2)],Jmat(S)[1:9,1:10]'*n,Tmat(S)[1:9,1:10]'*n)))
function rank22(W, s)
    X = M3of(W,s...); S = eltype(X.M); M = orth(X.M); JM = normcols(Jmat(S)[1:9,1:10]*M); TM = normcols(Tmat(S)[1:9,1:10]*M)*MIX; n = compl(orth(hcat(M[1:9,:],JM,TM[:,1]))); M4 = M4ofn(n); (res=vec(n'*TM[:,2:3]), n=n, M3=M, M4=M4, g=M4*compl(M4'*M)[:,1], X=X)
end
"seven numbers, rank 5"
function res22(u::AbstractVector{S}; full=false) where S
    W = words22(u[1:8]); B = rank22(W,u[9:13]); A = flag22(W,B.g); r = S[A.res;B.res]; full ? (res=r, W=W, A=A, B=B, n=B.n, X=B.X) : r
end
const RN22 = 5                 # 8 parameters
nodu(u) = [0;1;u[1:8];u[12];u[13]+(1+u[11])*(u[9]+u[11]*u[10]);u[13]]
