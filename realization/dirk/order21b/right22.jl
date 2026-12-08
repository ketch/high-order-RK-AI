# right22.jl : right end 1'..20' for order 22 with 47 stages (variable s = 1-t), and the live linear system.
# v (22) = w (14: 1'..15') | k16, x16 | x17, x18 | k19, x19 | k20, x20.  17', 18' explicit, order 10: their functionals are eigenvectors of a 4 x 4 pencil given by U2 = V(8) after 16' (NOTES.md).
@isdefined(res22) || include("nod22.jl")
const BD = [sin(1.3i*j+.7i+.2) for i in 1:11, j in 1:2]
"functional n (10) with n(f) = 0 for the ten columns f of A (10 x 10); bordered system, second value = 0 at a solution"
function bord(A::AbstractMatrix{S}) where S
    b = BD[1:10,1]/2.2; c = BD[1:10,2]/2.2; M = [Matrix(A') b;c' zero(S)]; r = zeros(S,11,1); r[11] = one(S); u = lsq(M,r); n = u[1:10]; a = sqrt(sum(abs2,n)); n/a, u[11]/a
end
"eigenvector: J V6 (6) and (s-x)H (4), V6 = JU2+H"
function expl(V6, JU::AbstractMatrix{S}, x) where S; H = V6*compl(V6'*normcols(JU)); bord(hcat(normcols(JJ(V6)),normcols(shift(TT(H),H,x)))); end
function right20(v::AbstractVector{S}; k3=S(.1), k4=S(.15)) where S
    o = zero(S); R = right17([v[1:16];o;o;o];up=16,k3=k3,k4=k4); r8 = [R.R.P[:,1],R.R.P[:,2],R.n13]; U2 = ker([r8;R.N9],8); V6 = ker(R.N9,9); JU = JJ(U2); n17,e17 = expl(V6,JU,v[17]); n18,e18 = expl(V6,JU,v[18]); N = [n17,n18]
    V4 = ker([R.N9;N],9); A = hcat(N[1],N[2],normcols(shift(JJ(V4),V4,v[19])),normcols(shift(TT(V4),V4,v[20]))); n19,e19 = bord(A); push!(N,n19); V3 = ker([R.N9;N],9); push!(N,compl(hcat(N...,normcols(shift(JJ(V3),V3,v[21])),normcols(shift(TT(V3),V3,v[22]))))[:,1])
    (R=R, E=R.E, e=S[e17,e18,e19], N10=N, U2=U2, V6=V6)
end
"pencil for 17', 18': the eigenvalues x"
function pencil(v); R = right17([v[1:16];0.;0.;0.];up=16); U2 = ker([R.R.P[:,1],R.R.P[:,2],R.n13,R.N9...],8); V6 = ker(R.N9,9); K = compl(normcols(JJ(V6))); H = V6*compl(V6'*normcols(JJ(U2))); eigvals(K'*TT(H),K'*[H;zeros(1,4)]); end
"u (13) = x (5) | y4,y5,y6 | w1,w2,f,y1,y3.  M_3 in M_4 = <17'..20'> (18 numbers; part = 1: only the two conditions of l_1 = fF-u) and the flag for l_4, l_5, l_6 (3)"
function joinR(u::AbstractVector{S}, N10; part=3, full=false) where S
    W = words22(u[1:8]); X = M3of(W,u[9:13]...); M4 = hc([sg(10).*n for n in N10]); C = compl(M4); M4 = orth(M4); r = part==1 ? (l = u[11]*W.F-X.u; tl = u[11]*W.tF-(W.ttp-u[13]*W.tp); Jl = (1+u[11])*W.JF-W.tF+u[13]*W.F; S[C'*(tl-u[12]*l);C'*Jl]) : vec(C'*X.M)
    part<3 && return r; g = M4*compl(M4'*orth(X.M))[:,1]; A = flag22(W,g); full ? (res=S[r;A.res], W=W, X=X, A=A, M4=M4) : S[r;A.res]
end
"Q (35) = u (13) | v (22)"
F22(Q) = (R = right20(Q[14:35]); [R.E;R.e;joinR(Q[1:13],R.N10)])
