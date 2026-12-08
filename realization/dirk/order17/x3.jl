# Middle block for branch 1: left part with 14 stages (c9..c14), right end with 12 stages; X = U8(14)/P0 has dimension 3 (stages 15, 16, 17).
@isdefined(leftB) || include("lin17.jl")
"orthonormal basis of the span (Gram-Schmidt, twice)"
function orth(A::AbstractMatrix{S}) where S; Q = Vector{S}[]; for c in 1:size(A,2); v = unit(A[:,c]); for _ in 1:2, b in Q; v -= dot(v,b)*b; end; push!(Q,unit(v)); end; hc(Q); end
function left14(q::AbstractVector{S}) where S
    c = q[1:5]; p = unit(pk(c)); Jp = unit(Jv(p)); A,B = resid(c[1:4],S[one(S)]); t = [dot(evp(x,7),Jp) for x in c]; o = zero(S)
    p6 = Tv(p)-q[6]*[p;o]; (E=S[dot(unit(A),unit(t[1:4]))], U2=[unit(p6) Jp], U8=orth([unit(Tv(p6)) [unit(p6);o] [Jp;o] unit(Tv(Jp)) unit(Jv(Jp))]), p=p, t=t)
end
"right end with 12 stages from r = (g'(5),nu'): P = functionals of 11', 12' (span), V = V(7); M2: 2 x 2 matrix whose eigenvalues are the nodes x11', x12'"
function right12(r::AbstractVector{S}) where S
    U6 = U6of(gg(r[1:5]),r[6]); U7 = span5(U6); K3 = compl(normcols(JJ(U7))); a = TT(U7)'*K3; b = [U7;zeros(S,1,5)]'*K3; M = lsq(b,a); Mo = tab(basetype(S))[5]; d = unit(K3'*Mo[1,1:8])     # f'(0): coefficient of t
    D = compl(reshape(d,3,1)); Q = orth(M*D); P = K3*Q; M2 = Q'*M*Q; V = U7*compl(normcols(U7'*P[1:7,:])); (P=P, V=V, M2=M2, U7=U7, er=norm(b*M-a)+norm(M*d))
end
s1(q) = (L = left14(q[1:6]); R = right12(q[7:12]); [L.E;vec(compl(L.U8)'*(sg(8).*R.P))])
function xmat(q); L = left14(q[1:6]); R = right12(q[7:12]); U = L.U8; G = [R.V;zeros(eltype(q),1,3)]'*(sg(8).*U); GJ = JJ(R.V)'*(sg(8).*U); Gs = TT(R.V)'*(sg(8).*U); W = G'*inv(G*G'); A = GJ*W; C = Gs*W; A, C, norm(GJ-A*G)+norm(Gs-C*G), G, R; end
"s1 and the second and third coefficient of the characteristic polynomial of A (relative): two eigenvalues 0"
function charA(A); s = (A[1,1]*A[2,2]-A[1,2]*A[2,1])+(A[1,1]*A[3,3]-A[1,3]*A[3,1])+(A[2,2]*A[3,3]-A[2,3]*A[3,2]); d = A[1,1]*(A[2,2]*A[3,3]-A[2,3]*A[3,2])-A[1,2]*(A[2,1]*A[3,3]-A[2,3]*A[3,1])+A[1,3]*(A[2,1]*A[3,2]-A[2,2]*A[3,1]); A[1,1]+A[2,2]+A[3,3], s, d; end
function s2(q); L = left14(q[1:6]); R = right12(q[7:12]); U = L.U8; G = [R.V;zeros(eltype(q),1,3)]'*(sg(8).*U); GJ = JJ(R.V)'*(sg(8).*U); W = G'*inv(G*G'); A = GJ*W; t,s,d = charA(A); [L.E;vec(compl(L.U8)'*(sg(8).*R.P));20s;200d]; end
minors(A) = [A[a,c]*A[b,d]-A[a,d]*A[b,c] for (a,b) in ((1,2),(1,3),(2,3)) for (c,d) in ((1,2),(1,3),(2,3))]
"type II: A has rank 1 on X (stages 15, 16 explicit, uncoupled, distinct nodes)"
function s3(q); L = left14(q[1:6]); R = right12(q[7:12]); U = L.U8; G = [R.V;zeros(eltype(q),1,3)]'*(sg(8).*U); GJ = JJ(R.V)'*(sg(8).*U); W = G'*inv(G*G'); A = GJ*W; [L.E;vec(compl(L.U8)'*(sg(8).*R.P));50minors(A)]; end
"branch 1 with explicit stages 14, 15 and distinct nodes: U8(15) = <p7,F,tF,JF>, F = Jp, p7 = t prod (t-c_i), i = 9..15.  q (13): c9..c15 | r"
function left15(q::AbstractVector{S}) where S
    c = q[1:5]; p = unit(pk(c)); F = unit(Jv(p)); A,B = resid(c[1:4],S[one(S)]); t = [dot(evp(x,7),F) for x in c]
    (E=S[dot(unit(A),unit(t[1:4]))], F=F, U8=orth([[F;zero(S)] unit(Tv(F)) unit(Jv(F)) unit(pk(q[1:7]))]), t=t)
end
s4(q) = (L = left15(q[1:7]); R = right12(q[8:13]); [L.E;vec(compl(L.U8)'*(sg(8).*R.P))])
"v in V(7), orthogonal to U8(15); values B(Jv,U8), B(sv,U8)"
function vcond(q); L = left15(q[1:7]); R = right12(q[8:13]); G = [R.V;zeros(eltype(q),1,3)]'*(sg(8).*L.U8); F = svd(G'); a = F.V[:,3]; v = R.V*a; F.S, [vec(Jv(v)'*(sg(8).*L.U8)); vec(Tv(v)'*(sg(8).*L.U8))]; end
"2 x 2 matrices A, C (variable s) on X2 = U8(15)/P0 (stages 16, 17), for points with B(Jv,.) = B(sv,.) = 0; v from a smooth formula"
function x2mat(q::AbstractVector{S}) where S
    L = left15(q[1:7]); R = right12(q[8:13]); U = L.U8; Q = U*compl(orth(U'*(sg(8).*R.P)))                      # complement of P0 in U8(15)
    G = [R.V;zeros(S,1,3)]'*(sg(8).*Q); GJ = JJ(R.V)'*(sg(8).*Q); Gs = TT(R.V)'*(sg(8).*Q); a = compl(G)[:,1]; W = inv(G'*G)*G'         # G: 3 x 2; a: v = V a
    (L=L, R=R, A=W*GJ, C=W*Gs, v=R.V*a, va=GJ'*a, vs=Gs'*a, Q=Q, G=G)                                             # A = G^+ GJ acts on coordinates in Q
end
cm(A,C) = (M = A*C-C*A; M[1,1]*M[2,2]-M[1,2]*M[2,1])
"linear problem, branch 1 (10 equations, 13 unknowns): s4 and det A = 0 on X2 (relative to the trace).  Valid on the component with B(Jv,.) = B(sv,.) = 0"
function s5(q); X = x2mat(q); A = X.A; [X.L.E;vec(compl(X.L.U8)'*(sg(8).*X.R.P));20*(A[1,1]*A[2,2]-A[1,2]*A[2,1])]; end
