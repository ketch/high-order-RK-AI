# Branch 0 (a_13,13 = 0), stage 14 with (k14,x14) on the curve det = 0, stage 15 explicit.  q (14): c9..c13,k14,x14,x15 | r (6)
@isdefined(x2mat) || include("x3.jl"); @isdefined(proj) || include("walk.jl")
function left0(q::AbstractVector{S}) where S
    L = left5(q[1:5]); Rf = normcols(hc([evp(x,8) for x in q[1:5]])*L.R); n14,U2,e14 = addst(L.U,Rf,q[6],q[7]); n15,U1,_ = addst(U2,[Rf n14],zero(S),q[8])
    (E=[L.e[1];e14], U8=compl([Rf n14 n15]), U1=U1, U2=U2, L=L, Rf=Rf, n14=n14, n15=n15)
end
function x2(L, R, ::Type{S}) where S
    U = L.U8; Q = U*compl(orth(U'*(sg(8).*R.P))); G = [R.V;zeros(S,1,3)]'*(sg(8).*Q); GJ = JJ(R.V)'*(sg(8).*Q); Gs = TT(R.V)'*(sg(8).*Q); a = compl(G)[:,1]; W = inv(G'*G)*G'
    (L=L, R=R, A=W*GJ, C=W*Gs, v=R.V*a, va=GJ'*a, vs=Gs'*a, Q=Q, G=G)
end
s40(q) = (L = left0(q[1:8]); R = right12(q[9:14]); [L.E;vec(compl(L.U8)'*(sg(8).*R.P))])
x20(q::AbstractVector{S}) where S = x2(left0(q[1:8]),right12(q[9:14]),S)
dA0(q) = (A = x20(q).A; [20*(A[1,1]*A[2,2]-A[1,2]*A[2,1])])
