# Linear problem at (17,29), type Q at the left (NOTES.md).  q (21): c9..c13, k14,x14,k15,x15 | g'(5),nu',x11',x12', k13',x13',k14',x14' (right part in the variable s = 1-t)
@isdefined(left5) || include("left.jl"); @isdefined(U6of) || include("poly16.jl")
"one more stage: U7 (basis in tP_6), Rf (functionals of order 8 so far, columns); needs dim = 8-size(Rf,2)-2 dim U7 free directions; returns nu, new U7, residual"
function addst(U7::AbstractMatrix{S}, Rf, k, x) where S
    m = size(U7,2); V = normcols([shift(JJ(U7),U7,k) shift(TT(U7),U7,x)]); e = S[]
    if m==3; Q = compl([Rf V[:,1:5]]); nu = Q[:,1]; e = S[dot(nu,V[:,6])]; else nu = compl([Rf V])[:,1]; end
    nu, U7*compl(reshape(U7'*nu[1:7],m,1)), e
end
"left part, 15 stages. br = 0: a_13,13 = 0; br = 1: the other branch"
function leftpart(q, br)
    L = br==0 ? left5(q[1:5]) : left5gen(q[1:5]); E8 = hc([evp(x,8) for x in q[1:5]]); Rf = normcols(E8*L.R)
    n14,U2,e14 = addst(L.U,Rf,q[6],q[7]); n15,U1,_ = addst(U2,[Rf n14],q[8],q[9]); (E=[L.e[1];e14], F=[Rf n14 n15], L=L, U3=L.U, U2=U2, U1=U1)
end
function rightpart(p)
    U6 = U6of(gg(p[1:5]),p[6]); b,V,n11,n12 = mid2(U6,p[7],p[8]); Rf = [n11 n12]; n13,V2,e13 = addst(V,Rf,p[9],p[10]); n14,V1,_ = addst(V2,[Rf n13],p[11],p[12])
    (E=[b;e13], F=[Rf n13 n14], U6=U6, V3=V, V2=V2, V1=V1)
end
"join: U8 orthogonal to V8 (16 numbers)"
joinM(L,R) = vec(compl(L.F)'*(sg(8).*compl(R.F)))
function lin17(q, br); L = leftpart(q[1:9],br); R = rightpart(q[10:21]); [L.E;R.E;joinM(L,R)]; end
# Branch 1 in explicit form (NOTES.md): p = t prod(t-c_i), i = 9..13; U(7) = <p,tp,Jp>, stage 14 explicit with free node.  q (8): c9..c13,x14,k15,x15
"equation e of branch 1: the row of order 8 on c9..c12 annihilates Jp, c Jp, J^2p"
function pk(c::AbstractVector{S}) where S; g = S[one(S)]; for x in c; g = mulp(g,[-x,one(S)]); end; tophi(g); end
function leftB(q::AbstractVector{S}) where S
    c = q[1:5]; p = unit(pk(c)); Jp = unit(Jv(p)); A,B = resid(c[1:4],S[one(S)]); t = [dot(evp(x,7),Jp) for x in c]; e = S[dot(unit(A),unit(t[1:4]))]
    o = zero(S); U = [[p;o] unit(Tv(p)) Jp]; p6 = Tv(p)-q[6]*[p;o]; U2 = [unit(p6) Jp]
    U8 = [unit(Tv(p6)) [unit(p6);o] [Jp;o] unit(Tv(Jp)) unit(Jv(Jp))]; F14 = compl(U8)                    # 3 functionals
    n15,U1,_ = addst(U2,F14,q[7],q[8]); (E=e, F=[F14 n15], U3=U, U2=U2, U1=U1, t=t, c=c)
end
lin17B(q) = (L = leftB(q[1:8]); R = rightpart(q[9:20]); [L.E;R.E;joinM(L,R)])
