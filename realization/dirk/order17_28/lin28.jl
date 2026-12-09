# Linear problem at (17,28): both halves have 14 stages (general end).  p (12): g (5), nu, x11, x12, k13, x13, k14, x14.
@isdefined(U6of) || include("poly16.jl")
"one more stage (copied from ../order17/lin17.jl)"
function addst(U7::AbstractMatrix{S}, Rf, k, x) where S
    m = size(U7,2); V = normcols([shift(JJ(U7),U7,k) shift(TT(U7),U7,x)]); e = S[]
    if m==3; Q = compl([Rf V[:,1:5]]); nu = Q[:,1]; e = S[dot(nu,V[:,6])]; else nu = compl([Rf V])[:,1]; end
    nu, U7*compl(reshape(U7'*nu[1:7],m,1)), e
end
function half28(p)
    U6 = U6of(gg(p[1:5]),p[6]); b,V,n11,n12 = mid2(U6,p[7],p[8]); Rf = [n11 n12]; n13,V2,e13 = addst(V,Rf,p[9],p[10]); n14,V1,_ = addst(V2,[Rf n13],p[11],p[12])
    (E=[b;e13], F=[Rf n13 n14], U6=U6, V3=V, V2=V2, V1=V1)
end
"B(U8(14), U8'(14')) = 0: 16 numbers"
joinM(L,R) = vec(compl(L.F)'*(sg(8).*compl(R.F)))
lin28(q) = (L = half28(q[1:12]); R = half28(q[13:24]); [L.E;R.E;joinM(L,R)])
nodes28(q) = [0;q[7];q[8];q[10];q[12];1-q[24];1-q[22];1-q[20];1-q[19];1]
