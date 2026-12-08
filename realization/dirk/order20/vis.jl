# Visible systems: right end given by G = (g (5), nu) (six numbers, U6of in poly16.jl) instead of its ten stages.
@isdefined(midres) || include("mid.jl")
"functionals n11,n12,n13 (order 8) and up to four of order 9 from r = G (6) | k13,x13 | x14 | x15 | k16,x16 | k17,x17,s17"
function rvis(r::AbstractVector{S}; up=17) where S
    U6 = U6of(gg(r[1:5]),r[6]); U7 = span5(U6); R = right12U(U6); n11 = R.P[:,1]; n12 = R.P[:,2]; n910 = compl(U7); V = U7*compl([U7'*n11[1:7] U7'*n12[1:7]])
    A = normcols([shift(JJ(V),V,r[7]) shift(TT(V),V,r[8])]); n13 = compl([n11 n12 A[:,1:5]])[:,1]; E = dot(n13,A[:,6]); r8 = [n11,n12,n13]; r7 = [n910[:,1],n910[:,2],r8...]; N9 = Vector{S}[]
    for (i,xx) in ((14,r[min(end,9)]),(15,r[min(end,10)]))
        up<i && break
        V8 = ker([r8;N9],8); V7 = ker([r7;N9],7); H = V8*compl(V8'*normcols(JJ(V7))); push!(N9, compl(hcat(N9...,normcols(JJ(V8)),normcols(shift(TT(H),H,xx))))[:,1])
    end
    up>15 && (V8 = ker([r8;N9],8); push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,r[11])),normcols(shift(TT(V8),V8,r[12]))))[:,1]))
    up>16 && (V8 = ker([r8;N9],8); f = cos(r[15])*FIX[1][1:9]+sin(r[15])*FIX[2][1:9]; push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,r[13])),normcols(shift(TT(V8),V8,r[14])),f))[:,1]))
    (E=E, R=R, n13=n13, r8=r8, N9=N9)
end
"order 20, 40 stages: u (24) = x (4) | y (5) | r (15)"
v20(u; EX=Int[]) = (R = rvis(u[10:24]); (r,k,w) = midres(u[1:4],u[5:9],hcat([sg(9).*n for n in R.N9]...),9); [R.E;r;k[EX]])
"order 19, 36 stages: u (17) = x (4) | y (5) | r (8)"
v19(u; EX=Int[]) = (R = rvis(u[10:17];up=13); (r,k,w) = midres(u[1:4],u[5:9],hcat([sg(8).*n for n in R.r8]...),8); [R.E;r;k[EX]])
"right part with 14', 16' explicit, 15', 17' implicit: r (16) = G (6) | k13,x13 | x14 | k15,x15 | x16,s16 | k17,x17,s17; two residuals"
function rvis2(r::AbstractVector{S}) where S
    A0 = rvis(r[1:9];up=14); r8 = A0.r8; N9 = A0.N9; U6 = U6of(gg(r[1:5]),r[6]); n910 = compl(span5(U6)); r7 = [n910[:,1],n910[:,2],r8...]; p9(v) = [v;zeros(S,9-length(v))]
    u = ker([r7;N9],7)[:,1]; Ju = Jv(u); W = normcols(hcat([u;zero(S)],Tv(u),Ju)); V8 = ker([r8;N9],8); f = (V8*compl(V8'*W))[:,1]; W2 = normcols(hcat(p9(u),p9(Tv(u)),Tv(Tv(u)),p9(Ju),Tv(Ju),Jv(Ju))); X = normcols(hcat(Jv(f)-r[10]*p9(f),Tv(f)-r[11]*p9(f)))
    n15 = compl(hcat(N9[1],W2,X[:,1]))[:,1]; e = dot(n15,X[:,2]); push!(N9,n15); fx(a) = cos(a)*FIX[1][1:9]+sin(a)*FIX[2][1:9]
    V8 = ker([r8;N9],8); uJ = unit(Ju); H = V8*compl(V8'*reshape(uJ,8,1)); push!(N9, compl(hcat(N9...,normcols(JJ(V8)),normcols(shift(TT(H),H,r[12])),fx(r[13])))[:,1])
    V8 = ker([r8;N9],8); push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,r[14])),normcols(shift(TT(V8),V8,r[15])),fx(r[16])))[:,1])
    (E=[A0.E,e], R=A0.R, n13=A0.n13, r8=r8, N9=N9)
end
"order 20, 40 stages, second chain: u (25) = x (4) | y (5) | r (16)"
v20b(u; EX=Int[]) = (R = rvis2(u[10:25]); (r,k,w) = midres(u[1:4],u[5:9],hcat([sg(9).*n for n in R.N9]...),9); [R.E;r;k[EX]])

"well scaled coordinates of the right end: a (6) = coordinates of p = F' in the basis phi (F = t^2 g up to a factor), nu.  Returns G = (g (5), nu)"
function Gofa(a::AbstractVector{S}, nu) where S; F = tab(basetype(S))[5][1:7,1:7]*Jv(a); [F[2:6]/F[7];nu]; end
aofG(G) = (g = [gg(G[1:5]);]; F = [0.;g]; p = [(i+1)*F[i+1] for i in 1:6]; unit(tophi(p)))
