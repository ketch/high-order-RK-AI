# visU.jl : order 22 with 47 stages, visible system with the right end 1'..16' replaced by U2 = V(8) after 16' (8 x 2, see NOTES.md, Section 3).
# y (35) = u (13, nod22.jl) | U2 (16 numbers, U2'U2 = 1) | x17, x18 | k19, x19 | k20, x20.  Equations: res22 (5), U2'U2 = 1 (3), e17, e18, e19, V2 (14): rank 25; 35-25 = 10 = 9 parameters and one rotation in U2.
# U2 belongs to a right end 1'..16' if one more equation holds (by count): V3 in visY.jl.
@isdefined(right20) || include("right22.jl"); @isdefined(critV) || include("visY.jl")
function upU(U2::AbstractMatrix{S}, a) where S
    JU = JJ(U2); V6 = orth(hcat([U2;zeros(S,1,2)],normcols(JU),normcols(TT(U2)))); N9 = [compl(V6)[:,i] for i in 1:3]; n17,e17 = expl(V6,JU,a[1]); n18,e18 = expl(V6,JU,a[2]); N = [n17,n18]; V4 = ker([N9;N],9); n19,e19 = bord(hcat(N[1],N[2],normcols(shift(JJ(V4),V4,a[3])),normcols(shift(TT(V4),V4,a[4])))); push!(N,n19); V3 = ker([N9;N],9); push!(N,compl(hcat(N...,normcols(shift(JJ(V3),V3,a[5])),normcols(shift(TT(V3),V3,a[6]))))[:,1])
    (e=S[e17,e18,e19], N9=N9, N10=N, V2=ker([N9;N],9))
end
function fU(y::AbstractVector{S}) where S
    D = res22(y[1:13];full=true); N = sg(9).*D.n; U = reshape(y[14:29],8,2); R = upU(U,y[30:35]); S[D.res;sum(abs2,U[:,1])-1;sum(abs2,U[:,2])-1;dot(U[:,1],U[:,2]);R.e;vec(N-R.V2*(R.V2'*N))]
end
const RU22 = 25
"Y (41) = y (35) | c (6): V3 = U2+<compl(U2) c> = V(8) after 15' (equations of visY.jl: 1+6+4, rank 7); rank 32, 41-32 = 9 = 8 parameters and the rotation"
function fUc(Y::AbstractVector{S}) where S; N = reshape(Y[14:29],8,2); c = Y[36:41]; V = hcat(orth(N),unit(compl(N)*c)); [fU(Y[1:35]);critV(V).res;sum(abs2,c)-1;e16(orth(N),V)]; end
