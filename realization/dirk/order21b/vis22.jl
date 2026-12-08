# vis22.jl : visible system of order 22 with 47 stages: the ten stages 1'..10' enter only through the six numbers g = (g',nu') (V(6) after 10' = U6of(gg(g[1:5]),g[6])), so no condition that they are real.
# y (31) = u (13, nod22.jl) | gv (18) = g (6) | k13,x13 | x14 | x15 | k16,x16 | x17, x18 | k19,x19 | k20,x20.  Equations: res22 (rank 5), e13, e17, e18, e19, V2 = V(9) after 20' (14): rank 23, 8 parameters by count.
@isdefined(right20) || include("right22.jl"); @isdefined(gnu) || include("ends.jl")
function rightg(a::AbstractVector{S}; U6=U6of(gg(a[1:5]),a[6])) where S
    N7 = compl(span5(U6)); R = right12U(U6); n11 = R.P[:,1]; n12 = R.P[:,2]; n13,e13 = stage13(n11,n12,N7[:,1],N7[:,2],a[7],a[8]); r8 = [n11,n12,n13]; r7 = [N7[:,1],N7[:,2],r8...]; N9 = Vector{S}[]
    for xx in (a[9],a[10]); V8 = ker([r8;N9],8); V7 = ker([r7;N9],7); H = V8*compl(V8'*normcols(JJ(V7))); push!(N9,compl(hcat(N9...,normcols(JJ(V8)),normcols(shift(TT(H),H,xx))))[:,1]); end
    V8 = ker([r8;N9],8); push!(N9,compl(hcat(N9...,normcols(shift(JJ(V8),V8,a[11])),normcols(shift(TT(V8),V8,a[12]))))[:,1]); U2 = ker([r8;N9],8); V6 = ker(N9,9); JU = JJ(U2); n17,e17 = expl(V6,JU,a[13]); n18,e18 = expl(V6,JU,a[14]); N = [n17,n18]
    V4 = ker([N9;N],9); n19,e19 = bord(hcat(N[1],N[2],normcols(shift(JJ(V4),V4,a[15])),normcols(shift(TT(V4),V4,a[16])))); push!(N,n19); V3 = ker([N9;N],9); push!(N,compl(hcat(N...,normcols(shift(JJ(V3),V3,a[17])),normcols(shift(TT(V3),V3,a[18]))))[:,1])
    (e=S[e13,e17,e18,e19], N9=N9, N10=N, R=R, n13=n13, V2=ker([N9;N],9))
end
function vis22(y::AbstractVector{S}) where S; D = res22(y[1:13];full=true); N = sg(9).*D.n; R = rightg(y[14:31]); [D.res;R.e;vec(N-R.V2*(R.V2'*N))]; end
const RV22 = 23
"right end v (22) with real stages 1'..10' given by e (10 numbers), and gv"
vofg(e, a) = [e;a[7:18]]
