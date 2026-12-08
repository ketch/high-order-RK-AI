# Second chain of the right end (14', 16' explicit, 15', 17' implicit), from its stages: w (20) = e (10) | k13,x13 | x14 | k15,x15 | x16,s16 | k17,x17,s17; five residuals.  Copy of rvis2 (vis.jl) with real stages.
@isdefined(right17) || include("right.jl")
function right17b(w::AbstractVector{S}; up=17) where S
    A = right17([w[1:13];zeros(S,6)];up=14); up<15 && return A; n11 = A.R.P[:,1]; n12 = A.R.P[:,2]; r8 = [n11,n12,A.n13]; r7 = [A.nu[9],A.nu[10],r8...]; N9 = copy(A.N9); p9(v) = [v;zeros(S,9-length(v))]
    u = ker([r7;N9],7)[:,1]; Ju = Jv(u); W = normcols(hcat([u;zero(S)],Tv(u),Ju)); V8 = ker([r8;N9],8); f = (V8*compl(V8'*W))[:,1]; W2 = normcols(hcat(p9(u),p9(Tv(u)),Tv(Tv(u)),p9(Ju),Tv(Ju),Jv(Ju))); X = normcols(hcat(Jv(f)-w[14]*p9(f),Tv(f)-w[15]*p9(f)))
    n15 = compl(hcat(N9[1],W2,X[:,1]))[:,1]; e = dot(n15,X[:,2]); push!(N9,n15); fx(a) = cos(a)*FIX[1][1:9]+sin(a)*FIX[2][1:9]
    V8 = ker([r8;N9],8); uJ = unit(Ju); H = V8*compl(V8'*reshape(uJ,8,1)); push!(N9, compl(hcat(N9...,normcols(JJ(V8)),normcols(shift(TT(H),H,w[16])),fx(w[17])))[:,1])
    V8 = ker([r8;N9],8); push!(N9, compl(hcat(N9...,normcols(shift(JJ(V8),V8,w[18])),normcols(shift(TT(V8),V8,w[19])),fx(w[20])))[:,1])
    (nu=A.nu, x=A.x, k=A.k, E=[A.E;e], R=A.R, n13=A.n13, N9=N9)
end
