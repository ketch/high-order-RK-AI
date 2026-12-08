# Order 21 with 45 stages: 18 left stages (type T'), ten middle stages of order 10, 17 right stages (right17, w of 19 numbers).  V(8) = <v>: only l_1 is explicit.
# z (46) = w (19) | a (18) = x1 | k2,x2 | k3,x3,c(2) | k4,x4,c(3) | k5,x5,c(4) | u (9), see live21.jl
@isdefined(left5) || include("live21.jl")
const FI2 = [sin(1.3*i*j+.7*i-.4*j^2+.2) for i in 1:10, j in 1:4]
pick(G, c) = (K = compl(G); d = size(K,2); unit(K*(K'*(FI2[:,1:length(c)]*c))))
function midr(R, a::AbstractVector{S}) where S
    r8 = [R.R.P[:,1],R.R.P[:,2],R.n13]; N9 = R.N9; l = Vector{S}[]; V9() = ker([N9;[v[1:9] for v in l]],9); X = V9(); V8 = ker([r8;[v[1:8] for v in N9]],8); H = X*compl(X'*normcols(JJ(V8))); push!(l,compl(normcols(hcat(JJ(X),shift(TT(H),H,a[1]))))[:,1])
    for (k,x,c) in ((a[2],a[3],a[1:0]),(a[4],a[5],a[6:7]),(a[8],a[9],a[10:12]),(a[13],a[14],a[15:18])); V = V9(); G = normcols(hcat(l...,shift(JJ(V),V,k),shift(TT(V),V,x))); push!(l,isempty(c) ? compl(G)[:,1] : pick(G,c)); end
    l
end
g45(w, au) = left5(au[19:27],W5of(midr(right17(w),au[1:18])),0)
"4 + 15 numbers; rank 19"
f45(z) = (R = right17(z[1:19]); [R.E;left5(z[38:46],W5of(midr(R,z[20:37])),0)])
