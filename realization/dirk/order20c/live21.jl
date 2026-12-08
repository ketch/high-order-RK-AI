# Order 21 with 44 stages, live part (NOTES.md, Section 4): 18 left stages (type T'), ten middle stages of order 10 from both sides, 16 right stages.
# r (25) = w (16: 1'..16', right17) | l_1: x | l_2: x | l_3: k,x | l_4: k,x | l_5: k,x,angle  (variable s; l_1, l_2 explicit).  u (9) = x_1..x_4 | y_1..y_5 (left middle stages, variable t, from left to right)
@isdefined(right17) || include("right.jl"); @isdefined(V815) || include("match20.jl")
"middle stages seen from the right.  Returns functionals l (10 coordinates) and residuals (3); V8, V9: kernels of the rows of order >= 8, 9"
function mid5(R, a::AbstractVector{S}; up=5) where S
    r8 = [R.R.P[:,1],R.R.P[:,2],R.n13]; N9 = R.N9; l = Vector{S}[]; E = S[]; l9() = [N9;[v[1:9] for v in l]]
    for i in 1:min(2,up)
        V9 = ker(l9(),9); V8 = ker([r8;[v[1:8] for v in l9()]],8); H = V9*compl(V9'*normcols(JJ(V8))); G = normcols(hcat(l...,JJ(V9),shift(TT(H),H,a[i]))); n = compl(G[:,1:9])[:,1]; push!(E,dot(n,G[:,10])); push!(l,n)
    end
    if up>2; V9 = ker(l9(),9); G = normcols(hcat(l...,shift(JJ(V9),V9,a[3]),shift(TT(V9),V9,a[4]))); n = compl(G[:,1:9])[:,1]; push!(E,dot(n,G[:,10])); push!(l,n); end
    if up>3; V9 = ker(l9(),9); push!(l,compl(normcols(hcat(l...,shift(JJ(V9),V9,a[5]),shift(TT(V9),V9,a[6]))))[:,1]); end
    if up>4; V9 = ker(l9(),9); push!(l,compl(normcols(hcat(l...,shift(JJ(V9),V9,a[7]),shift(TT(V9),V9,a[8]),cos(a[9])*FIX[1]+sin(a[9])*FIX[2])))[:,1]); end
    l, E
end
"flag of the left middle stages: p_k = t prod(t-x_i) prod_(j<=k)(t-y_j), k = 0..5 (ten coordinates, normalized)"
function flagL(u::AbstractVector{S}) where S; g = polyN(u[1:4]); o = Vector{S}[]; for k in 0:5; v = tophi(g); push!(o,unit([v;zeros(S,max(0,10-length(v)))][1:10])); k<5 && (g = mulp(g,[-u[5+k],one(S)])); end; o; end
"W5: 10 x 5.  p_5 in W5 (5 numbers); J p_k in <p_k..p_4>+W5 for k = 1..4 (10 numbers), for k = ex-1 without p_k (stage ex explicit)"
function left5(u, W5::AbstractMatrix{S}, ex) where S
    p = flagL(u); C = compl(W5); out = C'*p[6]; j(f) = (v = Jv(f[1:9]); unit(v[1:10])); B = zeros(S,5,0)
    for k in 4:-1:0; c = C'*j(p[k+1]); q = C'*p[k+1]; B2 = hcat(B,unit(q)); if k==ex-1; out = [out;(size(B,2)==0 ? c : compl(B)'*c)]; elseif k>0; out = [out;compl(B2)'*c]; end; B = B2; end
    out
end
W5of(l) = sg(10).*hc(l)
"z (34) = r | u; E (4), middle (3), p_5 (5), flag (11); rank 22 by count"
function f21(z; ex=1); R = right17([z[1:16];zeros(eltype(z),3)];up=16); l,E = mid5(R,z[17:25]); [R.E;E;left5(z[26:34],W5of(l),ex)]; end
"diagonal entries of the left middle stages"
function diagL(u, W5); p = flagL(u); C = compl(W5); G = hc([C'*q for q in p[1:5]]); D = G\hc([C'*Jv(q[1:9])[1:10] for q in p[1:5]]); [D[i,i] for i in 1:5]; end
