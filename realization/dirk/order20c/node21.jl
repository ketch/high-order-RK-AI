# Order 21 with 44 stages, middle block without a right end: V8 = V(8) after 16' is a free two-dimensional subspace of sP_7 (12 parameters; for real right ends 11).
# z (34) = V8 (16 numbers, 4 redundant) | a (9, as z[17:25] in live21.jl) | u (9)
@isdefined(left5) || include("live21.jl")
kerin(V, l) = isempty(l) ? V : V*compl(V'*hc([v[1:size(V,1)] for v in l]))
"middle stages l_1..l_5 from V(8); PT[1], PT[2] = true: explicit (pivots of V(8))"
function mid5V(V8::AbstractMatrix{S}, a; up=5) where S
    X = orth(hcat([V8;zeros(S,1,2)],TT(V8),JJ(V8))); l = Vector{S}[]; E = S[]
    for i in 1:min(2,up)
        V9 = kerin(X,l); v8 = kerin(V8,l); H = V9*compl(V9'*normcols(JJ(v8))); G = normcols(hcat(l...,JJ(V9),shift(TT(H),H,a[i]))); n = compl(G[:,1:9])[:,1]; push!(E,dot(n,G[:,10])); push!(l,n)
    end
    if up>2; V9 = kerin(X,l); G = normcols(hcat(l...,shift(JJ(V9),V9,a[3]),shift(TT(V9),V9,a[4]))); n = compl(G[:,1:9])[:,1]; push!(E,dot(n,G[:,10])); push!(l,n); end
    if up>3; V9 = kerin(X,l); push!(l,compl(normcols(hcat(l...,shift(JJ(V9),V9,a[5]),shift(TT(V9),V9,a[6]))))[:,1]); end
    if up>4; V9 = kerin(X,l); push!(l,compl(normcols(hcat(l...,shift(JJ(V9),V9,a[7]),shift(TT(V9),V9,a[8]),cos(a[9])*FIX[1]+sin(a[9])*FIX[2])))[:,1]); end
    l, E
end
V8z(z) = orth(reshape(z[1:16],8,2))
"numbers: 3 + 5 + 11; rank 18 by count, so 12 parameters (and 4 redundant numbers)"
function g21(z; ex=1); l,E = mid5V(V8z(z),z[17:25]); [E;left5(z[26:34],W5of(l),ex)]; end
