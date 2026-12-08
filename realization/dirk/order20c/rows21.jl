# rows21.jl : join of the middle stages of order 21 as 25 cosines.  Left rows n_1..n_5 (functionals on tP_9) from x (4), y (5) and directions c:
# n_k annihilates p_k..p_5 and J p_k..J p_4 (p_k as in flagL); n_k modulo n_1..n_(k-1): 1, 2, 3, 4, 5 dimensions less one, so 1+2+3+4+5 parameters with y_k.  If stage ex is explicit, n_ex annihilates J p_(ex-1) as well.
@isdefined(tableauM) || include("tab21.jl")
const FI3 = [cos(2.1*i*j-.3*i+1.1*j^2+.5) for i in 1:10, j in 1:5]
pick3(G, c) = (K = compl(G); unit(K*(K'*(FI3[:,1:length(c)]*c))))
"numbers of directions: general (0, 2, 3, 4, 5), one less for k = ex > 1 (ex = 2: 0)"
ncs(ex) = [max(0,k==1 ? 0 : (k==ex ? (k==2 ? 0 : k-1) : k)) for k in 1:5]
"orthonormal rows N (10 x 5) and one residual if ex = 1"
function rowsL(u::AbstractVector{S}, c; ex=0) where S
    p = flagL(u); j = [unit(Jv(q[1:9])[1:10]) for q in p[1:5]]; N = Vector{S}[]; i = 0; nc = ncs(ex); E = S[]
    for k in 1:5; G = hcat(N...,p[k+1:6]...,j[k+1:5]...); if k==ex; if k==1; push!(E,dot(compl(G)[:,1],j[1])); else G = hcat(G,j[k]); end; end; push!(N,nc[k]==0 ? compl(G)[:,1] : pick3(G,c[i+1:i+nc[k]])); i += nc[k]; end
    hc(N), E
end
joinR(N, l) = vec(N'*orth(W5of(l)))
"45 stages: z (60) = w (19) | a (18) | u (9) | c (14); 4 + 25 numbers"
j45(z) = (R = right17(z[1:19]); [R.E;joinR(rowsL(z[38:46],z[47:60])[1],midr(R,z[20:37]))])
"44 stages: z = w (16) | a (9) | u (9) | c"
j44(z; ex=1) = (R = right17([z[1:16];zeros(eltype(z),3)];up=16); (l,E) = mid5(R,z[17:25]); (N,e) = rowsL(z[26:34],z[35:end];ex=ex); [R.E;E;e;joinR(N,l)])
