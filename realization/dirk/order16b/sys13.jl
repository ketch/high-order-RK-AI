# q (13): c9..c13 | g'(5), nu', x11', x12' ; linear system in the explicit form of the right end (../order16/NOTES.md, Section 5)
@isdefined(mids) || include("lin26.jl"); @isdefined(U6of) || include("poly16.jl")
function ft(q); L = left5(q[1:5]); b,V = mid2(U6of(gg(q[6:10]),q[11]),q[12],q[13]); [L.e;b;joinres(L.U,V)[1]]; end
function nd(q); L = left5(q[1:5]); b,V = mid2(U6of(gg(q[6:10]),q[11]),q[12],q[13]); j = joinres(L.U,V); [0;q[1:5];j[3];1-q[12];1-q[13];1], j[2]; end
"(g',nu') from V6"
function gnu(U::AbstractMatrix{S}) where S
    Mo = tab(basetype(S))[5]; A = [JJ(U) TT(U) [U; zeros(S,1,2)]]; F0 = svd(normcols(A)); n = [norm(A[:,i]) for i in 1:6]; w = F0.V[:,6]./n; pp = U*w[1:2]; r = U*w[3:4]; s = -U*w[5:6]; c = lsqv([pp r], s); F = Mo[1:7,1:7]*Jv(pp); [F[2:6]/F[7]; c[2]]
end
"all real completions of c9..c13"
function completions(c)
    out = Vector{Float64}[]; m,X = mids(c)
    for q in m; R = rightof(X.L.U,q.nu); (R.D>1e-4 && R.er<1e-6) || continue; s = sqrt(R.D); push!(out,[c;gnu(R.V6);1-R.tr/2+s;1-R.tr/2-s]); end
    out
end
