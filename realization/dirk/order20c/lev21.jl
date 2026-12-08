# lev21.jl : middle block of order 21, 45 stages, level by level (NOTES.md, Section 5).
# Level k: left row n_k (k-th middle stage from the left, node y_k) and right polynomial l_k (k-th from the right, node 1-c_k, diagonal entry a_k).  n_k is unique given y_k; l_k is unique given (c_k, a_k) with one equation; n_k.l_k = 0 is the second equation.
@isdefined(rowsA) || include("op21.jl")
pad10(v::AbstractVector{S}) where S = [v;zeros(S,max(0,10-length(v)))][1:10]
"n_k from x, y (k numbers), earlier rows N and polynomials Lp (vectors of length 10)"
function nlev(x, y::AbstractVector{S}, N, Lp) where S
    k = length(y); g = polyN([S.(x);y]); ps = Vector{S}[]; for i in 0:5-k; push!(ps,unit(pad10(tophi(g)))); i<5-k && (g = mulp(g,[-S(.17+.23i),one(S)])); end; js = [unit(Jv(q)[1:10]) for q in ps[1:5-k]]; c = [[S.(v) for v in N];ps;js;[S.(v) for v in Lp]]; compl(hc(c))[:,1]
end
"l_k as functional mu in s (ten coordinates), residual e1.  X: V(9) (9 x 5), M: earlier functionals, N: rows n_1..n_(k-1); k = 1: explicit, c = [node]; k > 1: c = [node, diagonal entry]"
function llev(X, V8, M, N, c::AbstractVector{S}) where S
    k = length(M)+1; if k==1; H = X*compl(X'*normcols(JJ(V8))); return compl(normcols(hcat(S.(JJ(X)),shift(S.(TT(H)),S.(H),c[1]))))[:,1], zero(S); end
    V = kerin(X,M); G = normcols(S.(hcat(M...,[sg(10).*v for v in N]...,shift(S.(JJ(V)),S.(V),c[2]),shift(S.(TT(V)),S.(V),c[1])))); m = compl(G[:,1:9])[:,1]; m, dot(m,G[:,10])
end
kerin(V, l) = isempty(l) ? V : V*compl(V'*hc([v[1:size(V,1)] for v in l]))
V8of(R) = ker([R.R.P[:,1],R.R.P[:,2],R.n13,[v[1:8] for v in R.N9]...],8)
"strictly lower entries of the left block from the rows N (in the order of rowsA)"
function lowA(x, y, N); g = polyN(x); B = hc([pad10(tophi(mulp(g,reduce(mulp,[[-y[i],1.]/(y[j]-y[i]) for i in 1:5 if i!=j])))) for j in 1:5]); Nm = hc(N); D = (Nm'*B)\(Nm'*hc([Jv(B[1:9,j])[1:10] for j in 1:5])); (a=[D[k,j] for k in 2:5 for j in 1:k-1], A=D); end
