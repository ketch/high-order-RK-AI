# Middle stages: L = p P_4, p = t prod (t-x_i) (left part of type T'), M = span of right functionals as polynomials in t (d coordinates).
# Nodes y_1..y_m (from right to left), p_i = p prod_{j>i}(t-y_j), p_0 = p prod_j (t-y_j): p_0 in M, J p_i in <p_1..p_i> + M.
@isdefined(right17) || include("right.jl")
function chainp(x::AbstractVector{S}, y, d) where S
    g = polyN(x); P = Vector{S}[]; for i in length(y):-1:0; f = tophi(g); push!(P,f); i>0 && (g = mulp(g,[-y[i],one(S)])); end
    reverse(P)                               # p_0, p_1, .., p_m
end
"residuals (m + m(m-1)/2) and k_1..k_m"
function midres(x::AbstractVector{S}, y, M, d) where S
    m = length(y); P = chainp(x,y,d); c(v) = length(v)>=d ? v[1:d] : [v;zeros(S,d-length(v))]; Vb = compl(M); nn = [sqrt(sum(abs2,f)) for f in P]; w = [Vb'*c(P[i+1])/nn[i+1] for i in 1:m]; Jw = [Vb'*c(Jv(P[i+1]))/nn[i+1] for i in 1:m]
    nJ = [sqrt(sum(abs2,c(Jv(P[i+1]))))/nn[i+1] for i in 1:m]; res = Vb'*c(P[1])/nn[1]; k = S[]; Q = zeros(S,m,0)
    for i in 1:m
        qi = w[i]-Q*(Q'*w[i]); qi = unit(qi); Q = hcat(Q,qi); push!(k,dot(qi,Jw[i])/dot(qi,w[i])); i<m && (r = compl(Q)'*Jw[i]; res = [res;r/nJ[i]])
    end
    res, k, w
end
