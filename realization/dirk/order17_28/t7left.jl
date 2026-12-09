# Left ends of type t7 from the live side.  v = J u, u spanning U(5): v = t^2 (t-x)(t^3+w2 t^2+w1 t+w0), x = c_9.
# be = t9 * (functional of h) on tP_6 kills u, tu, Ju, t^2 u, tJu; rho9 = delta_x - be; rho9 J in <be, be(t.)> on tP_5.
# Monomial coordinates: polynomial in tP_{j-1} = coefficients of t..t^j.  Returns functionals on monomials.
@isdefined(TB) || include("base.jl")
mulp(a,b) = (c = zeros(promote_type(eltype(a),eltype(b)), length(a)+length(b)-1); for i in eachindex(a), j in eachindex(b); c[i+j-1] += a[i]*b[j]; end; c)
mJ(f) = [zero(eltype(f)); [f[i]/(i+1) for i in eachindex(f)]]      # f = coefficients of t^1..
mT(f) = [zero(eltype(f)); f]
pad(f,n) = [f; zeros(eltype(f), n-length(f))]
mev(x,n) = [x^i for i in 1:n]
"functionals be(s) = b0 + s b1 for nodes x=1 and w"
function beline(w::AbstractVector{S}, x::S) where S
    v = mulp(S[0,1],mulp(S[-x,1],S[w[1],w[2],w[3],1]))             # coefficients of t^1.. : t*(t-x)*w times t
    u = S[(i+1)*v[i+1] for i in 1:length(v)-1]                     # u = v', v_i coefficient of t^i
    K = hc([pad(u,7), pad(mT(u),7), pad(v,7), pad(mT(mT(u)),7), pad(mT(v),7)])
    Q = compl(K); Jvv = pad(mJ(v),7); a = Q'*Jvv; e = dot(mev(x,7),Jvv)                 # Q*z, z'a = e
    b0 = Q*(a*e/sum(abs2,a)); b1 = Q*[-a[2],a[1]]
    u, v, b0, b1
end
"S9 residual for be; also the fourth element w6 of U(6)"
function s9(u, v, be::AbstractVector{S}, x) where S
    b = be[1:6]; bp = be[2:7]                                       # be on tP_5 and be(t.) on tP_5
    w6 = compl([b/norm(b) bp/norm(bp) pad(u,6)/norm(u) pad(mT(u),6)/norm(u) pad(v,6)/norm(v)])[:,1]
    r = mev(x,7)-be; dot(r, mJ(w6))/norm(r), w6
end
"basis of U(6) after stage 9 and the functions of y: rows (Jf)(y), f(y), be(Jf)"
function det10(u, v, w6, be, x::S, y) where S
    B = hc([pad(u,6)/norm(u), pad(mT(u),6)/norm(u), pad(v,6)/norm(v), w6]); e = mev(x,6); U = B*compl(reshape(B'*e,:,1))
    A = hc([[dot(mev(y,7),mJ(U[:,c])), dot(mev(y,6),U[:,c]), dot(be,mJ(U[:,c]))] for c in 1:3]); det(A), A
end
function stage10(A); z = compl(Matrix(A[2:3,:]')); s = lsqv(Matrix(A[2:3,:]'), A[1,:]); s[1], s[2]; end   # k10, t10/t9
function roots1(f, g); r = Float64[]; fo = f(g[1]); for i in 2:length(g); fn = f(g[i]); if fo*fn < 0 && isfinite(fo*fn); a,b,fa = g[i-1],g[i],fo; for _ in 1:60; m=(a+b)/2; fm=f(m); if fa*fm<=0; b=m; else a,fa=m,fm; end; end; m=(a+b)/2; abs(f(m)) < 1e-3*(abs(fo)+abs(fn)+1e-300) && push!(r,m); end; fo = fn; end; r; end
