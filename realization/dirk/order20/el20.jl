# Order 20, 40 stages with the nodes y_1..y_5 eliminated: for given x and M (right part) the polynomial Y is linear in M: p Y in M modulo phi_10.
@isdefined(v20b) || include("vis.jl")
"coefficients of Y (monic, degree 5): c_0..c_4"
function Yof(x::AbstractVector{S}, M) where S
    Vb = compl(M); g = polyN(x); col(i) = (f = tophi([zeros(S,i);g]); Vb'*(length(f)>=9 ? f[1:9] : [f;zeros(S,9-length(f))])); A = hc([col(i) for i in 0:4]); -lsqv(A,col(5))
end
"real roots of Y for floating point data"
Yroots(x, M) = polyroots([Yof(x,M);1.])
