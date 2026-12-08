# Order 19, 36 stages, pattern with l_1 = p_1 explicit (NOTES.md, Section 4): M = N3 = <J p_1, p_0, z>; u (9) = x (4), y (5)
@isdefined(strM) || include("str.jl")
"N3 from the nodes; e = equation for the existence of z"
function N3of(x::AbstractVector{S}, y) where S
    P = chainp(x,y,8); p0 = P[1]; p1 = P[2]; Jp = Jv(p1); c(v,n) = unit(v[1:n]); Y = hcat(c(Jp,7),c(p0,7),c(Jv(Jp),7),c(Tv(Jp),7),c(Tv(p0),7)); Qy = compl(Y); e8 = S[i==8 for i in 1:8]
    C0 = hcat(c(Jv(Jp),8),c(Tv(Jp),8),c(Tv(p0),8),e8); B2 = ortho(hcat(c(Jp,8),c(p0,8))); C0 = C0-B2*(B2'*C0); C0 = normcols(C0); A = [Qy'*Jmat(S)[1:7,1:8]*C0; Qy'*Tmat(S)[1:7,1:8]*C0]; n = normcols(Matrix(A')); w = compl(n[:,1:3])[:,1]; z = C0*w     # rows of A
    (e=dot(w,n[:,4]), M=hcat(c(Jp,8),c(p0,8),unit(z)), A=A, Y=Y)
end
function g19(u; EX=Int[]); N = N3of(u[1:4],u[5:9]); r,k,w = midres(u[1:4],u[5:9],N.M,8); [N.e;r[6:end];k[EX]]; end
