# Linear problem (16,25) with the explicit ends of NOTES.md, Section 5.
@isdefined(sample_gen) || include("halves.jl")
"U(6) in phi coordinates from F = t^2 g (g: coefficients of 1..t^5) and nu"
function U6of(g::AbstractVector{S}, nu) where S
    F = [zero(S); g]                                                   # coefficients of t^1..t^7
    p = S[(i+1)*F[i+1] for i in 1:6]; Fn = evalpoly(nu,[zero(S);F]); pn = evalpoly(nu,[zero(S);p]); h = [zero(S);F]*pn; h[1:7] .-= Fn*[zero(S);p]   # F p(nu) - F(nu) p, degree 7
    q = zeros(S,7); q[7] = h[8]; for i in 6:-1:1; q[i] = h[i+1]+nu*q[i+1]; end                        # division by t-nu
    r = q[2:7]; [unit(tophi(p)) unit(tophi(r))]
end
const INVMO = Dict{Any,Any}()
function tophi(f::AbstractVector{S}) where S
    n = length(f); B = basetype(S); Mi = get!(INVMO,(B,n,precision(B))) do; inv(UpperTriangular(tab(B)[5][1:n,1:n])); end; Mi*f
end
"stages 11, 12 from U6; x11, x12 given.  Returns E (2 numbers) and U(7) after stage 12"
function mid2(U6::AbstractMatrix{S}, x11, x12) where S
    U7 = span5(U6); H = [U6; zeros(S,1,2)]; tp = Tv(U6[:,1]); H = hcat(H, tp)
    V = normcols([JJ(U7) shift(TT(H),H,x11)]); n11 = compl(V[:,1:7])[:,1]; e1 = dot(n11,V[:,8]); V2 = normcols([JJ(U7) shift(TT(H),H,x12)]); n12 = compl(V2[:,1:7])[:,1]; e2 = dot(n12,V2[:,8])
    K = compl([U7'*n11[1:7] U7'*n12[1:7]]); S[e1,e2], U7*K, n11, n12
end
span5(U6::AbstractMatrix{S}) where S = (A = [[U6; zeros(S,1,2)] normcols(JJ(U6)) unit(Tv(U6[:,1]))]; compl(compl(A)))
"three roots of the cubic for stages 11, 12 (both are roots: the two stages can be exchanged)"
function cub(U6)
    U7 = span5(U6); H = [[U6; zeros(1,2)] Tv(U6[:,1])]; J = JJ(U7); Th = TT(H); cubroots(x->det([J shift(Th,H,x)]), 3)
end
tg(x,y,e) = mulp(mulp(mulp([-x,1],[-x,1]),mulp([-y,1],[-y,1])),[-e,1])
gg(a) = [a; one(eltype(a))]                                             # monic degree 5
