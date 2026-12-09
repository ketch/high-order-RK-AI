# Middle stages 14, 15 of a 28-stage tableau of order 17 (NOTES.md, Section 3).
# Unknowns: N, u (columns, degree <= 7 in t), M, m (rows, degree <= 7 in s = 1-t), phi coordinates (7 numbers each), x = c_14, y = c_15, a = a_15,14.
include("halves.jl")
using Random, Printf
"24 numbers: B(row, w col) - row w(A_Y,C_Y) col for the words w = 1, J, t, J^2, tJ, t^2; rows M = (1,0), m = (0,1), columns u = (1,0), N = (0,1)"
function small(z::AbstractVector{S}) where S
    N,u,M,m = z[1:7],z[8:14],z[15:21],z[22:28]; x,y,a = z[29:31]; o = zero(S); e = one(S)
    A = [o o; a o]; C = [x o; o y]; R = [M m]; U = [u N]; out = S[]
    pr(P) = (k = size(P,1); [sum(sg(7)[i]*R[i,r]*P[i,c] for i in 1:min(k,7)) for r in 1:2, c in 1:2])
    JU = JJ(U); TU = TT(U)
    for (P,W) in ((U,[e o;o e]),(JU,A),(TU,C),(JJ(JU),A*A),(TT(JU),C*A),(TT(TU),C*C)); append!(out, vec(pr(P)-W)); end
    out
end
"columns N,tN,JN,Ju,(t-x)u in tP_7 (8 x 5) and the same for the rows"
function sp8(z::AbstractVector{S}) where S
    N,u,M,m = z[1:7],z[8:14],z[15:21],z[22:28]; x,y = z[29:30]; p(v) = [v;zero(S)]
    normcols(hc([p(N),Tv(N),Jv(N),Jv(u),Tv(u)-x*p(u)])), normcols(hc([p(M),Tv(M),Jv(M),Jv(m),Tv(m)-(1-y)*p(m)]))
end
