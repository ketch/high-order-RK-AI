# Library for type S- (see sminus.jl): stage 9 alone and the residuals of the S- left end.
include("leftT.jl")
"stage 9 only (first half of gen910!)"
function gen9!(nu, x, k, E, x9)
    u5 = ker(nu[5:8], 5)[:,1]; Ju = unit(Jv(u5)); G = ker(nu[7:8], 6); H = ker([nu[7],nu[8],Ju], 6)
    V = normcols([JJ(G) shift(TT(H),H,x9)]); n9 = compl(V[:,1:6])[:,1]; push!(E, dot(n9, V[:,7])); push!(nu, n9)
    push!(x, x9); push!(k, zero(eltype(nu[8])))
end
"S- residuals: p = first8 (9) | x9 | k10..k13; D = zdata(v).  E6, E9, stage 10 (3), 11 (5), 12 (4), 13 (3)"
function zresM(p::AbstractVector{S}, D) where S
    nu,x,k,E = first8(p[1:9]); gen9!(nu,x,k,E,p[10]); e = [S.(unit(a[1:7])) for a in D.e]; U6 = ker(nu[7:9],6); out = [E; shift(JJ(U6),U6,p[11])'*D.n[1]]
    rows = [nu[9], e[1]]; for j in 2:4; U7 = ker(rows,7); append!(out, shift(JJ(U7),U7,p[10+j])'*D.n[j]); push!(rows,e[j]); end
    out
end
const K3 = .1; const K4 = .15
