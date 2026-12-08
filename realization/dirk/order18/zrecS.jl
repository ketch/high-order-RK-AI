# Stages 2..10 (Z) and the diagonal entries of the live stages 11..14 of the left part, from x1..x4 and F (NOTES.md, Section 5).
# p (16): xi,th,k3,k4,k6,x6,x7,k8,x8,x9,k10,x10 | k11,k12,k13,k14
@isdefined(live) || include("fullS.jl")
const ORDL = [99,2,3,4,5,5,6,6,7,7,7,8,8,8]
"x (4), q = (a,b): evaluations, t"
function zdata(v::AbstractVector{S}) where S
    W = words(v[1:4],S[v[6],v[5],one(S)]); e = [evp(x,8) for x in v[1:4]]; t = [dot(a,W.F) for a in e]; (x=v[1:4], e=e, t=t, n=[unit(e[1][1:7]), [unit(t[1]*e[j]-t[j]*e[1]) for j in 2:4]...], W=W)
end
"linear conditions: E6, E9, E10 and the conditions for stages 11..14 (14 numbers, rank 13)"
function zres(p::AbstractVector{S}, D) where S
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); e = [S.(unit(a[1:7])) for a in D.e]; U6 = ker(nu[7:10],6); out = [E; shift(JJ(U6),U6,p[13])'*D.n[1]]
    rows = [nu[9],nu[10],e[1]]; for j in 2:4; U7 = ker(rows,7); append!(out, shift(JJ(U7),U7,p[12+j])'*D.n[j]); push!(rows,e[j]); end
    out
end
"r_7..r_10 applied to m^2 (relative)"
function msq(p::AbstractVector{S}) where S
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); r,A,err = tableauR(nu,ORDL,x,k,10); c = A*ones(S,10); m = A*(c.^2)-c.^3/3; [dot(r[i,:],m.^2)/sum(abs.(r[i,:]).*m.^2) for i in 7:10]
end
"the same with fixed denominators de (4): numerators r_i(m^2)/|m|^2 and their natural sizes"
function msqnum(p::AbstractVector{S}) where S
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); r,A,err = tableauR(nu,ORDL,x,k,10); c = A*ones(S,10); m = A*(c.^2)-c.^3/3; s = sum(abs2,m); [dot(r[i,:],m.^2)/s for i in 7:10], [sum(abs.(r[i,:]).*m.^2)/s for i in 7:10]
end
"functionals, nodes, diagonal entries of the 14 left stages"
function lefthalf(p::AbstractVector{S}, v) where S
    nu,x,k,E = first8(p[1:9]); gen910!(nu,x,k,E,p[10],p[11],p[12]); D = zdata(v); (nu=[nu; D.n], x=[x;v[1:4]], k=[k;p[13:16]], E=E, D=D)
end
