# Stages 2..8 of a left end of type Q from its live data c9..c13.  p (9): xi,th,k6,x6,x7,k8,x8 | k10,k11
@isdefined(live) || include("full.jl")
const ORDL = [99,2,3,4,5,5,6,6,6,7,7,8,8]
function zdata(c); L = left5(c); e = [evp(x,7) for x in c]; t = L.t/L.t[1]; (L=L, e9=e[1], n10=unit(e[2]-t[2]*e[1]), n11=unit(e[3]-t[3]*e[1]), e10=unit(e[2])); end
function zres(p::AbstractVector{S}, D) where S
    nu,x,k,E = first8([p[1:2]; zero(S)+.1; zero(S)+.15; p[3:7]]); e9 = S.(D.e9); B = ker([nu[7],nu[8],unit(e9[1:6])],6); a = shift(JJ(B),B,p[8])'*D.n10
    B2 = ker([nu[7],nu[8],unit(e9[1:6]),S.(unit(D.e10[1:6]))],6); [E; a; shift(JJ(B2),B2,p[9])'*D.n11]
end
"functionals, nodes, diagonal entries of the 13 left stages; k34 = (k3,k4)"
function lefthalf(p::AbstractVector{S}, k34, c) where S
    nu,x,k,E = first8([p[1:2]; k34; p[3:7]]); D = zdata(c); e9 = D.e9[1:6]; u5 = ker(nu[5:8],5)[:,1]; k9 = dot(e9,Jv(u5))/dot(e9[1:5],u5)
    E8 = hc([evp(z,8) for z in c]); R = D.L.R; k12 = D.L.k12; k13 = D.L.k13
    (nu=[nu; [unit(e9)]; [D.n10]; [D.n11]; [unit(E8*R[:,1])]; [unit(E8*R[:,2])]], x=[x;c], k=[k;k9;p[8];p[9];k12;k13], E=E)
end
"h1(m^2), h2(m^2) (relative)"
function msq2(p::AbstractVector{S}, k34) where S
    nu,x,k,E = first8([p[1:2]; k34; p[3:7]]); r,A,err = tableau(nu,ORDL,x,k,8); c = A*ones(S,8); m = A*(c.^2)-c.^3/3; [dot(r[i,:],m.^2)/sum(abs.(r[i,:]).*m.^2) for i in 7:8], x
end
function recz(rng, c; tries=60)
    D = zdata(c); out = Vector{Float64}[]
    for _ in 1:tries
        l = maximum(abs,c)*rand(rng); u() = l*(-.2+1.8rand(rng)); n(s) = s*randn(rng); p = [l*(.1+rand(rng)); n(1.5); l*n(.4); u(); u(); l*n(.4); u(); l*n(.3); l*n(.3)]
        r = lm(p->zres(p,D), p; maxit=80); r[2]<1e-9 && maximum(abs,r[1])<10 && push!(out,r[1])
    end
    out
end
