# Stages 2..8 of the left part from c9..c13 (type E; same equations as ../order16b/zrec.jl with t = F(c)).  p (9): xi,th,k6,x6,x7,k8,x8 | k10,k11; k34 = (k3,k4)
@isdefined(live) || include("fullE.jl")
const ORDL = [99,2,3,4,5,5,6,6,6,7,7,8,8,8]
function zdata(c::AbstractVector{S}) where S
    L = leftF(c); t = L.t; e = [evp(x,7) for x in c]; e8 = [evp(x,8) for x in c]; A,B = resid(c[1:4],S[one(S)]); JF = Jv(L.F); y = [dot(v,JF) for v in e8]; r12 = [B;zero(S)]; r13 = compl(normcols(hc([r12,t,c.*t,y])))[:,1]
    n13 = hc(e8)*r13; a = lsqv(hc(e),compJ(n13)); (F=L.F, t=t, e9=e[1], n10=unit(e[2]-t[2]/t[1]*e[1]), n11=unit(e[3]-t[3]/t[1]*e[1]), e10=unit(e[2]), n12=unit(hc(e8)*r12), n13=unit(n13), k12=-A[4]/B[4], k13=a[5]/r13[5], er=norm(hc(e)*a-compJ(n13)))
end
function zres(p::AbstractVector{S}, D) where S
    nu,x,k,E = first8([p[1:2]; zero(S)+.1; zero(S)+.15; p[3:7]]); e9 = S.(D.e9); B = ker([nu[7],nu[8],unit(e9[1:6])],6); a = shift(JJ(B),B,p[8])'*D.n10
    B2 = ker([nu[7],nu[8],unit(e9[1:6]),S.(unit(D.e10[1:6]))],6); [E; a; shift(JJ(B2),B2,p[9])'*D.n11]
end
"functionals, nodes, diagonal entries of the 14 left stages"
function lefthalf(p::AbstractVector{S}, k34, c6) where S
    c = c6[1:5]; nu,x,k,E = first8([p[1:2]; k34; p[3:7]]); D = zdata(c); e9 = D.e9[1:6]; u5 = ker(nu[5:8],5)[:,1]; k9 = dot(e9,Jv(u5))/dot(e9[1:5],u5); o = zero(S)
    F = D.F; p6 = pk(c6); n14 = compl(normcols(hc([[p6;o],Tv(p6),[F;o],Tv(F),Jv(F),D.n12,D.n13])))[:,1]
    (nu=[nu; [unit(e9)]; [D.n10]; [D.n11]; [D.n12]; [D.n13]; [n14]], x=[x;c6], k=[k;k9;p[8];p[9];D.k12;D.k13;o], E=E, D=D)
end
"r7(m^2), r8(m^2) (relative)"
function msq2(p::AbstractVector{S}, k34) where S
    nu,x,k,E = first8([p[1:2]; k34; p[3:7]]); r,A,err = tableau(nu,ORDL,x,k,8); c = A*ones(S,8); m = A*(c.^2)-c.^3/3; [dot(r[i,:],m.^2)/sum(abs.(r[i,:]).*m.^2) for i in 7:8], x
end
function recz(rng, c; tries=60)
    D = zdata(c); out = Vector{Float64}[]
    for _ in 1:tries
        l = maximum(abs,c)*rand(rng); u() = l*(-.2+1.8rand(rng)); n(s) = s*randn(rng); p = [l*(.1+rand(rng)); n(1.5); l*n(.4); u(); u(); l*n(.4); u(); l*n(.3); l*n(.3)]
        a = trycatch(()->lm(p->zres(p,D), p; maxit=80)); a===nothing && continue; r = a; r[2]<1e-9 && maximum(abs,r[1])<10 && push!(out,r[1])
    end
    out
end
