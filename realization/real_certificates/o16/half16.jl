# First ten stages of a half.  nu[s]: functional of the row r_s, orders ORD.  E: residuals.
@isdefined(TB) || include("base.jl")
"stages 2..8 from xi, th, k3, k4, k6, x6, x7, k8, x8"
function first8(p::AbstractVector{S}) where S
    xi, th, k3, k4, k6, x6, x7, k8, x8 = p; T, Jm, _, _, Mo = tab(basetype(S)); o = zero(S)
    a = S[one(S)]; for j in 1:4; push!(a, xi*a[j]/(j+1-th)); end
    f = 1; m5 = S[]; for j in 1:5; f *= j; push!(m5, a[j]*f); end
    n5 = Mo[1:5,1:5]'*m5
    n4 = Jm[1:5,1:4]'*n5; n3 = Jm[1:4,1:3]'*n4-k4*n4[1:3]; n2 = Jm[1:3,1:2]'*n3-k3*n3[1:2]
    s = lsqv([n3[1:2] n2[1:2]], T[1:3,1:2]'*n3[1:3]); k2 = (Jm[1:2,1]'*n2[1:2])/n2[1]
    xs = [o, 2k2, s[1], xi+(th-1)*k4, xi]; ks = [o,k2,k3,k4,o]
    nu = [S[], unit(n2), unit(n3), unit(n4), unit(n5)]; E = S[]
    B = ker([n4[1:4], n5], 4); V = normcols([shift(JJ(B),B,k6) shift(TT(B),B,x6)]); n6 = compl([nu[5] V[:,1:3]])[:,1]; push!(E, dot(n6,V[:,4])); push!(nu, n6)
    u4 = ker([n4,n5,n6], 4)[:,1]; Ju = unit(Jv(u4)); G = ker([n5,n6], 5); H = ker([n5,n6,Ju], 5)
    n7 = compl(normcols([JJ(G) shift(TT(H),H,x7)]))[:,1]; push!(nu, n7)
    B = ker([n5,n6,n7], 5); n8 = compl([n7 normcols([shift(JJ(B),B,k8) shift(TT(B),B,x8)])])[:,1]; push!(nu, n8)
    nu, [xs; x6; x7; x8], [ks; k6; o; k8], E
end
"general stages 9, 10: x9, k10, x10"
function gen910!(nu, x, k, E, x9, k10, x10)
    S = eltype(nu[8])
    u5 = ker(nu[5:8], 5)[:,1]; Ju = unit(Jv(u5)); G = ker(nu[7:8], 6); H = ker([nu[7],nu[8],Ju], 6)
    V = normcols([JJ(G) shift(TT(H),H,x9)]); n9 = compl(V[:,1:6])[:,1]; push!(E, dot(n9, V[:,7])); push!(nu, n9)
    B = ker(nu[7:9], 6); V = normcols([shift(JJ(B),B,k10) shift(TT(B),B,x10)]); n10 = compl([n9 V[:,1:5]])[:,1]; push!(E, dot(n10, V[:,6])); push!(nu, n10)
    append!(x, [x9,x10]); append!(k, [zero(S),k10])
end
"type t7: rows h, hC of order 6 on stages 2..8; stages 9, 10 live (evaluations at x9, x10), unknowns x9, x10"
function t7(p::AbstractVector{S}, x9, x10) where S
    nu, x, k, E = first8(p)
    M = hc([nu[s][1:5] for s in 5:8]); w7 = lsqv(M, compT(nu[7])); w8 = lsqv(M, compT(nu[8]))        # r7 C, r8 C in terms of r5..r8 (nu7, nu8 on tP_5)
    d = w7[1]*w8[2]-w7[2]*w8[1]; push!(E, d/(sqrt(w7[1]^2+w7[2]^2)*sqrt(w8[1]^2+w8[2]^2)))
    nm = w7[1]^2+w7[2]^2+w8[1]^2+w8[2]^2; q = [w8[1]*w7[1]+w8[2]*w7[2], -(w7[1]^2+w7[2]^2)]; q = unit(q)            # q[1] w7 + q[2] w8 = 0 on r5, r6
    al = q[1]*nu[7]+q[2]*nu[8]; c = [q[1]*w7[3]+q[2]*w8[3], q[1]*w7[4]+q[2]*w8[4]]; al1 = c[1]*nu[7]+c[2]*nu[8]        # hC = c1 r7 + c2 r8, order 6
    # extension alt of al to tP_6 with alt(t f) = al1(f), f in tP_5
    Tm = Tmat(S); alt = [al; (al1[6]-dot(Tm[1:6,6], al))/Tm[7,6]]
    u5 = ker(nu[5:8], 5)[:,1]; G = ker(nu[7:8], 6); ev9 = evp(x9,7); ev10 = evp(x10,7)
    Ju = unit(Jv(u5)); tu = unit(Tv(u5)); push!(E, dot(ev9[1:6], Ju)/norm(ev9[1:6]))
    Jtu = unit(Jv(tu)); t9 = dot(ev9,Jtu)/dot(alt,Jtu); w = ker([nu[7],nu[8],u5,tu,Ju] .|> v->[v; zeros(S,6-length(v))], 6)[:,1]
    Jw = Jv(w); push!(E, (dot(ev9,Jw)-t9*dot(alt,Jw))/sqrt(sum(abs2,ev9)+t9^2*sum(abs2,alt)))
    B = ker([nu[7],nu[8],ev9], 6); JB = JJ(B); A = [JB'*alt B'*ev10[1:6] JB'*ev10]; s = compl(A[:,1:2])[:,1]; push!(E, dot(s, unit(A[:,3]))); s = lsqv(A[:,1:2], A[:,3]); t10, k10 = s
    push!(nu, ev9-t9*alt); push!(nu, ev10-t10*alt)
    (nu=nu, x=[x; x9; x10], k=[k; zero(S); k10], E=E, t9=t9, t10=t10, al=al, al1=al1, alt=alt, q=q, c=c)
end
