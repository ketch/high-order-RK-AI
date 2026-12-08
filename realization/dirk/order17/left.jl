# Left end of type Q (NOTES.md, Section 2): stage 1, seven stages of weight 0, live stages 9..13 with nodes c[1..5].
# t: live part of F_7 = K^Z + <t>; y: third basis vector of the live part <t, ct, y> of F_8.
@isdefined(genhalf) || include("halves.jl")
"residue functionals: for q (coefficients) the rows A, B with sum_i B_i (Jf)(c_i) + A_i f(c_i) = 0 for f in tP_6"
function resid(c, q)
    n = length(c); S = promote_type(eltype(c),eltype(q)); A = zeros(S,n); B = zeros(S,n); dq = [i*q[i+1] for i in 1:length(q)-1]
    for i in 1:n
        D = one(S)/c[i]^2; s = 2/c[i]; for j in 1:n; j==i && continue; D /= (c[i]-c[j])^2; s += 2/(c[i]-c[j]); end
        v = evalpoly(c[i],q); dv = isempty(dq) ? zero(S) : evalpoly(c[i],dq); A[i] = D*v; B[i] = D*(dv-v*s)
    end
    A, B
end
function left5gen(c::AbstractVector{S}) where S
    o = one(S); c4 = c[1:4]; A,B = resid(c4,S[o]); r12 = [B;zero(S)]
    t4 = compl([unit(A) unit(B) unit(c4.*B)])[:,1]
    A1,B1 = resid(c,S[o]); A2,B2 = resid(c,S[-c[5],o])                     # basis of q modulo (s-c13)^2
    u1 = sum((c[i]-c[5])*B1[i]*t4[i] for i in 1:4); u2 = sum((c[i]-c[5])*B2[i]*t4[i] for i in 1:4); h = sqrt(u1^2+u2^2)
    A5 = (u2*A1-u1*A2)/h; B5 = (u2*B1-u1*B2)/h                            # q with sum (c-c13) B t = 0
    sA = dot(A5[1:4],t4); sB = dot(B5[1:4],t4); e = (sA*B5[5]-sB*A5[5])/(sqrt(sA^2+sB^2)*sqrt(A5[5]^2+B5[5]^2))
    t5 = -(sA*A5[5]+sB*B5[5])/(A5[5]^2+B5[5]^2); t = unit([t4;t5]); R = [unit(r12) unit(B5)]
    Y = compl([R t unit(c.*t-dot(c.*t,t)*t)])[:,1]                            # y in ker(r12,r13), orthogonal to t, ct
    E7 = hc([evp(x,7) for x in c]); G = compl(reshape(t,5,1)); U = compl(normcols(E7*G))
    (e=e, t=t, y=Y, R=R, U=U, rows=G)
end
"left end with a_13,13 = 0 (needed for a completion): two equations e; r_12 from q = 1 on four nodes, r_13 from q = s-c13"
function left5(c::AbstractVector{S}) where S
    o = one(S); c4 = c[1:4]; A,B = resid(c4,S[o]); r12 = [B;zero(S)]; t4 = compl([unit(A) unit(B) unit(c4.*B)])[:,1]; A2,B2 = resid(c,S[-c[5],o]); g = (c4.-c[5]).*B2[1:4]
    e = [dot(unit(A2[1:4]),t4), dot(unit(g),t4)]; t = unit([t4;-dot(B2[1:4],t4)/B2[5]]); R = [unit(r12) unit(B2)]; Y = compl([R t unit(c.*t-dot(c.*t,t)*t)])[:,1]
    E7 = hc([evp(x,7) for x in c]); G = compl(reshape(t,5,1)); U = compl(normcols(E7*G)); (e=e, t=t, y=Y, R=R, U=U, rows=G, k12=-A[4]/B[4], k13=zero(S))
end
"all c13 for given c9..c12"
function roots13(c4)
    g(x) = left5gen([c4;x]).e; xs = collect(range(-.6,1.6,length=441)).+1e-5; v = g.(xs); out = Float64[]
    for i in 1:440
        (isfinite(v[i]) && isfinite(v[i+1]) && v[i]*v[i+1]<0) || continue; a,b = xs[i],xs[i+1]; fa = v[i]
        for _ in 1:50; m = (a+b)/2; fm = g(m); fm*fa>0 ? (a = m; fa = fm) : (b = m); end
        abs(g(a))<1e-6 && push!(out,(a+b)/2)
    end
    out
end
