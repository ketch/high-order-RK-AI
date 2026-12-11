# Linear system for (16,25).  A half: 10 stages, then stages 11, 12 explicit of order 8 (useful 6,7,8) with nodes x11, x12 (one equation each); middle stage 13.
include("half16.jl")
"adds stages 11, 12; nu9, nu10 on tP_6"
function add1112(nu7_10, x11, x12)
    S = eltype(nu7_10[1]); n7, n8, n9, n10 = nu7_10; E = S[]
    U6 = ker([n7,n8,n9,n10], 6); U7 = ker([n9,n10], 7)
    # (t-x)Ju is in J U7 for u in U6: leave two vectors out
    H = compl([[n9;][1:7] n10[1:7] unit(Jv(U6[:,1])) unit(Jv(U6[:,2]))])
    V = normcols([JJ(U7) shift(TT(H),H,x11)]); n11 = compl(V[:,1:7])[:,1]; push!(E, dot(n11,V[:,8]))
    U6b = ker([n7,n8,n9,n10,n11], 6); U7b = ker([n9,n10,n11], 7); H = compl([n9 n10 n11[1:7] unit(Jv(U6b[:,1]))])
    V = normcols([JJ(U7b) shift(TT(H),H,x12)]); n12 = compl([n11 V[:,1:6]])[:,1]; push!(E, dot(n12,V[:,7]))
    n11, n12, E, ker([n9,n10,n11,n12], 7), U7
end
sg(n) = [isodd(k) ? 1 : -1 for k in 1:n]
"residuals of the join through middle stage 13 with diagonal entry k and node x (variable t): M of rank 1, M_J = k M, M_t = x M; k, x eliminated"
function joinres(Ul, Ur)
    M = Ur'*(sg(7).*Ul); JU = JJ(Ul); TU = TT(Ul); Z = zeros(eltype(Ul),1,3); U8 = [Ur; Z]
    MJ = U8'*(sg(8).*JU); Mt = U8'*(sg(8).*TU); g2 = sum(abs2,M); g = sqrt(g2); k = sum(M.*MJ)/g2; x = sum(M.*Mt)/g2
    mn = [M[a,c]*M[b,d]-M[a,d]*M[b,c] for (a,b) in ((1,2),(1,3),(2,3)) for (c,d) in ((1,2),(1,3),(2,3))]/g2
    [mn; vec(MJ-k*M)/g; vec(Mt-x*M)/g], k, x, g
end
"general half: xi, th, k6, x6, x7, k8, x8, x9, k10, x10, x11, x12 (k3, k4 given, irrelevant here)"
function genhalf(p::AbstractVector{S}) where S
    nu, x, k, E = first8([p[1:2]; zero(S)+parse(Float64,get(ENV,"K3","0.1")); zero(S)+parse(Float64,get(ENV,"K4","0.15")); p[3:7]]); gen910!(nu, x, k, E, p[8], p[9], p[10])
    n11, n12, E2, U, U7 = add1112(nu[7:10], p[11], p[12]); (E=[E; E2], U=U, nu=[nu; [n11]; [n12]], x=[x; p[11]; p[12]], k=[k; zero(S); zero(S)])
end
"left half of type t7: xi, th, k6, x6, x7, k8, x8, x9, x10, x11, x12"
function t7half(p::AbstractVector{S}) where S
    H = t7([p[1:2]; zero(S)+.1; zero(S)+.15; p[3:7]], p[8], p[9]); n = H.nu
    n11, n12, E2, U, U7 = add1112([n[7],n[8],unit(n[9]),unit(n[10])], p[10], p[11]); (E=[H.E; E2], U=U, nu=[n; [n11]; [n12]], x=[H.x; p[10]; p[11]], k=[H.k; zero(S); zero(S)], H=H)
end
