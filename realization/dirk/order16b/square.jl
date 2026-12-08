# square.jl FILE LINE : the live system with 17 independent equations (NOTES.md, Section 7), tests of the dependencies, regularity
include("assemble.jl")
"right end: functionals of 11', 12' kill JV+(s-x)V, V = V(7) after ten stages; one vector of each pair (s-x)Ju, u in V(6), is left out"
function right12(z::AbstractVector{S}) where S
    nu,x,k,E = first8(z[6:14]); gen910!(nu,x,k,E,z[15],z[16],z[17]); n7,n8,n9,n10 = nu[7:10]; V6 = ker([n7,n8,n9,n10],6); V7 = ker([n9,n10],7); H = compl([n9 n10 unit(Jv(V6[:,1])) unit(Jv(V6[:,2]))]); out = Vector{S}[]
    for xx in (z[18],z[19]); V = normcols([JJ(V7) shift(TT(H),H,xx)]); n = compl(V[:,1:7])[:,1]; push!(E,dot(n,V[:,8])); push!(out,n); end
    E, out, nu
end
"linear equations: e; E6',E9',E10',E11',E12'; nu_11'(K), nu_12'(K); D[a,i] = G_a(g_i(c)), G_a orthogonal to t, g_i the polynomial of nu_i'"
function lin(z::AbstractVector{S}) where S
    c = z[1:5]; L = left5(c); E,n,_ = right12(z); g = hc([sg(8).*v for v in n]); D = L.rows'*(hc([evp(x,8) for x in c])'*g); [L.e[1];E;g[8,:];vec(D)], L, g
end
function main()
    setprecision(B,400); w = parse.(B,split(readlines(ARGS[1])[parse(Int,ARGS[2])])); z = newton(x->[fl(x);GG(x)],w[1:19],17,"live"); r,L,g = lin(z); println("residual of the new form ",Float64(norm(r))," number ",length(r))
    f(x) = [lin(x)[1];GG(x)]; J = Float64.(ForwardDiff.jacobian(f,z)); println("all 19 equations, singular values ",round.(svdvals(J),sigdigits=3))
    best = []; for a in 1:8, b in 1:a-1; rows = [i for i in 1:19 if !(i in (8+a,8+b))]; push!(best,(svdvals(J[rows,:])[17],a,b)); end; sort!(best;rev=true); println("omitted pairs of D (largest smallest singular value first) ",[(round(x[1],sigdigits=2),x[2],x[3]) for x in best[1:6]])
    rows = [i for i in 1:19 if !(i in (8+best[1][2],8+best[1][3]))]; cols = []; for i in 1:19, j in 1:i-1; cs = [k for k in 1:19 if !(k in (i,j))]; push!(cols,(svdvals(J[rows,cs])[17],j,i)); end; sort!(cols;rev=true); println("fixed unknowns (best) ",[(round(x[1],sigdigits=2),x[2],x[3]) for x in cols[1:5]])
    # relation tg = X g + J(Mg) + ka K, then kappa_2 (row 1) - kappa_1 (row 2) applied to r12, r13
    ga = g[1:7,:]; Jg = JJ(ga); Tg = TT(ga); Bm = [[ga;zeros(B,1,2)] Jg [zeros(B,7);B(1)]]; W = lsq(Bm,Tg); println("t g in <g,Jg,K>: ",Float64(norm(Bm*W-Tg))," kappa ",round.(Float64.(W[5,:]),sigdigits=4)," X ",round.(Float64.(W[1:2,:]),digits=5))
    c = z[1:5]; A12,B12 = resid(c[1:4],B[1]); A12 = [A12;0]; B12 = [B12;0]; A13,B13 = resid(c,B[-c[5],1]); rel = zeros(B,2,8); ka = W[5,:]
    for (q,(a,b)) in enumerate(((A12,B12),(A13,B13))), (i,s) in ((1,ka[2]),(2,-ka[1])); # row i: (bc).g_i - sum_j X_ji b.g_j + sum_j M_ji a.g_j = ka_i b.K
        co = [zeros(B,5) zeros(B,5)]; co[:,i] += b.*c; for j in 1:2; co[:,j] += -W[j,i]*b+W[2+j,i]*a; end; co *= s; for j in 1:2; rel[q,4(j-1)+1:4j] += L.rows'*co[:,j]; @assert norm(dot(L.t,co[:,j]))<1e-60*norm(co); end
    end
    rel = [unit(rel[1,:])';unit(rel[2,:])']; JD = ForwardDiff.jacobian(x->lin(x)[1],z); N = svd(Float64.(JD[1:8,:]);full=true).V[:,9:19]; println("relations applied to dD on the kernel of the first 8 equations ",norm(Float64.(rel*JD[9:16,:])*N)/norm(Float64.(JD[9:16,:])*N))
    a,b = best[1][2],best[1][3]; println("2 x 2 determinant of the relations for the omitted pair ",Float64(rel[1,a]*rel[2,b]-rel[1,b]*rel[2,a]))
    # e[2] = -e[1] (unnormalized)
    cr = B[.21,.43,.67,.88]; A,Bb = resid(cr,B[1]); t4 = compl([unit(A) unit(Bb) unit(cr.*Bb)])[:,1]; x = B(.31); A2,B2 = resid([cr;x],B[-x,1]); println("e1+e2 at a random point ",Float64(dot(A2[1:4],t4)+dot((cr.-x).*B2[1:4],t4))," e1 ",Float64(dot(A2[1:4],t4)))
    println("z = "); for i in 1:19; println("  ",i," ",string(round(z[i],sigdigits=40))); end; q = w[20:30]; DD = zdata(z[1:5]); fq(x) = [zres(x[1:9],DD);msq2(x[1:9],x[10:11])[1]]; q = newton(fq,q,8,"left"); println("q = "); for i in 1:11; println("  ",i," ",string(round(q[i],sigdigits=40))); end
    J = Float64.(ForwardDiff.jacobian(fq,q)); cs = []; for i in 1:11, j in 1:i-1, k in 1:j-1; push!(cs,(svdvals(J[:,[m for m in 1:11 if !(m in (i,j,k))]])[8],k,j,i)); end; sort!(cs;rev=true); println("left system: fixed unknowns (best) ",[(round(x[1],sigdigits=2),x[2:4]) for x in cs[1:4]])
    # conditions N5, N6, N8, N9: smallest singular values of matrices with normalized columns
    ms(M) = minimum(svdvals(Float64.(normcols(M)))); _,n,nuR = right12(z); U = L.U; P = normcols(ga); f7 = U*compl(U'*P)[:,1]; e8(v) = [v;B(0)]; Kv = [zeros(B,7);B(1)]; HL = lefthalf(q[1:9],q[10:11],z[1:5])
    @printf("N5 %.1e  N6 %.1e  N8 left %.1e right %.1e  N9 functionals of order >= 7: left %.1e right %.1e\n",ms([compJ(n[1]) compJ(n[2])]),ms([[P;zeros(B,1,2)] JJ(P) Kv e8(f7)]),svdvals(Float64.(normcols(hc([v[1:6] for v in HL.nu[7:13]]))))[6],ms(hc([[v[1:6] for v in nuR[7:10]];[v[1:6] for v in n]])),ms(hc([v[1:7] for v in HL.nu[10:13]])),ms(hc([nuR[9],nuR[10],n[1][1:7],n[2][1:7],sg(7).*f7])))
end
main()
