include("../full7.jl"); using Printf
z = parse.(Float64,split(readline(ARGS[1])))
println("lin ",norm(fl(z))," z ",round.(z,digits=4)); L = linpart(z); ev = evp
for (n,c) in ((L.n11,z[5]),(L.n12,z[6])); M = hc([ev(z[1],8),ev(z[2],8),ev(c,8)]); a = lsqv(M,n); println("nu11/12 as evaluations: coefficients ",a," residual ",norm(M*a-n)," norm ",norm(n)); end
r = U6of(tg(z[1],z[2],z[3]),z[4]); println("U6 at x,y ", r'*ev(z[1],6), r'*ev(z[2],6)); Jr = Jv(r[:,2]); println("Jr(x),Jr(y) ", dot(ev(z[1],7),Jr)," ",dot(ev(z[2],7),Jr))
M = L.V'*(sg(7).*L.U); println("sv M ",svdvals(M)); u = L.U*(M'*(M*ones(3))); n13 = unit([sg(7).*u;0.]); V = L.V; println("stage 13 conditions ", norm((shift(JJ(V),V,L.k13))'*n13)," ",norm((shift(TT(V),V,1-L.x13))'*n13)," nu13 on V ",norm(V'*n13[1:7]))
nu = [L.nu;[n13]]; x = [L.x;1-L.x13]; k = [L.k;L.k13]; for s in 2:13; R,A,e = tableau(nu,ORD13,x,k,s); @printf("s %d err %.1e rs %.1e node err %.1e maxA %.1e\n",s,e,R[s,s],abs(sum(A[s,:])-x[s]),maximum(abs,A[s,:])); end
m,s,Q = consist(z); println(m); println(s); println("eta ",Q.eta); println("b1 ",Q.b1); println("t ",Q.t," ",Q.tr./Q.eta)
