include("../fullS.jl"); include("../ends.jl"); using Random
rng = MersenneTwister(1); C = [parse.(Float64,split(l)) for l in eachline("tmp/x2a.txt")]
for i in 1:6; v = C[i][1:11]; D = datX(v); for q in planesP(D,rng); abs(q.k-C[i][12])<1e-6 || continue; U6 = V6ofP(q.P); g = gnu(U6); V = U6of(gg(g[1:5]),g[6]); R = right12U(U6); println(i," gnu err ",norm(compl(V)'*U6)," P err ",norm(compl(D.M)'*(sg(8).*R.P))," ",norm(compl(q.P)'*(sg(8).*R.P))," nodes ",1 .-eigvals(R.M2)," ",q.n11," g ",g-C[i][14:19]); end; end
P = [parse.(Float64,split(l)) for l in eachline("pools/pool1.txt")]
for i in 1:3; nu,x,k,E = first8([P[i][1:2];.1;.15;P[i][3:7]]); gen910!(nu,x,k,E,P[i][8:10]...); U6 = ker(nu[7:10],6); println("pool E ",norm(E)," g ",norm(gnu(U6)-P[i][11:16])); end
