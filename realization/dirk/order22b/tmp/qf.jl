# qf.jl IN LINE : how b, bt, bx at the right stages depend on the hidden parameters k3', k4' (relative changes; rank of the changes)
using Random, Printf; rng = MersenneTwister(1); include("../dbl22.jl")
z = load64([ARGS[1]])[parse(Int,ARGS[2])]; setz!(z); x = projD(Fz,DD.(z),RZ,pinvF(Fz,z,RZ))[1]; at(a,b) = (y = copy(x); y[44] = DD(a); y[45] = DD(b); lv(y))
Q0 = at(.1,.15); P = [at(a,b) for (a,b) in ((.1,.3),(.3,.15),(.2,.4),(-.2,.15),(.1,-.3),(.5,.5),(-.4,.2),(.25,-.1))]
println("stage': relative change of eta for k4 alone, k3 alone, both | of tr | of rho")
for i in 1:26; @printf("%2d' %10.2e  ",i,Float64(Q0.eta[i])); for j in 1:3; @printf("%10.2e",Float64(P[j].eta[i]/Q0.eta[i]-1)); end; print(" | "); for j in 1:3; @printf("%10.2e",Float64(P[j].tr[i]/Q0.tr[i]-1)); end; print(" | "); for j in 1:3; @printf("%10.2e",maximum(abs,f64(P[j].rho[i,2:6]./Q0.rho[i,2:6])-ones(5))); end; println(); end
w(Q) = f64([Q.rho[:,2:6] Q.tr Q.eta]); for i in 1:26; D = reduce(vcat,[(w(q)[i,:]./w(Q0)[i,:])' for q in [P;Q0]]); i in 2:8 && println(i,"' singular values of the 9 x 7 matrix of values ",round.(svdvals(D),sigdigits=2)); end
println("sums ",[round.(f64(raw5(q)),sigdigits=6) for q in [Q0;P]])
