# t7 ends with live stages 11, 12: rank of (E, live 11, live 12) in the 8 unknowns of t7live
include("../full7.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); t0 = time(); n = 0; ok = 0
lv(L,q,i) = (M = hc([evp(q[1],8),evp(q[6],8),evp(q[6+i],8)]); Q = compl(normcols(M)); Q'*L.nu[4+i])
f1(q) = (L = t7live(q); [L.E; lv(L,q,1)]); f2(q) = (L = t7live(q); [L.E; lv(L,q,1); lv(L,q,2)]); c1 = 0; c2 = 0; rs = Float64[]
bad(q) = sep([0;q[[1,6,7,8]]])<5e-3 || maximum(abs,q)>50
while time()-t0<parse(Float64,ARGS[2])
    P = sample_t7(rng); isempty(P) && continue; q = rand(rng,P); sep([0;q[[1,6,7,8]]])>5e-3 || continue; global n += 1
    a = lm(f1,q;maxit=80,stepmax=.2); if a[2]<1e-9 && !bad(a[1]); global c1 += 1; c1<=5 && println("live 11: nodes ",round.(a[1][[1,6,7,8]],digits=4)," live 12 residual ",round(norm(lv(t7live(a[1]),a[1],2)),sigdigits=2)," sv ",round.(svdvals(ForwardDiff.jacobian(f1,a[1]))[4:8],sigdigits=2)); end
    b = lm(f2,q;maxit=80,stepmax=.2); bad(b[1]) || push!(rs,b[2]); if b[2]<1e-9 && !bad(b[1]); global c2 += 1; c2<=6 && println("live 11, 12: nodes ",round.(b[1][[1,6,7,8]],digits=4)," sv ",round.(svdvals(ForwardDiff.jacobian(f2,b[1]))[4:8],sigdigits=2)); end
end
println("samples ",n," live 11: ",c1," live 11 and 12: ",c2," smallest residuals ",round.(sort(rs)[1:min(end,6)],sigdigits=2))
