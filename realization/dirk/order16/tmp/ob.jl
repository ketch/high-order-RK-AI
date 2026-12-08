# t7 ends with recovered stages 2..8: roots of the cubic for stages 11, 12, compared with the nodes of Z; is the new row live?
include("../full7.jl"); using Random, Printf
rng = MersenneTwister(4); k = 0; t0 = time()
while k<7 && time()-t0<90
    P = sample_t7(rng); isempty(P) && continue; q = P[1]; R = recover(rng,q;tries=12); isempty(R) && continue; global k += 1; nu = t7live(q).nu; U6 = ker(nu[1:4],6); U7 = ker(nu[3:4],7)
    p = R[1]; xZ = first8([p[1:2];.1;.15;p[3:7]])[2][5:8]; H = compl([nu[3] nu[4] unit(Jv(U6[:,1])) unit(Jv(U6[:,2]))]); JU = JJ(U7); TH = TT(H); s = ""
    for x in cubroots(x->det([JU shift(TH,H,x)]),3); V = normcols([JU shift(TH,H,x)]); F = svd(V); n = F.U[:,8]; M = hc([evp(q[1],8),evp(q[6],8),evp(x,8)]); a = lsqv(M,n); s *= @sprintf(" root %.6f (live residual %.0e, distance to Z %.0e)", x, norm(M*a-n), minimum(abs.(xZ.-x))); end
    println("c5..c8 ",round.(xZ,digits=6)," c9,c10 ",round(q[1],digits=4)," ",round(q[6],digits=4),s)
end
