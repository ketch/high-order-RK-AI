include("../sys13.jl"); include("../zrec.jl"); using Random, Printf
function info(c)
    L = left5(c); A,B = resid(c[1:4],[1.]); k12 = -A[4]/B[4]; R = L.R; A1,B1 = resid(c,[1.]); A2,B2 = resid(c,[-c[5],1]); s = lsqv([B1 B2 resid(c,[c[5]^2,-2c[5],1])[2]],R[:,2]); k13 = -(s[1]*A1[5]+s[2]*A2[5])/R[5,2]
    P6 = compl(reshape([1.;zeros(6)],7,1)); U = L.U; a = compl(reshape(U[7,:],3,1)); H = U*a          # U7' cap tP_5, dimension 2; p: Jp, tp in U7
    n = 0; H2 = H[1:6,:]; E = hc([evp(x,7) for x in c]); G = L.rows; X = E*G; M = [X'*JJ(H2); X'*TT(H2)]; k12,k13,svdvals(M), svdvals(normcols([L.t c.*L.t L.y])), svdvals(normcols(hc([L.t,c.*L.t,L.R[:,1],L.R[:,2]])))
end
rng = MersenneTwister(5); n = [0,0]; t0 = time()
while time()-t0<60 && minimum(n)<8
    c4 = .02 .+.96rand(rng,4); sep([0;c4])<.04 && continue; for x in roots13(c4); c = [c4;x]; (sep([0;c])>.02 && abs(left5(c).e)<1e-12) || continue
        r = lm(leq,c;maxit=60,stepmax=.1); c = r[1]; (r[2]<1e-11 && sep([0;c])>.01 && maximum(abs.(c.-.5))<.7) || continue; s3 = svdvals(ForwardDiff.jacobian(leq,c))[3]; j = s3<1e-2 ? 1 : 2; n[j]>=8 && continue; n[j] += 1
        I = info(c); println(j==1 ? "SING " : "REG  ",round.(c,digits=3)," k12 ",round(I[1],digits=4)," k13 ",round(I[2],sigdigits=3)," U6 test ",round.(I[3],sigdigits=2))
    end
end
