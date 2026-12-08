include("../lrec.jl"); using Random, Printf
rng = MersenneTwister(3); n = 0; nr = 0; nk = 0; t0 = time()
while time()-t0 < 100
    P = sample_t7(rng); isempty(P) && continue; q = P[1]; global n += 1; R = recover(rng,q;tries=25); isempty(R) && continue; global nr += 1; al = t7live(q).nu[1]; found = false
    for p in R
        for _ in 1:40
            r = lm(k->msq(p,k,al)[1], q[1]*randn(rng,2)*.4; maxit=50); if r[2]<1e-9; D = msq(p,r[1],al)[2]; if sep(D.c)>1e-3 && D.err<1e-6 && norm(D.m)>1e-8; found = true; n<40 && @printf("l %.3f p %s k34 %s c %s max|A| %.1f\n", q[1], string(round.(p,digits=3)), string(round.(r[1],digits=4)), string(round.(D.c,digits=3)), maximum(abs,D.A)); break; end; end
        end
        found && break
    end
    found && (global nk += 1)
end
println("ends ",n," with real stages 2..8: ",nr," also with k3,k4: ",nk)
