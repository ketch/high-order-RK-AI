# nb.jl SEED SECONDS OUT : zeros of res22 (order 22, 47 stages) from random starts (Levenberg-Marquardt with a factor against coinciding nodes), ranks.  Output u (13)
include("../nod22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
defl(u; d=.02) = (k2 = u[9]+u[11]*u[10]; n = nodu(u); f = 1+(d/k2)^2; for i in 2:length(n), j in 1:i-1; f *= 1+(d/(n[i]-n[j]))^2; end; sqrt(f))
function main()
    io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,3); fin = Float64[]
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, zeros, good ",c," residuals ",round.(sort(fin)[[1,max(1,end÷10),max(1,end÷2)]],sigdigits=2)); flush(stdout); end
        c[1] += 1; u = [(-.1 .+1.2rand(rng,8));.3randn(rng,2);2randn(rng);-.2+1.4rand(rng);-.2+1.4rand(rng)]; r = trycatch(()->lm(u->res22(u)*defl(u),u;maxit=100,tol=1e-12,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); r[2]<1e-11 || continue; c[2] += 1; u = r[1]; a = svdvals(ForwardDiff.jacobian(res22,u)); D = res22(u;full=true); S = Float64; M = D.B.M4; m = svdvals(hcat(M[1:9,:],normcols(Jmat(S)[1:9,1:10]*M),normcols(Tmat(S)[1:9,1:10]*M))); n = nodu(u); sp = sep(n); good = sp>3e-3 && m[7]>1e-5 && a[5]>1e-7 && maximum(abs.(n.-.5))<3 && maximum(abs,u)<10; good && (c[3] += 1; println(io,join(u," ")); flush(io))
        (good ? c[3]<=8 : c[2]<=4) && (@printf("%s it %d res %.0e sep %.0e sv %s M_4 %s M_3 in M_4 %.0e\n  nodes %s w1,w2,f %s k2 %.3f k4 %.3f k5 %.3f\n",good ? "GOOD" : "zero",r[3],r[2],sp,string(round.(a,sigdigits=1)),string(round.(m[6:9],sigdigits=1)),norm(D.B.M3-M*(M'*D.B.M3)),string(round.(n,digits=3)),string(round.(u[9:11],digits=3)),D.X.k2,D.A.k4,D.A.k5); flush(stdout))
    end
    println("end ",c)
end
main()
