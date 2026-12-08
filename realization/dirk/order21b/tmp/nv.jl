# nv.jl SEED SECONDS OUT NODEZEROS POOL.. : zeros of vis22 (order 22, 47 stages).  Start: node zero and a random real right end; Levenberg-Marquardt with all 31 unknowns free, then Newton's method.  Output y (31)
include("../vis22.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS[5:end] for l in eachline(f)]
defl(y; d=.01) = (n = nodu(y); f = 1.; for i in 2:length(n), j in 1:i-1; f *= 1+(d/(n[i]-n[j]))^2; end; sqrt(f))
function main()
    U = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; N = [(n = sg(9).*res22(u;full=true).n; n*n') for u in U]; io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,4); fin = Float64[]; println("node zeros ",length(U)); md(a,k) = isempty(a) ? NaN : round(sort(a)[max(1,length(a)÷k)],sigdigits=2)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, small, zeros, good ",c," residuals ",md(fin,1000)," ",md(fin,10)," ",md(fin,2)); flush(stdout); end
        # random right ends (node equations not solved), the one of 20 that is nearest to a node zero
        best = (9.,0,zeros(18)); for _ in 1:20; p = rand(rng,P); a = [p[11:16];.3randn(rng);rand(rng,3);.3randn(rng);rand(rng,3);.3randn(rng);rand(rng);.3randn(rng);rand(rng)]; V = trycatch(()->rightg(a).V2); (V===nothing || !all(isfinite,V)) && continue; d = [2-sum(V.*(n*V)) for n in N]; i = argmin(d); d[i]<best[1] && (best = (d[i],i,a)); end; best[2]==0 && continue
        c[1] += 1; y = [U[best[2]];best[3]]; f(y) = vis22(y)*defl(y); r = trycatch(()->lm(f,y;maxit=150,tol=1e-10,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); c[1]<=5 && (println("start d ",round(sqrt(abs(best[1])),digits=2)," -> ",r[2]," it ",r[3]); flush(stdout)); r[2]<1e-2 || continue; c[2] += 1; y = r[1]; if r[2]>1e-9; q = trycatch(()->natF(y->trycatch(()->vis22(y)),y;rk=RV22,tol=1e-10,maxit=60)); (q!==nothing && q[2]<1e-9) || continue; y = q[1]; end; c[3] += 1
        s = svdvals(ForwardDiff.jacobian(vis22,y)); n = nodu(y); a = y[14:31]; nr = 1 .-a[[8,9,10,12,13,14,16,18]]; good = sep([n;nr])>1e-4 && maximum(abs.([n;nr].-.5))<5 && s[RV22]>1e-8 && s[RV22+1]<1e-2*s[RV22]; good && (c[4] += 1; println(io,join(y," ")); flush(io))
        c[3]<=12 && (@printf("ZERO good %s res %.0e sep %.0e sv %s\n  nodes %s | %s\n  g %s diag %s\n",good,norm(vis22(y)),sep([n;nr]),string(round.(s[21:25],sigdigits=2)),string(round.(n,digits=3)),string(round.(nr,digits=3)),string(round.(a[1:6],digits=4)),string(round.(a[[7,11,15,17]],digits=3))); flush(stdout))
    end
    println("end ",c)
end
main()
