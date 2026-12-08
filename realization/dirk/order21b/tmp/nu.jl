# nu.jl SEED SECONDS OUT NODEZEROS POOL.. : zeros of fU (visU.jl, order 22, 47 stages): start = node zero and real right end 1'..18' from the pools (all its equations solved), Levenberg-Marquardt, then Newton's method.  Output y (35)
include("../visU.jl"); include("../op21.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS[5:end] for l in eachline(f)]
defl(y; d=.01) = (n = nodu(y); f = 1.; for i in 2:length(n), j in 1:i-1; f *= 1+(d/(n[i]-n[j]))^2; end; sqrt(f))
function randU(); w = start(P,rng); w===nothing && return nothing; e = pencil(w); r = [real(x) for x in e if abs(imag(x))<1e-12 && abs(real(x)-.5)<1.5 && abs(real(x))>1e-6]; length(r)<2 && return nothing; R = right17([w[1:16];0.;0.;0.];up=16); U2 = ker([R.R.P[:,1],R.R.P[:,2],R.n13,R.N9...],8); [vec(U2);shuffle(rng,r)[1:2]]; end
function main()
    U = unique(u->round.(u,digits=2),[parse.(Float64,split(l)) for l in eachline(ARGS[4])]); N = [(n = sg(9).*res22(u;full=true).n; n*n') for u in U]; io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,4); fin = Float64[]; nf = Float64[]; println("node zeros ",length(U)); md(a,k) = isempty(a) ? NaN : round(sort(a)[max(1,length(a)÷k)],sigdigits=2); E = [a for a in [trycatch(randU) for _ in 1:300] if a!==nothing]; println("right ends ",length(E)); flush(stdout)
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts, small, zeros, good ",c," LM ",md(fin,1000)," ",md(fin,10)," ",md(fin,2)," Newton ",md(nf,1000)," ",md(nf,4)); flush(stdout); end
        best = (9.,0,zeros(22)); for _ in 1:30; a = [rand(rng,E);.3randn(rng);rand(rng);.3randn(rng);rand(rng)]; V = trycatch(()->upU(reshape(a[1:16],8,2),a[17:22]).V2); (V===nothing || !all(isfinite,V)) && continue; i = rand(rng,1:length(N),100); d = [2-sum(V.*(N[k]*V)) for k in i]; j = argmin(d); d[j]<best[1] && (best = (d[j],i[j],a)); end; best[2]==0 && continue
        c[1] += 1; y = [U[best[2]];best[3]]; f(y) = fU(y)*defl(y); r = trycatch(()->lm(f,y;maxit=120,tol=1e-10,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); c[1]<=5 && (println("start d ",round(sqrt(abs(best[1])),digits=2)," -> ",r[2]," it ",r[3]); flush(stdout)); r[2]<3e-2 || continue; c[2] += 1; y = r[1]; if r[2]>1e-9; q = trycatch(()->natF(y->trycatch(()->fU(y)),y;rk=RU22,tol=1e-10,maxit=60)); q===nothing && continue; push!(nf,q[2]); q[2]<1e-9 || continue; y = q[1]; end; c[3] += 1
        s = svdvals(ForwardDiff.jacobian(fU,y)); n = [nodu(y);1 .-y[[30,31,33,35]]]; good = sep(n)>1e-4 && maximum(abs.(n.-.5))<5 && s[RU22]>1e-8; good && (c[4] += 1; println(io,join(y," ")); flush(io)); c[3]<=12 && (@printf("ZERO good %s res %.0e sep %.0e sv %s\n  nodes %s diag %s\n",good,norm(fU(y)),sep(n),string(round.(s[23:27],sigdigits=2)),string(round.(n,digits=3)),string(round.(y[[32,34]],digits=3))); flush(stdout))
    end
    println("end ",c)
end
main()
