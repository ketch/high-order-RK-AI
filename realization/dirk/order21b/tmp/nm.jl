# nm.jl SEED SECONDS OUT NODEZEROS POOL.. : real right ends 1'..20' for the node zeros (order 22, 47 stages), see match22.jl: random right ends from the pools, the nearest node zeros, walk of both towards each other, continuation.  Output Q (35)
include("../match22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS[5:end] for l in eachline(f)]; rr(v) = (R = right20(v); [R.E;R.e])
function randend()
    w = start(P,rng); w===nothing && return nothing; e = pencil(w); r = [real(x) for x in e if abs(imag(x))<1e-12 && abs(real(x)-.5)<1.3 && abs(real(x))>1e-6]; length(r)<2 && return nothing; r = shuffle(rng,r)[1:2]; v0 = [w[1:16];r;.3randn(rng)]; f(x) = right20([v0;x;.1;.2]).e[3]; X = range(-.3,1.3,length=33); y = f.(X); i = [i for i in 1:32 if y[i]*y[i+1]<0]; isempty(i) && return nothing; i = rand(rng,i); a = X[i]; b = X[i+1]; ya = y[i]; for _ in 1:50; c = (a+b)/2; yc = f(c); yc*ya>0 ? (a = c; ya = yc) : (b = c); end; v = [v0;(a+b)/2;.3randn(rng);rand(rng)]; norm(rr(v))<1e-7 ? v : nothing
end
function main()
    U = [parse.(Float64,split(l)) for l in eachline(ARGS[4])]; N = [(n = sg(9).*res22(u;full=true).n; n*n') for u in U]; io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,4); ss = Float64[]; ds = Float64[]; nw = 0
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," ends, paths, arrived, good ",c," best s ",round.(first(sort(ss,rev=true),5),digits=2)," d ",round.(first(sort(ds),3),digits=2)); flush(stdout); end
        v = trycatch(randend); v===nothing && continue; c[1] += 1; V = V2r(right20(v)); d = [2-sum(abs2,V'*(n*V)) for n in N]; d = [2-tr(V'*n*V) for n in N]; i = partialsortperm(d,1:min(5,length(d)))[rand(rng,1:min(5,length(d)))]; u = U[i]; dd = dV(u,v)
        st = .05; for _ in 1:60; a = trycatch(()->proj(res22,u+tang(res22,u,5)*(st*randn(rng,8)),5)); (a===nothing || !a[2] || sep(nodu(a[1]))<1e-3 || maximum(abs,a[1])>12) && (st *= .8; continue); b = trycatch(()->proj(rr,v+tang(rr,v,7)*(st*randn(rng,15)),7;tol=1e-10)); (b===nothing || !b[2] || maximum(abs,b[1])>12) && (st *= .8; continue); e = trycatch(()->dV(a[1],b[1])); (e===nothing || e>dd) && (st = max(.85st,1e-3); continue); u = a[1]; v = b[1]; dd = e; st = min(1.5st,.2); end
        push!(ds,dd); C,de = start22(u,v); c[2] += 1; c[2]<=2 && println("start residual ",norm(H22([u;v],C,de,0.))," sv ",round.(svdvals(ForwardDiff.jacobian(Q->H22(Q,C,de,0.),[u;v]))[23:28],sigdigits=2)); r = trycatch(()->cont((Q,s)->H22(Q,C,de,s),[u;v],26;maxj=150)); r===nothing && continue; push!(ss,r[2]); c[2]<=8 && (println("path d ",round(dd,digits=2)," s ",round(r[2],digits=3)," Jacobians ",r[3]); flush(stdout)); r[2]==1 || continue; c[3] += 1; Q = r[1]; f = F22(Q); s = svdvals(ForwardDiff.jacobian(F22,Q)); M = right17([Q[14:29];zeros(3)];up=12).R.M2; di = (M[1,1]-M[2,2])^2/4+M[1,2]*M[2,1]; nd = [nodu(Q);1 .-Q[[25,26,27,29,30,31,33,35]]]; good = di>0 && sep(nd)>1e-4; good && (c[4] += 1; println(io,join(Q," ")); flush(io))
        c[3]<=10 && (@printf("ARRIVED good %s res F22 %.0e disc %.1e sep %.0e sv %s\n  nodes %s\n",good,norm(f),di,sep(nd),string(round.(s[24:28],sigdigits=2)),string(round.(nd,digits=3))); flush(stdout))
    end
    println("end ",c)
end
main()
