# ng.jl SEED SECONDS OUT NODEZEROS POOL.. : zeros of vis22 (order 22, 47 stages) by continuation in V2 from pairs (node zero, visible right end): many random ends, the closest pairs, walk of both towards each other, continuation with all 31 unknowns.  Output y (31)
include("../match22.jl"); using Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); P = [parse.(Float64,split(l)) for f in ARGS[5:end] for l in eachline(f)]; rg(a) = rightg(a).e
function main()
    U = unique(u->round.(u,digits=2),[parse.(Float64,split(l)) for l in eachline(ARGS[4])]); N = [sg(9).*res22(u;full=true).n for u in U]; NN = reduce(hcat,[vec(n*n') for n in N]); io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,4); ss = Float64[]; ds = Float64[]; println("node zeros ",length(U)); flush(stdout); E = Tuple{Float64,Int,Vector{Float64}}[]
    dist(u, a) = (n = sg(9).*res22(u;full=true).n; V = rightg(a).V2; norm(n-V*(V'*n)))
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," ends, paths, arrived, good ",c," best s ",round.(first(sort(ss,rev=true),6),digits=2)," d ",round.(first(sort(ds),3),digits=2)); flush(stdout); end
        for _ in 1:40; a = trycatch(()->randg(rand(rng,P),rng)); a===nothing && continue; V = rightg(a).V2; d = NN'*vec(V*V'); i = argmax(d); c[1] += 1; push!(E,(2-d[i],i,a)); end; isempty(E) && continue; sort!(E,by=first); length(E)>300 && resize!(E,300); (_,i,a) = popfirst!(E); u = U[i]; dd = dist(u,a)
        st = .05; for _ in 1:80; x = trycatch(()->proj(res22,u+tang(res22,u,5)*(st*randn(rng,8)),5)); (x===nothing || !x[2] || sep(nodu(x[1]))<1e-3 || maximum(abs,x[1])>12) && (st *= .8; continue); b = trycatch(()->proj(rg,a+tang(rg,a,4)*(st*randn(rng,14)),4;tol=1e-10)); (b===nothing || !b[2] || maximum(abs,b[1])>12) && (st *= .8; continue); e = trycatch(()->dist(x[1],b[1])); (e===nothing || e>dd) && (st = max(.85st,1e-3); continue); u = x[1]; a = b[1]; dd = e; st = min(1.5st,.2); end
        push!(ds,dd); C,de = startg(u,a); c[2] += 1; y = [u;a]; c[2]<=2 && println("start residual ",norm(Hg(y,C,de,0.))," sv ",round.(svdvals(ForwardDiff.jacobian(y->Hg(y,C,de,0.),y))[20:25],sigdigits=2)); r = trycatch(()->cont((y,s)->Hg(y,C,de,s),y,RV22;maxj=200)); r===nothing && continue; push!(ss,r[2]); c[2]<=10 && (println("path d ",round(dd,digits=2)," s ",round(r[2],digits=3)," Jacobians ",r[3]); flush(stdout)); r[2]==1 || continue; c[3] += 1; y = r[1]
        s = svdvals(ForwardDiff.jacobian(vis22,y)); n = nodu(y); a = y[14:31]; nr = 1 .-a[[8,9,10,12,13,14,16,18]]; good = sep([n;nr])>1e-4 && maximum(abs.([n;nr].-.5))<5; good && (c[4] += 1; println(io,join(y," ")); flush(io)); c[3]<=12 && (@printf("ZERO good %s res %.0e sep %.0e sv %s\n  nodes %s | %s\n  g %s diag %s\n",good,norm(vis22(y)),sep([n;nr]),string(round.(s[21:25],sigdigits=2)),string(round.(n,digits=3)),string(round.(nr,digits=3)),string(round.(a[1:6],digits=4)),string(round.(a[[7,11,15,17]],digits=3))); flush(stdout))
    end
    println("end ",c)
end
main()
