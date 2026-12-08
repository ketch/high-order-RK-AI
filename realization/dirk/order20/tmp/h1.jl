# h1.jl SEED SECONDS OUT D EXPL POOL.. : zeros of the two-sided systems (D = 9: order 20, D = 8: order 19) from random nodes and real right ends; EXPL: r (random), or list
include("../str.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const d = parse(Int,ARGS[4]); const ne = d==8 ? 2 : 1; const ns = d==8 ? 3 : 6
function main()
    P = reduce(vcat,rd.(ARGS[6:end])); io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; its = Int[]; tl = time(); cnt = Dict{Any,Vector{Float64}}()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),6),sigdigits=2)," mean it ",round(sum(its)/max(1,length(its)))); flush(stdout); end
        n += 1; ex = ARGS[5]=="r" ? sort(shuffle(rng,1:4)[1:ne]) : parse.(Int,split(ARGS[5],",")); e = rand(rng,P)[11:16]; a() = -.05+1.1rand(rng); u = [[a() for _ in 1:9];.2randn(rng,ns);e;.2randn(rng);a()]; d==9 && (u = [u;a();a();.2randn(rng);a();.2randn(rng);a();pi*rand(rng)]); f(x) = two(x,d;EX=ex)
        c = get!(cnt,ex,[0,0,0,9.]); c[1] += 1; r = trycatch(()->lm(f,u;maxit=150,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); push!(its,r[3]); c[4] = min(c[4],r[2]); (r[2]<1e-9 && maximum(abs,r[1])<60) || continue; u = r[1]; nz += 1; c[2] += 1; R = rvis(u[10+ns:end];up=d==8 ? 13 : 17); k = strM(u[1:4],u[5:9],u[10:9+ns],d).k; M2 = R.R.M2; dsc = (M2[1,1]-M2[2,2])^2/4+M2[1,2]*M2[2,1]; q = u[10+ns:end]
        nd = [0;u[1:9];1-q[8]]; d==9 && (nd = [nd;1-q[9];1-q[10];1-q[12];1-q[14]]); good = dsc>0 && sep(nd)>1e-3; good && (c[3] += 1; ng += 1; println(io,join([ex;u]," ")); flush(io)); s = svdvals(ForwardDiff.jacobian(f,u))
        (good ? ng<=12 : nz<=6) && (@printf("%s ex %s it %d res %.0e sep %.0e disc %.0e sv %s\n  x %s y %s k %s\n  s,r %s\n",good ? "GOOD" : "zero",string(ex),r[3],r[2],sep(nd),dsc,string(round.(s[max(1,end-5):end],sigdigits=1)),string(round.(u[1:4],digits=3)),string(round.(u[5:9],digits=3)),string(round.(k,digits=3)),string(round.(u[10:end],digits=3))); flush(stdout))
    end
    println("starts ",n," zeros ",nz," good ",ng," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2)," ",cnt)
end
main()
