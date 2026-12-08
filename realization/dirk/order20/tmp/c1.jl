# c1.jl SEED SECONDS OUT ORDER EXPL(e.g. 1 or 1,3 or r: random) POOL.. : zeros of the visible systems v19, v20 from random starts near real right ends
include("../vis.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const p = parse(Int,ARGS[4]); const ne = p==19 ? 2 : 1
function main()
    P = reduce(vcat,rd.(ARGS[6:end])); io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; tl = time(); cnt = Dict{Any,Vector{Int}}()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),5),sigdigits=2)); flush(stdout); end
        n += 1; ex = ARGS[5]=="r" ? sort(shuffle(rng,1:5)[1:ne]) : parse.(Int,split(ARGS[5],",")); e = rand(rng,P)[11:16]; a() = -.05+1.1rand(rng); u = [[a() for _ in 1:9];e;.2randn(rng);a()]; p==20 && (u = [u;a();a();.2randn(rng);a();.2randn(rng);a();pi*rand(rng)]); f = p==19 ? (x->v19(x;EX=ex)) : (x->v20(x;EX=ex))
        c = get!(cnt,ex,[0,0,0]); c[1] += 1; r = trycatch(()->lm(f,u;maxit=200,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<40) || continue; u = r[1]; nz += 1; c[2] += 1; R = rvis(u[10:end];up=p==19 ? 13 : 17); M = p==19 ? hcat([sg(8).*q for q in R.r8]...) : hcat([sg(9).*q for q in R.N9]...); _,k,w = midres(u[1:4],u[5:9],M,p==19 ? 8 : 9); M2 = R.R.M2; dsc = (M2[1,1]-M2[2,2])^2/4+M2[1,2]*M2[2,1]
        nd = [0;u[1:9];1-u[17]]; p==20 && (nd = [nd;1-u[18];1-u[19];1-u[21];1-u[23]]); good = dsc>0 && sep(nd)>1e-3; good && (c[3] += 1; ng += 1; println(io,join([ex;u]," ")); flush(io)); s = svdvals(ForwardDiff.jacobian(f,u))
        (good ? ng<=12 : nz<=6) && (@printf("%s ex %s it %d res %.0e sep %.0e disc %.0e sv %s wmin %.0e\n  x %s y %s k %s\n  r %s\n",good ? "GOOD" : "zero",string(ex),r[3],r[2],sep(nd),dsc,string(round.(s[max(1,end-5):end],sigdigits=1)),svdvals(hcat(unit.(w)...))[end],string(round.(u[1:4],digits=3)),string(round.(u[5:9],digits=3)),string(round.(k,digits=3)),string(round.(u[10:end],digits=3))); flush(stdout))
    end
    println("starts ",n," zeros ",nz," good ",ng," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2)," ",cnt)
end
main()
