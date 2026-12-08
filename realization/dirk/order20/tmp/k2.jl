# k2.jl (k1.jl with the right end in the coordinates a (6), nu of Gofa) SEED SECONDS OUT WHICH EXPL POOL.. : as c1.jl/c3.jl, LM with terms that keep nodes apart, weight reduced in steps to 0.  WHICH = 19 (v19), 20a (v20), 20b (v20b)
include("../vis.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const WH = ARGS[4]; const ne = WH=="19" ? 2 : 1
toG(v) = [v[1:9];Gofa(v[10:15],v[16]);v[17:end]]
ff(v,ex) = (u = toG(v); n0 = sum(abs2,v[10:15])-1; [fg(u,ex);.1n0])
fg(u,ex) = WH=="19" ? v19(u;EX=ex) : WH=="20a" ? v20(u;EX=ex) : v20b(u;EX=ex)
nds(v) = (u = v[[1:15;17:end]]; nu_(u))
nu_(u) = [zero(u[1]);u[1:9];1-u[17]; WH=="19" ? u[1:0] : WH=="20a" ? [1-u[18],1-u[19],1-u[21],1-u[23]] : [1-u[18],1-u[20],1-u[21],1-u[24]]]
bar(u,w) = (n = nds(u); m = length(n); [w*[.03/sqrt((n[i]-n[j])^2+1e-8) for i in 1:m for j in 1:i-1]; w*.3*max.(0,abs.(n.-.5).-.7); w*.1*u[17]])
RV(v) = RV0(toG(v))
RV0(u) = WH=="20b" ? rvis2(u[10:25]) : rvis(u[10:end];up=WH=="19" ? 13 : 17)
function start(P)
    e = rand(rng,P)[11:16]; a() = -.05+1.1rand(rng); u = [[a() for _ in 1:9];aofG(e);e[6];.2randn(rng);a()]; WH=="20a" && (u = [u;a();a();.2randn(rng);a();.2randn(rng);a();pi*rand(rng)]); WH=="20b" && (u = [u;a();.2randn(rng);a();a();pi*rand(rng);.2randn(rng);a();pi*rand(rng)]); u
end
function main()
    P = reduce(vcat,rd.(ARGS[6:end])); io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; tl = time(); cnt = Dict{Any,Vector{Int}}()
    while time()-t0<tmax
        if time()-tl>30; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),6),sigdigits=2)," median ",round(sort(fin)[max(1,end÷2)],sigdigits=2)," ",cnt); flush(stdout); end
        n += 1; ex = ARGS[5]=="r" ? (ne==1 ? [rand(rng,1:4)] : [1,rand(rng,2:4)]) : parse.(Int,split(ARGS[5],",")); u = start(P); c = get!(cnt,ex,[0,0,0]); c[1] += 1
        r = trycatch(()->begin; x = u; for w in (.3,.05,.008); x = lm(y->[ff(y,ex);bar(y,w)],x;maxit=w==.3 ? 40 : 30,stepmax=.2)[1]; end; norm(ff(x,ex))<.02 ? lm(y->ff(y,ex),x;maxit=150,stepmax=.1) : (x,norm(ff(x,ex)),0); end); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<40) || continue; u = r[1]; nz += 1; c[2] += 1
        R = RV(u); M = WH=="19" ? hcat([sg(8).*q for q in R.r8]...) : hcat([sg(9).*q for q in R.N9]...); _,k,w = midres(u[1:4],u[5:9],M,WH=="19" ? 8 : 9); M2 = R.R.M2; dsc = (M2[1,1]-M2[2,2])^2/4+M2[1,2]*M2[2,1]; nd = nds(u); s = svdvals(ForwardDiff.jacobian(y->ff(y,ex),u)); good = dsc>0 && sep(nd)>1e-3; good && (c[3] += 1; ng += 1; println(io,join([ex;u]," ")); flush(io))
        (good ? ng<=12 : nz<=6) && (@printf("%s ex %s it %d res %.0e sep %.0e disc %.0e sv %s wmin %.0e\n  x %s y %s k %s\n  r %s\n",good ? "GOOD" : "zero",string(ex),r[3],r[2],sep(nd),dsc,string(round.(s[max(1,end-6):end],sigdigits=1)),svdvals(hcat(unit.(w)...))[end],string(round.(u[1:4],digits=3)),string(round.(u[5:9],digits=3)),string(round.(k,digits=3)),string(round.(u[10:end],digits=3))); flush(stdout))
    end
    println("starts ",n," zeros ",nz," good ",ng," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2)," ",cnt)
end
main()
