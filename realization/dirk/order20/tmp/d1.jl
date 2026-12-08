# d1.jl SEED SECONDS OUT EXPL : zeros of s19 (order 19, 36 stages, live part, right end not yet built) from random starts; EXPL: e.g. 1,3 or r (random pair) or n (none)
include("../str.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; tl = time(); cnt = Dict{Any,Vector{Int}}()
    a0 = strM([.1,.3,.6,.8],[.2,.45,.7,.9,.5],[.1,.2,.3],8); println("check of the relation on Q (not small unless res = 0): ",norm(a0.chk)," res ",a0.res); flush(stdout)
    while time()-t0<tmax
        n += 1; ex = ARGS[4]=="r" ? sort(shuffle(rng,1:5)[1:2]) : ARGS[4]=="n" ? Int[] : parse.(Int,split(ARGS[4],",")); a() = -.05+1.1rand(rng); v = [[a() for _ in 1:9];.3randn(rng,3)]; f(x) = s19(x;EX=ex); c = get!(cnt,ex,[0,0,0]); c[1] += 1
        r = trycatch(()->lm(f,v;maxit=120,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<20) || continue; v = r[1]; nz += 1; c[2] += 1; a1 = strM(v[1:4],v[5:9],v[10:12],8); s = svdvals(ForwardDiff.jacobian(f,v)); sp = sep([0;1;v[1:9]]); good = sp>3e-3; good && (ng += 1; c[3] += 1; println(io,join([v;ex]," ")); flush(io))
        (good ? ng<=14 : nz<=4) && (@printf("%s ex %s it %d res %.0e sep %.0e sv %s smin M %.0e chk %.0e\n  x %s y %s k %s s %s\n",good ? "GOOD" : "zero",string(ex),r[3],r[2],sp,string(round.(s[max(1,end-5):end],sigdigits=1)),svdvals(normcols(a1.M))[end],norm(a1.chk),string(round.(v[1:4],digits=3)),string(round.(v[5:9],digits=3)),string(round.(a1.k,digits=4)),string(round.(v[10:12],digits=2))); flush(stdout))
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng); flush(stdout); end
    end
    println("starts ",n," zeros ",nz," good ",ng," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2)," ",cnt)
end
main()
