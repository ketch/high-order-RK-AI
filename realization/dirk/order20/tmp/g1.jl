# g1.jl SEED SECONDS OUT EX : zeros of g19; EX = second explicit position (2..5), 0 = not imposed, r = random
include("../e19.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; tl = time(); cnt = Dict{Any,Vector{Int}}()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),5),sigdigits=2)); flush(stdout); end
        n += 1; ex = ARGS[4]=="r" ? rand(rng,2:4) : parse(Int,ARGS[4]); a() = -.1+1.2rand(rng); v = [a() for _ in 1:9]; f(x) = g19(x;EX=ex==0 ? Int[] : [ex]); c = get!(cnt,ex,[0,0,0]); c[1] += 1
        r = trycatch(()->lm(f,v;maxit=150,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<20) || continue; v = r[1]; nz += 1; c[2] += 1; N = N3of(v[1:4],v[5:9]); _,k,w = midres(v[1:4],v[5:9],N.M,8); s = svdvals(ForwardDiff.jacobian(f,v)); sp = sep([0;1;v]); good = sp>3e-3; good && (ng += 1; c[3] += 1; println(io,join([v;ex]," ")); flush(io))
        (good ? ng<=14 : nz<=6) && (@printf("%s ex %d it %d res %.0e sep %.0e sv %s smin M %.0e w %.0e right %.0e\n  x %s y %s k %s\n",good ? "GOOD" : "zero",ex,r[3],r[2],sp,string(round.(s,sigdigits=1)),svdvals(normcols(N.M))[end],svdvals(hcat(unit.(w)...))[end],norm(rt19(N.M)),string(round.(v[1:4],digits=3)),string(round.(v[5:9],digits=3)),string(round.(k,digits=4))); flush(stdout))
    end
    println("starts ",n," zeros ",nz," good ",ng," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2)," ",cnt)
end
main()
