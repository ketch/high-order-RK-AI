# ha.jl SEED SECONDS OUT : zeros of the node system fh (hsys.jl) from random starts
include("../hsys.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; ng = 0; fin = Float64[]; tl = time()
    while time()-t0<tmax
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz," good ",ng," best ",round.(first(sort(fin),5),sigdigits=2)); flush(stdout); end
        n += 1; u = [-.1+1.2rand(rng) for _ in 1:7]; r = trycatch(()->lm(fh,u;maxit=100,tol=1e-12,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-10 && maximum(abs,r[1])<10) || continue; u = r[1]; nz += 1
        s = svdvals(ForwardDiff.jacobian(fh,u)); D = dath(u); sv = svdvals(D.W); sp = sep([0;1;u]); good = sp>3e-3 && s[5]>1e-7; good && (ng += 1; println(io,join(u," ")); flush(io))
        (good ? ng<=14 : nz<=8) && (@printf("%s it %d res %.0e sep %.0e sv %s W %s P3 %.0e P4 %.0e K %.0e %.0e a %s\n  x %s y3..5 %s\n",good ? "GOOD" : "zero",r[3],r[2],sp,string(round.(s,sigdigits=1)),string(round.(sv[6:8],sigdigits=1)),D.P3,D.P4,D.K1,D.K2,string(round.(abc(u),sigdigits=3)),string(round.(u[1:4],digits=3)),string(round.(u[5:7],digits=3))); flush(stdout))
    end
    println("starts ",n," zeros ",nz," good ",ng," quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2))
end
main()
