# a1.jl SEED SECONDS OUT EXPL POOL.. : zeros of the live system (20,40): u (28) = x (4) | y (5) | w (19); EXPL = position(s) of the explicit middle stages, e.g. 1 or 3
include("../mid.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; const EX = parse.(Int,split(ARGS[4],","))
Mr(R) = hcat([sg(9).*n for n in R.N9]...)
function f20(u); R = right17(u[10:28]); r,k,_ = midres(u[1:4],u[5:9],Mr(R),9); [R.E;r;k[EX]]; end
function main()
    P = reduce(vcat,rd.(ARGS[5:end])); io = open(ARGS[3],"a"); t0 = time(); n = 0; nz = 0; fin = Float64[]; tl = time()
    while time()-t0<tmax
        n += 1; e = rand(rng,P)[1:10]; a() = -.05+1.1rand(rng); u = [[a() for _ in 1:9];e;.3randn(rng);a();a();a();.3randn(rng);a();.3randn(rng);a();pi*rand(rng)]
        r = trycatch(()->lm(f20,u;maxit=150,tol=1e-11,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); (r[2]<1e-9 && maximum(abs,r[1])<20) || continue; u = r[1]; R = right17(u[10:28]); _,k,w = midres(u[1:4],u[5:9],Mr(R),9); s = svdvals(ForwardDiff.jacobian(f20,u)); M2 = R.R.M2; dsc = (M2[1,1]-M2[2,2])^2/4+M2[1,2]*M2[2,1]; nz += 1
        nd = [0;u[1:9]]; nz<=25 && @printf("Z %d it %d res %.0e sep %.0e disc %.0e sv %s smin(w) %.0e\n  x %s y %s k %s\n  w %s\n",nz,r[3],r[2],sep(nd),dsc,string(round.(s[17:end],sigdigits=1)),svdvals(hcat(unit.(w)...))[end],string(round.(u[1:4],digits=3)),string(round.(u[5:9],digits=3)),string(round.(k,digits=3)),string(round.(u[10:28],digits=3)))
        println(io,join(u," ")); flush(io); flush(stdout)
        if time()-tl>20; tl = time(); println("t ",round(time()-t0)," starts ",n," zeros ",nz); flush(stdout); end
    end
    println("starts ",n," zeros ",nz," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2))
end
main()
