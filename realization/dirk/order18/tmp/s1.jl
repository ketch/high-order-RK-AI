include("../lin18.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function go()
t0 = time(); n = 0; best = Float64[]; io = open(ARGS[3],"a")
while time()-t0<tmax
    n += 1; y() = 1.2rand(rng)-.1; v = [[y() for _ in 1:4]; randn(rng,3); randn(rng,16+8+20); .2randn(rng); y(); 0.1randn(rng); y(); 0.1randn(rng); y(); .2randn(rng); y(); .2randn(rng); y()]
    a = trycatch(()->lm(resid18,v;maxit=150,stepmax=2.)); a===nothing && continue; v,r,it = a; push!(best,r)
    n<=3 && (println(n," ",it," ",r," ",time()-t0); flush(stdout))
    if r<1e-9; V = parts(v); println(io,join(v," ")); flush(io); l5 = last5(v); sv = svdvals(ForwardDiff.jacobian(resid18,v)); @printf("it %d x %s  k,y %s | %s  sv %s\n",it,string(round.(V.x,digits=3)),string(round.(V.ky,digits=3)),string(round.(l5,digits=3)),string(round.(sv[32:40],sigdigits=2))); flush(stdout); end
end
println("starts ",n," zeros ",count(<(1e-9),best)," best nonzero ",round.(first(sort(filter(>=(1e-9),best)),6),sigdigits=2)); end
go()
