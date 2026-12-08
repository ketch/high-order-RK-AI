# x1.jl SEED SECONDS OUT : zeros of resX from random starts
include("../patX.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function go()
    t0 = time(); n = 0; nz = 0; best = Float64[]; io = open(ARGS[3],"a")
    while time()-t0<tmax
        n += 1; y() = 1.2rand(rng)-.1; r1 = y(); r2 = y(); ab = rand(rng)<.6 ? [-(r1+r2),r1*r2] : [-2r1,r1^2+r2^2]
        v = [[y() for _ in 1:4]; ab; .3randn(rng); .5randn(rng); 1.5randn(rng); y(); y()]
        a = trycatch(()->lm(resX,v;maxit=100,stepmax=.5)); a===nothing && continue; v,r,it = a; push!(best,r); n==3 && (println(n," ",it," ",r," ",time()-t0); flush(stdout))
        if r<1e-10 && maximum(abs,v)<8; nz += 1; D = datX(v); s = sep([0;1;v[1:4];v[10:11];D.X.y2]); println(io,join(v," ")); flush(io)
            if nz<=12; sv = svdvals(ForwardDiff.jacobian(resX,v)); tj = D.j[1,1]+D.j[2,2]; dj = D.j[1,1]*D.j[2,2]-D.j[1,2]*D.j[2,1]; @printf("it %d x %s  ab %s wf %s y %s k2,y2 %.3g %.3g  disc j %.2g sv %s sep %.0e\n",it,string(round.(v[1:4],digits=3)),string(round.(v[5:6],digits=3)),string(round.(v[7:9],digits=3)),string(round.(v[10:11],digits=3)),D.X.k2,D.X.y2,tj^2/4-dj,string(round.(sv,sigdigits=2)),s); flush(stdout); end; end
    end
    println("starts ",n," zeros ",nz," best nonzero ",round.(first(sort(filter(>=(1e-10),best)),6),sigdigits=2))
end
go()
