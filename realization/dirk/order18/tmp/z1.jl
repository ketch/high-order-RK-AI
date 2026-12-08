# z1.jl SEED SECONDS : random starts for (x, q, p): linear conditions and (M); rank of the equations
include("../zrecS.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
G = [v[7:16] for v in [parse.(Float64,split(l)) for l in eachline(joinpath(@__DIR__,"../start14.txt"))]]
ff(u) = zres(u[7:22],zdata(u[1:6])); function main()
    t0 = time(); n = 0; nz = 0; nm = 0; best = Float64[]; io = open(ARGS[3],"a")
    while time()-t0<tmax
        n += 1; g = rand(rng,G); y() = 1.2rand(rng)-.1; r1 = y(); r2 = y(); ab = rand(rng)<.6 ? [-(r1+r2),r1*r2] : [-2r1,r1^2+r2^2]
        u = [[y() for _ in 1:4]; ab; g[1:2]; .3randn(rng,2); g[3:10]; .2randn(rng,4)]; a = trycatch(()->lm(ff,u;maxit=150,stepmax=.5)); a===nothing && continue; u,r,it = a; push!(best,r); n==2 && (println(time()-t0); flush(stdout))
        (r<1e-10 && maximum(abs,u)<8) || continue; nd = [0;u[1:4];first8(u[7:15])[2][2:8];u[16];u[18]]; s = sep(nd); s>1e-3 || continue; nz += 1; sv = svdvals(ForwardDiff.jacobian(ff,u)); println(io,join(u," ")); flush(io)
        h(w) = [ff(w);msq(w[7:22])]; mm = msq(u[7:22]); b = trycatch(()->lm(h,u;maxit=150,stepmax=.3)); ok = b!==nothing && b[2]<1e-10; ok && (nm += 1)
        nz<=10 && @printf("n %d nodes %s th %.3g sep %.0e sv %s M %s  with M: %s %s\n",n,string(round.(nd,digits=3)),u[8],s,string(round.(sv[12:14],sigdigits=2)),string(round.(mm,digits=3)),b===nothing ? "-" : string(b[2]),ok ? string(round.(svdvals(ForwardDiff.jacobian(h,b[1]))[15:18],sigdigits=2)," th ",b[1][8]," nodes ",round.([b[1][1:4];first8(b[1][7:15])[2][2:8];b[1][16];b[1][18]],digits=3)) : ""); flush(stdout)
    end
    println("starts ",n," zeros ",nz," with M ",nm," best ",round.(first(sort(best),5),sigdigits=2))
end
main()
