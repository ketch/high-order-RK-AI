# pb.jl SEED SECONDS OUT NODEZEROS.. : zeros y (21) of Fp (peel22.jl): nodes and visible right end 1'..20' of order 22 with 47 stages
include("../solv.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
okn(y) = (n = nodp(y); sep(n)>1e-5 && maximum(abs.(n.-.5))<5)
function main()
    U = [parse.(Float64,split(l))[1:13] for f in ARGS[4:end] for l in eachline(f)]; io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,6); fin = Float64[]; st = Float64[]; println("node zeros ",length(U)); flush(stdout)
    while time()-t0<tmax
        u = rand(rng,U); Y = trycatch(()->starts22(u,rng)); c[1] += 1; (Y===nothing || isempty(Y)) && continue; c[2] += length(Y)
        W = []; for y in Y; trycatch(()->setref!(y)); r = trycatch(()->Fp(y)); (r===nothing || !all(isfinite,r)) && continue; push!(W,(norm(r[end-1:end]),norm(r[1:end-2]),y)); end; isempty(W) && continue; sort!(W,by=first); c[1]<=3 && println("starts ",length(W)," criterion ",round.(W[1][1],sigdigits=2)," .. ",round.(W[end][1],sigdigits=2)," other residuals ",maximum(w[2] for w in W))
        for (_,_,y) in W[1:min(end,6)]
            if time()-tl>20 && !isempty(fin); tl = time(); sort!(fin); println("t ",round(time()-t0)," node zeros, starts, Newton runs, zeros, good, real 14'15' ",c," last corrections ",round.(fin[[1,max(1,end÷10),max(1,end÷2)]],sigdigits=2)); flush(stdout); end
            c[3] += 1; setref!(y); if c[3]==1; t = @elapsed G = pinvJ(Fp,y,RP); t = @elapsed G = pinvJ(Fp,y,RP); println("Jacobian ",t," s; singular values ",round.(G.S,sigdigits=2)); end; q = trycatch(()->natP(Fp,y,RP;maxit=40,ok=okn)); q===nothing && continue; push!(fin,q[2]); q[2]<1e-9 || continue; c[4] += 1; y = q[1]; G = pinvJ(Fp,y,RP); P = Fp(y;full=true).P; N = n1415(P); good = okn(y) && G.S[RP]>1e-8; good && (c[5] += 1; isnan(N.x[1]) || (c[6] += 1); println(io,join(y," ")); flush(io)); c[4]<=15 && (@printf("ZERO good %s res %.0e it %d critV %.0e disc %.1e sv %s\n  nodes %s\n  k20 k19 k16 %s  14' 15' %s\n",good,norm(Fp(y)),q[3],N.res,N.disc,string(round.(G.S[11:15],sigdigits=2)),string(round.(nodp(y),digits=3)),string(round.(y[[14,16,20]],digits=3)),string(round.(N.x,digits=3))); flush(stdout))
        end
    end
    println("end ",c)
end
main()
