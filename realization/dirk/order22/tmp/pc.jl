# pc.jl SEED SECONDS OUT NODESLEFT.. (nl.jl: u (13) | L (10)) : zeros v (31) of Fv (vl22.jl): nodes, left end S'' and visible right end 1'..20' of order 22 with 47 stages
include("../vl22.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function main()
    U = [parse.(Float64,split(l)) for f in ARGS[4:end] for l in eachline(f)]; io = open(ARGS[3],"a"); t0 = tl = time(); c = zeros(Int,6); fin = Float64[]; println("node zeros with left ends ",length(U)); flush(stdout)
    while time()-t0<tmax
        a = rand(rng,U); u = a[1:13]; L = a[14:23]; Y = trycatch(()->starts22(u,rng)); c[1] += 1; (Y===nothing || isempty(Y)) && continue; c[2] += length(Y)
        W = []; for y in Y; trycatch(()->setref!(y)); r = trycatch(()->Fp(y)); (r===nothing || !all(isfinite,r)) && continue; push!(W,(norm(r[end-1:end]),y)); end; isempty(W) && continue; sort!(W,by=first)
        for (_,y) in W[1:min(end,6)]
            if time()-tl>20; tl = time(); sort!(fin); isempty(fin) || println("t ",round(time()-t0)," node zeros, starts, Newton runs, zeros, good, real 14'15' ",c," last corrections ",round.(fin[[1,max(1,end÷10),max(1,end÷2)]],sigdigits=2)); flush(stdout); end
            c[3] += 1; setref!(y); v = [y;L]; if c[3]==1; t = @elapsed G = pinvJ(Fv,v,RVL); t = @elapsed G = pinvJ(Fv,v,RVL); println("Jacobian ",t," s; singular values ",round.(G.S,sigdigits=2)); end; q = trycatch(()->natP(Fv,v,RVL;maxit=40,ok=v->okn(v) && discL(v)>0)); q===nothing && continue; push!(fin,q[2]); q[2]<1e-9 || continue; c[4] += 1; v = q[1]; G = pinvJ(Fv,v,RVL); P = Fp(v[1:21];full=true).P; N = n1415(P); good = okn(v) && G.S[RVL]>1e-8; good && (c[5] += 1; isnan(N.x[1]) || (c[6] += 1); println(io,join(v," ")); flush(io)); c[4]<=15 && (@printf("ZERO good %s res %.0e it %d critV %.0e disc %.1e sv %s\n  nodes %s\n  k20 k19 k16 %s  14' 15' %s L %s\n",good,norm(Fv(v)),q[3],N.res,N.disc,string(round.(G.S[22:26],sigdigits=2)),string(round.(nodp(v),digits=3)),string(round.(v[[14,16,20]],digits=3)),string(round.(N.x,digits=3)),string(round.(v[22:31],digits=3))); flush(stdout))
        end
    end
    println("end ",c)
end
main()
