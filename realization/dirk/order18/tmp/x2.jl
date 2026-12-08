# x2.jl SEED SECONDS OUT ZEROS.. : planes P for zeros of resX; output v (11), kg, yg, g'(5), nu', x11', x12' nodes in t (2)
include("../ends.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1)
function go()
    Z = reduce(vcat,[[parse.(Float64,split(l)) for l in eachline(f)] for f in ARGS[4:end]]); io = open(ARGS[3],"a"); c = zeros(Int,6); nn = 0; t0 = time()
    for v in Z
        time()-t0>tmax && break; c[1] += 1; D = datX(v); sv = svdvals(ForwardDiff.jacobian(resX,v)); (sv[7]>1e-5*sv[1] && sep([0;v[1:4]])>1e-3 && abs(v[10]-v[11])>1e-3) || continue; c[2] += 1; m = m12(D); m===nothing && continue; c[3] += 1; Ps = planesP(D,rng); c[4] += length(Ps)
        for q in Ps
            q.disc>0 || continue; c[5] += 1; g = gnu(V6ofP(q.P)); nd = [0;v[1:4];m.y;v[11];D.X.y2;v[10];q.y;q.n11]; s = sep([nd;1]); w = maximum(abs.(nd.-.5)); nn += 1; nn<=15 && @printf("nodes %s k %s er %.0e sv %.0e g %s sep %.0e\n",string(round.(nd,digits=3)),string(round.([m.k;0;D.X.k2;0;q.k],digits=3)),q.er,q.sv,string(round.(g,sigdigits=3)),s)
            if s>1e-3 && w<1.5; c[6] += 1; println(io,join([v;q.k;q.y;g;q.n11]," ")); end
        end
        flush(stdout); flush(io)
    end
    println("zeros, regular, real m1 m2, planes, real 11' 12', written ",c)
end
go()
