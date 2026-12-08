# b1.jl SEED SECONDS OUT BRANCH : left ends of type T' by LM from random starts; BRANCH A: k15 = 0 imposed; B: u(x1) = 0 imposed through the equations (nothing added); output h (18)
include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); const BR = ARGS[4]
fV(h) = BR=="A" ? [resV(h;defl=true);h[15]] : resV(h;defl=true)
function main()
    io = open(ARGS[3],"a"); t0 = time(); n = 0; ne = 0; nz = 0; nr = 0; fin = Float64[]; Eg(g) = (p = gp(g); genE3([p[1:2];p[5:12]])[1])
    while time()-t0<tmax
        n += 1; u() = 1.5rand(rng)-.2; g = [.1+rand(rng);u();u();u();.3randn(rng);u()]; a = trycatch(()->lm(Eg,g;maxit=40,stepmax=.3)); (a===nothing || a[2]>1e-10 || maximum(abs,a[1])>5) && continue; ne += 1; g = a[1]; l = maximum(abs,g[1:4])
        for _ in 1:4
            v() = l*(1.5rand(rng)-.2); h = [g;.3l*randn(rng);v();.3l*randn(rng);v();v();v();v();v();(.2l*randn(rng,4))...]; BR=="A" && (h[15] = 0); r = trycatch(()->lm(fV,h;maxit=150,stepmax=.3)); r===nothing && continue; push!(fin,r[2]); h = r[1]; (r[2]<1e-10 && maximum(abs,h)<15) || continue; nz += 1; d,nd = nodesV(h); s = svdvals(ForwardDiff.jacobian(fV,h)); good = d>0 && sep(nd[[1;5:18]])>1e-3*maximum(abs,nd); good && (nr += 1)
            (good ? nr<=12 : nz<=8) && (@printf("%s it %d res %.0e disc %.0e sep %.0e sv %s\n  nodes %s k %s\n",good ? "GOOD" : "zero",r[3],r[2],d,sep(nd[[1;5:18]]),string(round.(s[10:end],sigdigits=1)),string(round.(nd,digits=3)),string(round.(h[[7;9;15:18]],digits=3))); flush(stdout)); good && (println(io,join(h," ")); flush(io))
        end
    end
    println("starts ",n," ends ",ne," zeros ",nz," good ",nr," residual quantiles ",round.(sort(fin)[max.(1,round.(Int,length(fin)*[.01,.1,.3,.5]))],sigdigits=2))
end
main()
