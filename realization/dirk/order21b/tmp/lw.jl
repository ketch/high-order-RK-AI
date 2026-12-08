# lw.jl SEED SECONDS OUT LIVE.. : random walk in the 8-parameter family of live zeros with a real right end (f43, 43 stages; k3', k4' fixed, so 6 of them); output z | w (27), every accepted third point
include("../joint43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l))[1:27] for l in eachline(f)]; g(z) = f43([z;.1;.15])
function mer(z); y = trycatch(()->1 .-right43([z;.1;.15]).x); y===nothing && return Inf; nd = [0;z[1:5];y[[1;5:22]]]; s = sep(nd); s>1e-5 || return Inf; .3*log(1+(3e-3/s)^2)+.2*sum(max(0,abs(x-.5)-1)^2 for x in nd)+.02*sum(abs2,z); end
function main()
    W = reduce(vcat,[rd(f) for f in ARGS[4:end]]); M = [mer(z) for z in W]; k = sortperm(M)[1:count(isfinite,M)]; W = W[k]; M = M[k]; st = fill(.03,length(W)); io = open(ARGS[3],"a"); t0 = tl = time(); n = a = 0; println("starts ",length(W)," parameters ",size(tang(g,W[1],RK43),2)," sv ",round.(svdvals(ForwardDiff.jacobian(g,W[1]))[20:22],sigdigits=2)); flush(stdout)
    while time()-t0<tmax
        i = rand(rng,eachindex(W)); z = W[i]; n += 1; N = tang(g,z,RK43); r = trycatch(()->proj(g,z+N*(st[i]*randn(rng,size(N,2))),RK43;tol=1e-10)); if r===nothing || !r[2]; st[i] = max(.7st[i],1e-5); continue; end; m = mer(r[1]); isfinite(m) || (st[i] *= .8; continue)
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.5); W[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.3); a += 1; a%3==0 && println(io,join(r[1]," ")); else st[i] = max(.9st[i],1e-5); end
        if time()-tl>20; tl = time(); flush(io); println("t ",round(time()-t0)," steps ",n," accepted ",a," median step ",round(sort(st)[end÷2],sigdigits=2)); flush(stdout); end
    end
    close(io); println("end ",n," ",a)
end
main()
