# bw.jl SEED SECONDS OUT LEFT.. : random walk in the 5-parameter family of left ends (branch k15 = 0) from the ends in LEFT; output h (18)
include("../leftV.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; h2(q) = [q[1:14];zero(q[1]);q[15:17]]; fq(q) = resV(h2(q))
function mer(q); d,nd = nodesV(h2(q)); d>0 || return Inf; l = maximum(abs,q[11:14]); nd = nd/l; .5*log(1+(.03/sep(nd[[1;5:18]]))^2)+.3*sum(max(0,abs(x-.5)-1)^2 for x in nd[5:18])+.05*sum(abs2,q[[5;7;9;15;16;17]])/l^2; end
function main()
    L = reduce(vcat,[rd(f) for f in ARGS[4:end] if isfile(f)]); io = open(ARGS[3],"a"); t0 = time(); W = [h[[1:14;16:18]] for h in L]; println("starts ",length(W)," sv ",round.(svdvals(ForwardDiff.jacobian(fq,W[1])),sigdigits=2)); flush(stdout); st = fill(.03,length(W)); M = [mer(q) for q in W]; n = 0; a = 0; nw = 0; tl = time()
    while time()-t0<tmax
        i = rand(rng,eachindex(W)); q = W[i]; n += 1; r = trycatch(()->(T = tang(fq,q,12); proj(fq,q+T*(st[i]*randn(rng,5)),12))); if r===nothing || !r[2] || maximum(abs,r[1])>10; st[i] = max(.7st[i],1e-5); continue; end; m = trycatch(()->mer(r[1])); (m===nothing || !isfinite(m)) && (st[i] *= .8; continue)
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.5); W[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.3); a += 1; a%4==0 && (println(io,join(h2(r[1])," ")); nw += 1); else st[i] = max(.9st[i],1e-5); end
        if time()-tl>20; tl = time(); flush(io); println("t ",round(time()-t0)," steps ",n," accepted ",a," written ",nw," merit ",round.(first(sort(M),5),digits=2)," nodes ",round.(nodesV(h2(W[argmin(M)]))[2],digits=3)); flush(stdout); end
    end
    flush(io); println("end ",n," ",a," ",nw)
end
main()
