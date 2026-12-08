# wb.jl SEED SECONDS OUT LEFT.. : random walk in the 5-parameter family of left ends of type S' (branch k15 = 0); output h (19)
include("../leftW.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; h2(q) = [q[1:12];zero(q[1]);q[13:18]]; fq(q) = resW(h2(q)); const XI = [9,11,13,16]
function mer(q); d,nd = nodesW(h2(q)); d>0 || return Inf; l = maximum(abs,q[XI]); nd = nd/l; .5*log(1+(.03/sep(nd[[1;5:17]]))^2)+.3*sum(max(0,abs(x-.5)-1)^2 for x in nd[5:17])+.05*sum(abs2,q[[5;7;10;15;18]])/l^2+.1*sum(log(1+(s/10)^2) for s in q[[12,14,17]]); end
function main()
    L = unique(h->round.(h,digits=5),reduce(vcat,[rd(f) for f in ARGS[4:end] if isfile(f)])); io = open(ARGS[3],"a"); t0 = time(); W = [h[[1:12;14:19]] for h in L]; st = fill(.03,length(W)); M = [mer(q) for q in W]; println("starts ",length(W)); flush(stdout); n = a = 0; tl = time()
    while time()-t0<tmax
        i = rand(rng,eachindex(W)); q = W[i]; n += 1; r = trycatch(()->proj(fq,q+tang(fq,q,13)*(st[i]*randn(rng,5)),13)); if r===nothing || !r[2] || maximum(abs,r[1])>15; st[i] = max(.7st[i],1e-5); continue; end; m = trycatch(()->mer(r[1])); (m===nothing || !isfinite(m)) && (st[i] *= .8; continue)
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.5); W[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.3); a += 1; a%3==0 && println(io,join(h2(r[1])," ")); else st[i] = max(.9st[i],1e-5); end
        if time()-tl>20; tl = time(); flush(io); println("t ",round(time()-t0)," steps ",n," accepted ",a," merit ",round.(first(sort(M),5),digits=2)); flush(stdout); end
    end
    close(io); println("end ",n," ",a)
end
main()
