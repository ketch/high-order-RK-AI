# sx.jl SEED SECONDS OUT LIVE LEFT.. (after sw.jl) : random walk towards the (x,q) of the live zeros in the 7-parameter family of left ends of type S'' (k18 = 0), scale fixed by the steps only; keeps ends whose cubic q has real roots if possible; output h (26)  (after wb.jl)
include("../left43.jl"); using Random, Printf
rng = MersenneTwister(parse(Int,ARGS[1])); tmax = parse(Float64,ARGS[2]); BLAS.set_num_threads(1); rd(f) = [parse.(Float64,split(l)) for l in eachline(f)]; h2(q) = h26(q); fq(q) = res43(h2(q)); const XI = [13,15,17,20,23]
disc(c) = (a = c[3]; b = c[2]; d = c[1]; (a^2*b^2-4b^3-4a^3*d-27d^2+18a*b*d)/(1e-30+maximum(abs,[a^6,abs(b)^3,d^2])))
const LV = unique(v->round.(v,digits=3),[(x = z[1:5]; [sort(x);sort(z[6:8])]/(sum(abs,x)/5)) for z in rd(ARGS[4])])
rootsq(q) = (e = eigvals([0 0 -q[1];1 0 -q[2];0 1 -q[3]]); sort(real(e)))
"distance to the nearest live zero, both signs of the scale"
function dst(h); x = h[IX]; y = rootsq(q43(h)); s = sum(abs,x)/5; a = [sort(x);sort(y)]/s; b = [sort(-x);sort(-y)]/s; sqrt(minimum(min(sum(abs2,a-v),sum(abs2,b-v)) for v in LV)); end
function mer(q); d,nd = nodes43(h2(q)); d>0 || return Inf; l = maximum(abs,q[XI]); nd = nd/l; .5*log(1+(.03/sep(nd[[1;5:21]]))^2)+.3*sum(max(0,abs(x-.5)-1)^2 for x in nd[5:21])+.05*sum(abs2,q[[5;7;11;14;19;22;25]])/l^2+.1*sum(log(1+(s/10)^2) for s in q[[16,18,21,24]])+(disc(q43(h2(q)))>0 ? 0. : .5)+6*dst(h2(q)); end
function main()
    L = unique(h->round.(h,digits=5),reduce(vcat,[rd(f) for f in ARGS[5:end] if isfile(f)])); io = open(ARGS[3],"a"); t0 = time(); W = [h25(h) for h in L]; M = [mer(q) for q in W]; k = sortperm(M)[1:min(end,120)]; W = W[k]; M = M[k]; st = fill(.03,length(W)); println("starts ",length(W)); flush(stdout); n = a = 0; tl = time()
    while time()-t0<tmax
        i = rand(rng,eachindex(W)); q = W[i]; n += 1; r = trycatch(()->proj(fq,q+tang(fq,q,18)*(st[i]*randn(rng,7)),18)); if r===nothing || !r[2] || maximum(abs,r[1])>15; st[i] = max(.7st[i],1e-5); continue; end; m = trycatch(()->mer(r[1])); (m===nothing || !isfinite(m)) && (st[i] *= .8; continue)
        if m<M[i] || rand(rng)<exp(-(m-M[i])/.5); W[i] = r[1]; M[i] = m; st[i] = min(1.2st[i],.3); a += 1; a%3==0 && println(io,join(h2(r[1])," ")); else st[i] = max(.9st[i],1e-5); end
        if time()-tl>20; tl = time(); flush(io); println("t ",round(time()-t0)," steps ",n," accepted ",a," distance ",round.(first(sort([dst(h2(q)) for q in W]),5),digits=3)," merit ",round.(first(sort(M),5),digits=2)); flush(stdout); end
    end
    close(io); println("end ",n," ",a)
end
main()
